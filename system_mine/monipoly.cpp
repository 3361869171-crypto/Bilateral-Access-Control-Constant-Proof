// Set commitment and intersection/difference relation proofs over a KZG SRS.
#include "monipoly.h"
#include "fs_transcript.h"
#include <algorithm>
#include <cassert>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using namespace std;

// Invariant: next[0]=p0·m; next[i]=poly[i-1]+poly[i]·m; next[k]=poly[k-1] (monic).

vector<Big> AttributeCoefficients(const vector<Big>& attributes) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (attributes.empty()) throw invalid_argument("empty attributes");
    // Ascending coefficients of ∏(x′+a_i), with last entry 1.
    return MoniPoly::MPEncode_set(attributes, ctx.pfc->order());
}

vector<Big> MoniPoly::MPEncode_set(const vector<Big>& S, const Big& p) {
    if (S.empty()) return vector<Big>(1, Big(1));
    vector<Big> poly;
    poly.reserve(S.size() + 1);
    poly.push_back(Big(1));
    for (const Big& m : S) {
        const int k = (int)poly.size();
        poly.push_back(Big(1));
        for (int i = k - 1; i >= 1; --i)
            poly[i] = (modmult(poly[i], m, p) + poly[i - 1]) % p;
        poly[0] = modmult(poly[0], m, p);
    }
    return poly;
}

// f♯(x′) = x′·∏(x′+a_i)·(x′+o): the same coefficients as ∏(x′+a_i)·(x′+o) shifted up by one slot,
// with f♯_0 = 0 (dummy root). The k-th coefficient of f♯ is the k-th under the message key x′^k, so the
// PS keys stay at x′^1..x′^{n+2} and the SRS needs no extra shift index.
vector<Big> MoniPoly::MPEncode(const vector<Big>& A, const Big& o, const Big& p) {
    vector<Big> poly = MPEncode_set(A, p);
    const int k = (int)poly.size();
    poly.push_back(Big(1));
    for (int i = k - 1; i >= 1; --i)
        poly[i] = (modmult(poly[i], o, p) + poly[i - 1]) % p;
    poly[0] = modmult(poly[0], o, p);
    // Dummy root 0: multiply by x′ ⇒ prepend a zero coefficient (0 is never an attribute, so this
    // factor can never satisfy a clause; MPEncode_set itself stays free of it for the divisors).
    poly.insert(poly.begin(), Big(0));
    return poly;
}

// ⚠ Use inverse() (xgcd) rather than powmod to avoid corrupting the Montgomery state used by ZZn pairings.
pair<vector<Big>, vector<Big>> MoniPoly::poly_div(const vector<Big>& f,
                                                  const vector<Big>& d, const Big& p) {
    auto normalize = [](vector<Big>& v){ while(!v.empty() && v.back()==0) v.pop_back(); };
    vector<Big> d_copy = d;
    normalize(d_copy);
    const int deg_d = (int)d_copy.size()-1;
    if (deg_d < 0) {
        vector<Big> only_f = f;
        normalize(only_f);
        return { vector<Big>(1, Big(0)), move(only_f) };
    }
    vector<Big> r = f;
    normalize(r);
    const int deg_f = (int)r.size()-1;
    if (deg_f < deg_d) return { vector<Big>(1, Big(0)), move(r) };

    vector<Big> q(deg_f-deg_d+1, Big(0));
    // Note: do not invert via pow(lc,p-2,p) (powmod corrupts the Montgomery state used by ZZn pairings).
    Big inv_lc_d = inverse(d_copy[deg_d], p);
    auto modp = [&p](Big v) -> Big { v %= p; if (v < 0) v += p; return v; };

    for (int i = deg_f-deg_d; i >= 0; --i) {
        int target = i + deg_d;
        while (!r.empty() && r.back()==0) r.pop_back();
        if (r.empty() || (int)r.size()-1 != target) continue;
        Big scale = modp(modmult(r[target], inv_lc_d, p));
        q[i] = scale;
        for (int j = 0; j <= deg_d; ++j) {
            if (i+j < (int)r.size()) {
                r[i+j] = modp(r[i+j] - modmult(scale, d_copy[j], p));
            }
        }
        r[target] = 0;
    }
    normalize(q); normalize(r);
    return {q, r};
}

// Single membership predicate: MoniPoly::isInSet (used by the set helpers below) and the clause verifier
// share this loop, so "x ∈ S" has exactly one implementation.
static bool contains(const vector<Big>& v, const Big& x) {
    for (const Big& e : v) if (e == x) return true;
    return false;
}

bool MoniPoly::isInSet(const Big& m, const vector<Big>& S) { return contains(S, m); }

vector<Big> MoniPoly::setIntersection(const vector<Big>& S1, const vector<Big>& S2) {
    vector<Big> inter;
    for (const Big& x : S1) if (isInSet(x, S2)) inter.push_back(x);
    return inter;
}

vector<Big> MoniPoly::setDifference(const vector<Big>& S1, const vector<Big>& S2) {
    vector<Big> diff;
    for (const Big& x : S1) if (!isInSet(x, S2)) diff.push_back(x);
    return diff;
}

// Σ_j coeff[j]·Y[j] — the single multi-scalar-multiplication loop behind every commitment here.
// Callers keep their own size/empty checks (so exception type/order/message are unchanged) and the loop
// visits the coefficients in the same order as before, so the group-operation counts stay identical.
static G1 commit_g1(const vector<G1>& Y, const vector<Big>& coeff) {
    PFCContext& ctx = PFCContext::getInstance();
    G1 acc = ctx.mult(Y[0], coeff[0]);
    for (size_t j = 1; j < coeff.size(); ++j) acc = acc + ctx.mult(Y[j], coeff[j]);
    return acc;
}
static G2 commit_g2(const vector<G2>& Y_tilde, const vector<Big>& coeff) {
    PFCContext& ctx = PFCContext::getInstance();
    G2 acc = ctx.mult(Y_tilde[0], coeff[0]);
    for (size_t j = 1; j < coeff.size(); ++j) acc = acc + ctx.mult(Y_tilde[j], coeff[j]);
    return acc;
}

// Bound: f♯ = x′·(x′+o)·∏(x′+a_i) has |A|+3 coefficients, so Y.size() ≥ |A|+3 is required.
G1 MoniPoly::CommitSet(const vector<G1>& Y, const vector<Big>& A, const Big& o, const Big& p) const {
    vector<Big> coeff = MPEncode(A, o, p);
    if (coeff.size() > Y.size()) {
        throw std::runtime_error("CommitSet: encoded polynomial degree exceeds SRS size (|A| > maxAttrs?)");
    }
    return commit_g1(Y, coeff);
}


// ---- Intersection predicate (MoniPoly ANY), I hidden ----------------------------------------
// With f♯ = X·(x'+o)·F_A (dummy root) and I ⊆ A' ∩ A the identity proven at x′ is
//     f♯ + F_A' = r^{-1}·[ X(x'+o)·F_{A\I} + F_{A'\I} ] · r·F_I .
// The ×X therefore rides on W (hence the Y[j+1] index shift) and never on W' — that is the whole
// effect of the dummy root on this predicate.
bool MoniPoly::OpenIntersection(const vector<G1>& Y, const vector<G2>& Y_tilde,
                                const vector<Big>& A, const Big& o,
                                const vector<Big>& Aprime, int l,
                                vector<Big>& I, Big& r,
                                G1& W, G1& W_prime, vector<Big>& tildeIota, G2& Y2,
                                const Big& p) const {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    vector<Big> inter = setIntersection(A, Aprime);
    if (l < 1 || (int)inter.size() < l) return false;
    if (Y_tilde.size() < (size_t)l + 1)
        throw std::runtime_error("OpenIntersection: SRS too short for the encoding of I");
    I.assign(inter.begin(), inter.begin() + l);

    // r ← Zq*: randomizes the witness, so the same (A, o, clause) never reproduces (W, W').
    do { ctx.pfc->random(r); } while (r == 0);
    const Big inv_r = inverse(r, p);

    // W = a0^{X·r^{-1}·(x'+o)·F_{A\I}}: coefficients of r^{-1}(x'+o)F_{A\I}, with the ×X folded into the
    // index shift (Y[j+1]), exactly as in the opening-layer witness.
    vector<Big> S = setDifference(A, I);
    S.push_back(o);
    vector<Big> w = MPEncode_set(S, p);
    if (w.size() + 1 > Y.size())
        throw std::runtime_error("OpenIntersection: witness polynomial degree exceeds SRS size");
    for (Big& v : w) v = modmult(v, inv_r, p);
    W = ctx.mult(Y[1], w[0]);
    for (size_t j = 1; j < w.size(); ++j)
        W = W + ctx.mult(Y[j + 1], w[j]);

    // W' = a0^{r^{-1}·F_{A'\I}}: the A' part of the identity carries no dummy root, so no shift.
    vector<Big> m2 = MPEncode_set(setDifference(Aprime, I), p);
    if (m2.size() > Y.size())
        throw std::runtime_error("OpenIntersection: A' polynomial degree exceeds SRS size");
    for (Big& v : m2) v = modmult(v, inv_r, p);
    W_prime = ctx.mult(Y[0], m2[0]);
    for (size_t j = 1; j < m2.size(); ++j)
        W_prime = W_prime + ctx.mult(Y[j], m2[j]);

    // Y2 = Σ_{j=0}^{l} Ỹ_j^{tilde iota_j}: a fresh commitment to the (still unscaled) encoding of I.
    tildeIota.assign((size_t)l + 1, Big(0));
    for (size_t j = 0; j <= (size_t)l; ++j) {
        do { ctx.pfc->random(tildeIota[j]); } while (tildeIota[j] == 0);
        Y2 = (j == 0) ? ctx.mult(Y_tilde[0], tildeIota[0])
                      : Y2 + ctx.mult(Y_tilde[j], tildeIota[j]);
    }
    return true;
}

// Sigma response: hat iota_j = tilde iota_j + e·r·i_j with {i_j} = MPEncode(I). The factor r is what
// keeps the plaintext encoding of I out of the response; e is the inner challenge (setRelationChallenge).
vector<Big> MoniPoly::IntersectionRespond(const vector<Big>& I, const Big& r,
                                          const vector<Big>& tildeIota,
                                          const Big& e, const Big& p) {
    const vector<Big> i_coeff = MPEncode_set(I, p);
    if (tildeIota.size() != i_coeff.size())
        throw std::invalid_argument("IntersectionRespond: response/encoding length mismatch");
    vector<Big> hat(tildeIota.size(), Big(0));
    const Big er = modmult(e, r, p);
    for (size_t j = 0; j < hat.size(); ++j)
        hat[j] = (tildeIota[j] + modmult(er, i_coeff[j], p)) % p;
    return hat;
}

// Verification of one Intersection clause:
//     e(W·W', Y2^{-1}·∏_{j=0}^{l} Ỹ_j^{hat iota_j}) = e(C·commit(A'), g2)^{e}
// Exponent check: the bracketed product evaluates to g2^{ê·r·F_I}, and (W·W') carries
// r^{-1}[X(x'+o)F_{A\I} + F_{A'\I}], so both sides are e·(X(x'+o)F_A + F_A') = e·(f♯ + F_A').
bool MoniPoly::VerifyIntersection(const vector<G1>& Y, const vector<G2>& Y_tilde,
                                  const G1& C, const vector<Big>& Aprime, int l,
                                  const G1& W, const G1& W_prime, const G2& Y2,
                                  const vector<Big>& iotaHat, const Big& e, const Big& p) const {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    // Shape: 1 ≤ l ≤ |A'|, response length exactly l+1, SRS bounds.
    if (l < 1 || Aprime.empty() || (int)Aprime.size() < l) return false;
    if ((int)iotaHat.size() != l + 1) return false;
    if (Y_tilde.size() < (size_t)l + 1) return false;
    // [Defense in depth · C1] Degenerate bases make both sides 1_T, so the equation would hold vacuously.
    if (C.g.iszero() || W.g.iszero() || W_prime.g.iszero() || Y2.g.iszero()) return false;

    vector<Big> a_coeff = MPEncode_set(Aprime, p);
    if (a_coeff.size() > Y.size()) return false;

    // G1 side: W·W' (exponent r^{-1}[X(x'+o)F_{A\I} + F_{A'\I}]).
    const G1 g1_lhs = W + W_prime;
    // G2 side: Y2^{-1}·∏ Ỹ_j^{hat iota_j} (exponent e·r·F_I). Point negation, not a scalar mult.
    G2 g2_lhs = -Y2;
    for (size_t j = 0; j < iotaHat.size(); ++j) g2_lhs = g2_lhs + ctx.mult(Y_tilde[j], iotaHat[j]);

    // Right side: (C·commit(A'))^e paired with g2 — the exponent rides on the cheaper group, which by
    // bilinearity is the same equation as e(g2^e, C·commit(A')) but costs one G1 mult instead of one G2.
    G1 g1_rhs = C;
    for (size_t j = 0; j < a_coeff.size(); ++j) g1_rhs = g1_rhs + ctx.mult(Y[j], a_coeff[j]);
    g1_rhs = ctx.mult(g1_rhs, e);

    // [T2 fusion] one equality ⇒ one multi-pairing (2 terms), same cost as the opening-layer check.
    return ctx.pairEq(g2_lhs, g1_lhs, Y_tilde[0], g1_rhs);
}

// ---- Difference predicate (MoniPoly NANY), D and the remainder hidden ------------------------
// f♯ = X·(x'+o)·F_A. For D = {d_1..d_l̄} ⊆ A'\A, |D| = l̄, write f_D = ∏(X+d_i) and
//     f♯ = q·f_D + ϱ,  deg ϱ < l̄,   so   f♯ + F_A' = (x'+d)·… turns into
//     f♯ + F_A' = [ q(x') + F_{A'\D}(x') ]·f_D(x') + ϱ(x') .
// Verification:
//   chain   : D_0 = a_0, D_i = D_{i-1}^{δ_i(x')} (i < l̄, in G1), D_l̄ = g2^{r^{l̄}·f_D} (in G2)
//   coprime : ϱ = q_i·(X+d_i) + ϱ_i per element, proven with (W_i, R_i) = (a0^{r^{-1}q_i}, a0^{ϱ_i})
//   main    : e(W·W', D_l̄) = e(g2, C·a0^{F_{A'}}·R^{-1}) with R = a0^{ϱ(x')}
// R ≠ 1 ⇔ ϱ ≢ 0 ⇔ some d_i ∈ A; together with the per-element coprimality this is "D ∩ A = ∅".
// l̄ = 1 degenerates into the NAND case: ϱ is a constant, q_1 = 0, so both the chain and the
// coprime family collapse and only the R ≠ 1 check remains.
bool MoniPoly::OpenDifferenceHidden(const vector<G1>& Y, const vector<G2>& Y_tilde,
                                    const vector<Big>& A, const Big& o,
                                    const vector<Big>& Aprime, int l_bar,
                                    vector<Big>& D, Big& r,
                                    G1& W, G1& W_prime, G1& R, G2& D_last,
                                    vector<G1>& accum, vector<G1>& copW, vector<G1>& copR,
                                    vector<G2>& elemY, vector<Big>& tildeDelta,
                                    const Big& p) const {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (l_bar < 1) return false;
    if (Y.size() < 2 || Y_tilde.size() < 2)
        throw std::runtime_error("OpenDifferenceHidden: SRS too short for a linear chain factor");
    vector<Big> diff = setDifference(Aprime, A);
    if ((int)diff.size() < l_bar) return false;
    D.assign(diff.begin(), diff.begin() + l_bar);

    do { ctx.pfc->random(r); } while (r == 0);
    const Big inv_r = inverse(r, p);
    vector<Big> rpow((size_t)l_bar + 1, Big(1));      // rpow[i] = r^i
    for (int i = 1; i <= l_bar; ++i) rpow[(size_t)i] = modmult(rpow[(size_t)i - 1], r, p);
    const Big inv_rl = inverse(rpow[(size_t)l_bar], p);

    // f♯ = q·f_D + ϱ
    vector<Big> f_coeff = MPEncode(A, o, p);
    vector<Big> d_coeff = MPEncode_set(D, p);
    auto div_res = poly_div(f_coeff, d_coeff, p);
    vector<Big> q_coeff = move(div_res.first);
    vector<Big> rem = move(div_res.second);
    if (q_coeff.size() > Y.size())
        throw std::runtime_error("OpenDifferenceHidden: quotient degree exceeds SRS size");
    if (rem.empty()) rem.assign(1, Big(0));

    // W = a0^{r^{-l̄}·q}, W' = a0^{r^{-l̄}·F_{A'\D}}, R = a0^{ϱ}
    for (Big& v : q_coeff) v = modmult(v, inv_rl, p);
    W = commit_g1(Y, q_coeff);
    vector<Big> m2 = MPEncode_set(setDifference(Aprime, D), p);
    if (m2.size() > Y.size())
        throw std::runtime_error("OpenDifferenceHidden: A' polynomial degree exceeds SRS size");
    for (Big& v : m2) v = modmult(v, inv_rl, p);
    W_prime = commit_g1(Y, m2);
    R = commit_g1(Y, rem);

    // Chain: D_i = a0^{r^i·∏_{j≤i}(X+d_j)} in G1 for i < l̄; D_l̄ = g2^{r^{l̄}·f_D} in G2.
    accum.clear();
    accum.reserve((size_t)l_bar - 1);
    for (int i = 1; i < l_bar; ++i) {
        vector<Big> prefix(D.begin(), D.begin() + i);
        vector<Big> c = MPEncode_set(prefix, p);
        if (c.size() > Y.size())
            throw std::runtime_error("OpenDifferenceHidden: chain factor exceeds SRS size");
        for (Big& v : c) v = modmult(v, rpow[(size_t)i], p);
        accum.push_back(commit_g1(Y, c));
    }
    vector<Big> dl = d_coeff;
    if (dl.size() > Y_tilde.size())
        throw std::runtime_error("OpenDifferenceHidden: f_D exceeds SRS size");
    for (Big& v : dl) v = modmult(v, rpow[(size_t)l_bar], p);
    D_last = commit_g2(Y_tilde, dl);

    // Coprimality witnesses: ϱ = q_i·(X+d_i) + ϱ_i. Only meaningful for l̄ ≥ 2: at l̄ = 1 the
    // remainder is a constant, so q_1 = 0 and R_1 = 1 — the NAND case needs no extra witness.
    copW.clear();
    copR.clear();
    if (l_bar >= 2) {
        for (int i = 0; i < l_bar; ++i) {
            vector<Big> di(1, D[(size_t)i]);
            auto qr = poly_div(rem, MPEncode_set(di, p), p);
            vector<Big> qi = move(qr.first);
            vector<Big> ri = move(qr.second);
            if (qi.empty()) qi.assign(1, Big(0));
            if (ri.empty()) ri.assign(1, Big(0));
            for (Big& v : qi) v = modmult(v, inv_r, p);
            copW.push_back(commit_g1(Y, qi));
            copR.push_back(commit_g1(Y, ri));
        }
    }

    // Sigma commitments on δ_i = r·(X+d_i): δ_{i,0} = r·d_i, δ_{i,1} = r.
    elemY.clear();
    tildeDelta.assign((size_t)2 * l_bar, Big(0));
    for (int i = 0; i < l_bar; ++i) {
        do { ctx.pfc->random(tildeDelta[(size_t)2 * i]); } while (tildeDelta[(size_t)2 * i] == 0);
        do { ctx.pfc->random(tildeDelta[(size_t)2 * i + 1]); } while (tildeDelta[(size_t)2 * i + 1] == 0);
        elemY.push_back(ctx.mult(Y_tilde[0], tildeDelta[(size_t)2 * i]) +
                        ctx.mult(Y_tilde[1], tildeDelta[(size_t)2 * i + 1]));
    }
    return true;
}

// Response: hat δ_{i,0} = tilde δ_{i,0} + e·r·d_i, hat δ_{i,1} = tilde δ_{i,1} + e·r.
vector<Big> MoniPoly::DifferenceRespond(const vector<Big>& D, const Big& r,
                                        const vector<Big>& tildeDelta,
                                        const Big& e, const Big& p) {
    if (tildeDelta.size() != 2 * D.size())
        throw std::invalid_argument("DifferenceRespond: response/commitment length mismatch");
    vector<Big> hat(tildeDelta.size(), Big(0));
    const Big er = modmult(e, r, p);
    for (size_t i = 0; i < D.size(); ++i) {
        hat[2 * i]     = (tildeDelta[2 * i] + modmult(er, D[i], p)) % p;
        hat[2 * i + 1] = (tildeDelta[2 * i + 1] + er) % p;
    }
    return hat;
}

// Chain, coprimality and the division identity. For l̄ = 1 the chain is a single G2 equality (no
// pairing) and there is no coprime family; for l̄ ≥ 2 each step costs one pairEq.
bool MoniPoly::VerifyDifferenceHidden(const vector<G1>& Y, const vector<G2>& Y_tilde,
                                      const G1& C, const vector<Big>& Aprime, int l_bar,
                                      const G1& W, const G1& W_prime, const G1& R, const G2& D_last,
                                      const vector<G1>& accum, const vector<G1>& copW,
                                      const vector<G1>& copR,
                                      const vector<G2>& elemY, const vector<Big>& deltaHat,
                                      const Big& e, const Big& p) const {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    // Shape: 1 ≤ l̄, exact vector lengths, SRS long enough for a linear factor.
    if (l_bar < 1 || Aprime.empty()) return false;
    if (Y.size() < 2 || Y_tilde.size() < 2) return false;
    if ((int)elemY.size() != l_bar || (int)deltaHat.size() != 2 * l_bar) return false;
    if ((int)accum.size() != l_bar - 1) return false;
    if (l_bar == 1 ? (!copW.empty() || !copR.empty())
                   : ((int)copW.size() != l_bar || (int)copR.size() != l_bar)) return false;
    // [Defense in depth · C1] Identity bases make the equations hold vacuously.
    if (C.g.iszero() || W.g.iszero() || R.g.iszero() || D_last.g.iszero()) return false;
    for (const G2& y : elemY) if (y.g.iszero()) return false;

    // g2^{δ_i(x')} = Ỹ_0^{δ̂_{i,0}}·Ỹ_1^{δ̂_{i,1}} — the verifier-side re-derivation of the factor.
    auto g2delta = [&](int i) {
        return ctx.mult(Y_tilde[0], deltaHat[(size_t)2 * i]) +
               ctx.mult(Y_tilde[1], deltaHat[(size_t)2 * i + 1]);
    };
    // g2^{δ_i}·Y_i^{-1} = g2^{e·δ_i}: the challenge-corrected factor, which is what the equations use.
    auto g2corr = [&](int i) { return g2delta(i) + (-elemY[(size_t)i]); };

    if (l_bar == 1) {
        // NAND: one pure-G2 equality, no pairing.  g2^{δ̂} = Y_1 · D_1^{e}
        const G2 lhs = g2delta(0);
        const G2 rhs = elemY[0] + ctx.mult(D_last, e);
        G2 a = lhs, b = rhs;   // MIRACL's operator==(G2&,G2&) needs non-const lvalues
        if (!(a == b)) return false;
    } else {
        // Chain: e(D_{i-1}, g2^{δ̂_i}·Y_i^{-1}) = e(D_i^e, g2), with D_0 = a_0.
        for (int i = 1; i <= l_bar - 1; ++i) {
            const G1 prev = (i == 1) ? Y[0] : accum[(size_t)i - 2];
            const G1 cur_e = ctx.mult(accum[(size_t)i - 1], e);
            if (!ctx.pairEq(g2corr(i - 1), prev, Y_tilde[0], cur_e)) return false;
        }
        // Terminal: e(D_{l̄-1}, g2^{δ̂_l̄}·Y_l̄^{-1}) = e(a_0^e, D_l̄) — the flip to G2.
        const G1 prev = accum[(size_t)l_bar - 2];
        const G1 a0_e = ctx.mult(Y[0], e);
        if (!ctx.pairEq(g2corr(l_bar - 1), prev, D_last, a0_e)) return false;

        // Coprimality: e(R·R_i^{-1}, g2)^e = e(W_i, g2^{δ_i}·Y_i^{-1}) ⇔ ϱ − ϱ_i = q_i·(X+d_i).
        for (int i = 1; i <= l_bar; ++i) {
            const G1 rr_e = ctx.mult(R + (-copR[(size_t)i - 1]), e);
            if (!ctx.pairEq(Y_tilde[0], rr_e, g2corr(i - 1), copW[(size_t)i - 1])) return false;
        }
    }

    // Division identity: e(D_l̄, W·W') = e(g2, C·commit(A')·R^{-1}).
    vector<Big> a_coeff = MPEncode_set(Aprime, p);
    if (a_coeff.size() > Y.size()) return false;
    G1 g1_rhs = C;
    for (size_t j = 0; j < a_coeff.size(); ++j)
        g1_rhs = g1_rhs + ctx.mult(Y[j], a_coeff[j]);
    g1_rhs = g1_rhs + (-R);
    return ctx.pairEq(D_last, W + W_prime, Y_tilde[0], g1_rhs);
}

string ClauseDesc(const PolicyClause& c) {
    string s = (c.type == MoniClauseType::Intersection) ? "intersection (|A∩set|≥" : "difference (|set\\A|≥";
    s += std::to_string(c.threshold);
    s += ", |set|=" + std::to_string(c.set.size()) + ")";
    return s;
}

string PolicyDesc(const Policy& p) {
    string s = "AND(" + std::to_string(p.clauses.size()) + " clauses):";
    for (size_t i = 0; i < p.clauses.size(); ++i)
        s += " [" + std::to_string(i + 1) + "]" + ClauseDesc(p.clauses[i]);
    return s;
}

// ---------- Size estimates (G1 = 64 B, G2 = 128 B, Zq element = 32 B; no point compression) ----------
// ClauseProof on the wire: clauseIndex(4) | type(4) | threshold(4) | |publicSet|(4) + 32·|publicSet|,
// then per type:
//   Intersection (I hidden): W(G1) | W'(G1) | Y2(G2) | |iotaHat|(4) + 32·(l+1)
//   Difference   (D hidden): W|W'|R (3 G1) | accum (l̄-1 G1) | D_l̄ (G2) | copW, copR (l̄ each)
//                            | elemY (l̄ G2) | |deltaHat|(4) + 32·2·l̄
inline size_t clause_proof_size_calc(const ClauseProof& a) {
    const size_t G1B = size_of_g1_fixed(a.witness);
    const size_t G2B = size_of_g2_fixed(a.Y2);
    const size_t BIGB = BN_FIELD_BYTES;
    size_t total = 3 * 4;                       // clauseIndex + type + threshold
    total += 4 + a.publicSet.size() * BIGB;
    if (a.type == MoniClauseType::Intersection) {
        total += G1B + G1B + G2B;               // W, W', Y2
        total += 4 + a.iotaHat.size() * BIGB;   // Sigma response {ι̂_j}_{j=0..l}
    } else {
        total += G1B + G1B + G1B;               // W, W', R
        total += 4 + a.accum.size() * G1B;      // chain D_1 .. D_{l̄-1}
        total += G2B;                           // D_l̄
        total += 4 + a.copW.size() * G1B;       // {W_i}
        total += 4 + a.copR.size() * G1B;       // {R_i}
        total += 4 + a.elemY.size() * G2B;      // Sigma commitments {Y_i}
        total += 4 + a.deltaHat.size() * BIGB;  // responses {δ̂_j}
    }
    return total;
}
size_t ClauseProof::size() const { return clause_proof_size_calc(*this); }

inline size_t moni_proof_size_calc(const MoniProof& a) {
    size_t total = size_of_g1_fixed(a.commitment);   // C = g1^{f♯(x′)}
    total += 4;                                      // |proofs|
    for (const ClauseProof& c : a.proofs) total += c.size();
    return total;
}
size_t MoniProof::size() const { return moni_proof_size_calc(*this); }

// Presentation size: σ′ (2·G1) + C̃ (G2) + challenge (Zq) = 128 + 128 + 32 = 288 B — constant in n.
// C is not counted twice: it is π_M.commitment, which the consistency check reads directly.
size_t MoniPresentation::size() const {
    return 2 * size_of_g1_fixed(credential.sigma1) + size_of_g2_fixed(C_tilde) + BN_FIELD_BYTES;
}

static bool hasDuplicates(const vector<Big>& v) {
    for (size_t i = 0; i < v.size(); ++i)
        for (size_t j = i + 1; j < v.size(); ++j)
            if (v[i] == v[j]) return true;
    return false;
}

// Shape validation of one clause: empty set, t out of range, 0 in the set, duplicates, |set| > maxAttrs.
// Shared by proveClause (early rejection) and verifyClause; the check order and the messages are exactly
// the ones the prover used to emit inline, so diagnostics are unchanged (the verifier passes why = nullptr).
static bool validateClauseShape(const vector<Big>& set, int threshold, int maxAttrs, string* why) {
    auto fail = [&](const string& m) { if (why) *why = m; return false; };
    if (set.empty()) return fail("policy set is empty");
    if (threshold < 1 || threshold > (int)set.size()) return fail("invalid threshold (t out of range)");
    for (const Big& v : set) if (v == 0) return fail("policy set contains 0 (invalid value)");
    // Duplicate elements: the verifier rejects them too, so proving them would always fail verification.
    if (hasDuplicates(set))
        return fail("policy set contains duplicate elements (the same value appears more than once)");
    // |set| must be ≤ maxAttrs; otherwise generation succeeds but verification can never pass (silent failure).
    if ((int)set.size() > maxAttrs)
        return fail("policy set size " + std::to_string(set.size()) +
                    " exceeds maxAttrs=" + std::to_string(maxAttrs));
    return true;
}

// Inner Fiat--Shamir challenge of the set-relation proof:
//     e = H("BA-MP-v1", C, {type, threshold, set, W, W', Y2 | R, D_l̄, elemY}).
// It covers exactly the first move and never the Sigma responses (they depend on it). Prover and
// verifier both derive it from the same π_M bytes, so tampering with any first-move field — or
// replaying a clause against another policy/threshold/set — changes e and the response equations fail.
static Big setRelationChallenge(const MoniProof& proof) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    ctx.pfc->start_hash();
    fsAbsorb(ctx.pfc, string("BA-MP-v1"));
    hashFirstMove(ctx.pfc, proof);
    return ctx.pfc->finish_hash_to_group() % ctx.pfc->order();
}

// Prover-side state kept between the first move and the Sigma response of one clause. Nothing in here
// is ever written into the proof.
struct ClauseWitness {
    vector<Big> I;             // Intersection: the hidden witness set
    vector<Big> D;             // Difference: the hidden difference set {d}
    Big r;                     // shared witness randomizer
    vector<Big> tildeIota;     // Intersection: {tilde iota_j}_{j=0..l}
    vector<Big> tildeDelta;    // Difference: {tilde delta_0, tilde delta_1}
};

// Early rejection (otherwise proving succeeds but verification can never pass): empty/zero-containing/duplicate set, out-of-range t, |set| > maxAttrs.
static bool proveClause(const SystemParams& sys, const MoniPoly& moni,
                        const vector<Big>& attrs, const Big& opening,
                        const PolicyClause& cl, int idx, ClauseProof& out,
                        ClauseWitness& aw, string& why) {
    PFCContext& ctx = PFCContext::getInstance();
    const Big q = ctx.pfc->order();

    if (!validateClauseShape(cl.set, cl.threshold, sys.maxAttrs, &why)) return false;

    out = ClauseProof();
    out.clauseIndex = idx;
    out.type = cl.type;
    out.threshold = cl.threshold;
    out.publicSet = cl.set;

    if (cl.type == MoniClauseType::Intersection) {
        // Hidden I: the first move only; the response is filled in after the challenge (see core).
        if (!moni.OpenIntersection(sys.Y, sys.Y_tilde, attrs, opening, cl.set, cl.threshold,
                                   aw.I, aw.r, out.witness, out.W_prime, aw.tildeIota, out.Y2, q)) {
            why = "|A∩set| < t";
            return false;
        }
        return true;
    }
    // Hidden D (NANY): first move only; the response is filled in after the challenge (see core).
    if (!moni.OpenDifferenceHidden(sys.Y, sys.Y_tilde, attrs, opening, cl.set, cl.threshold,
                                   aw.D, aw.r, out.witness, out.W_prime, out.R, out.D_last,
                                   out.accum, out.copW, out.copR, out.elemY, aw.tildeDelta, q)) {
        why = "|set\\A| < t";
        return false;
    }
    return true;
}

// Note: all precondition checks still run before commitment ⇒ exception type/order/message match the public entry exactly.
static MoniProof ProveSetRelationCore(const SystemParams& sys,
                                      const vector<Big>& attributes,
                                      const Big& opening,
                                      const Policy& policy,
                                      const G1* preC) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();

    if (attributes.empty()) throw invalid_argument("ProveSetRelation: empty attributes");
    if (hasDuplicates(attributes)) throw invalid_argument("attributes must be a set (no duplicates)");
    for (const Big& a : attributes)
        if (a == 0) throw invalid_argument("attributes must be non-zero");
    if (opening == 0) throw invalid_argument("opening must be non-zero");
    // o must be ∉ A ∪ all policy sets:
    for (const Big& a : attributes)
        if (a == opening)
            throw invalid_argument("opening must not be in attributes (require o not in A)");
    for (const PolicyClause& c : policy.clauses)
        for (const Big& v : c.set)
            if (v == opening)
                throw invalid_argument("opening must not be in policy set (require o not in policy set)");
    if ((int)attributes.size() > sys.maxAttrs)
        throw invalid_argument("attributes exceed system maxAttrs");
    if (sys.Y.empty() || sys.Y.size() != sys.Y_tilde.size())
        throw invalid_argument("SRS not initialized");
    if (policy.clauses.empty()) throw invalid_argument("ProveSetRelation: empty policy");

    const Big q = ctx.pfc->order();
    MoniPoly moni;
    MoniProof proof;
    proof.commitment = preC ? *preC : moni.CommitSet(sys.Y, attributes, opening, q);

    // Phase 1 — first move. Intersection clauses keep (I, r, tildeIota) prover-side; nothing hidden
    // is written into the proof.
    vector<string> reasons;
    vector<ClauseWitness> aw(policy.clauses.size());
    for (size_t i = 0; i < policy.clauses.size(); ++i) {
        ClauseProof cp; string why;
        if (proveClause(sys, moni, attributes, opening,
                        policy.clauses[i], (int)i, cp, aw[i], why))
            proof.proofs.push_back(cp);
        else
            reasons.push_back("clause " + std::to_string(i + 1) + " " +
                              ClauseDesc(policy.clauses[i]) + " is not satisfied: " + why);
    }

    // Composition: [logical AND] only ⇒ every clause must be proven.
    const int satisfied = (int)proof.proofs.size();
    const int total = (int)policy.clauses.size();
    if (satisfied != total) {
        string msg = "policy not satisfied (" + PolicyDesc(policy) + "): only " +
                     std::to_string(satisfied) + "/" + std::to_string(total) + " clauses were proven";
        for (const string& r : reasons) msg += "\n  " + r;
        throw runtime_error(msg);
    }

    // Phase 2 — challenge over the first move, then the Sigma responses. The response is the only
    // place a hidden witness could leak, and it is masked by e·r (Intersection: {ι̂_j}; Difference: {δ̂_j}).
    const Big e = setRelationChallenge(proof);
    for (ClauseProof& cp : proof.proofs) {
        const ClauseWitness& w = aw[(size_t)cp.clauseIndex];
        if (cp.type == MoniClauseType::Intersection)
            cp.iotaHat = MoniPoly::IntersectionRespond(w.I, w.r, w.tildeIota, e, q);
        else
            cp.deltaHat = MoniPoly::DifferenceRespond(w.D, w.r, w.tildeDelta, e, q);
    }
    return proof;
}

MoniProof ProveSetRelation(const SystemParams& sys,
                           const vector<Big>& attributes,
                           const Big& opening,
                           const Policy& policy) {
    return ProveSetRelationCore(sys, attributes, opening, policy, nullptr);
}

// Per-clause check. Both witness sets are hidden, so neither branch has a plaintext witness to inspect:
//   Intersection → e(W·W', Y2^{-1}·∏Ỹ^{ι̂}) = e(g2, (C·commit(A'))^e)
//   Difference   → chain g2^{δ̂} = elemY·D_l̄^e, then e(D_l̄, W·W') = e(g2, C·commit(A')·R^{-1})
static bool verifyClause(const SystemParams& sys, const MoniPoly& moni,
                         const G1& C, const ClauseProof& cp, const Big& e) {
    PFCContext& ctx = PFCContext::getInstance();
    const Big q = ctx.pfc->order();

    // ① Self-described field validity (prevents an invalid description from "proving" a trivial clause):
    // the type tag, then the same shape checks as the prover (empty/duplicate/zero set, t range, maxAttrs).
    if (cp.type != MoniClauseType::Intersection &&
        cp.type != MoniClauseType::Difference) return false;
    if (!validateClauseShape(cp.publicSet, cp.threshold, sys.maxAttrs, nullptr)) return false;

    if (cp.type == MoniClauseType::Intersection)
        return moni.VerifyIntersection(sys.Y, sys.Y_tilde, C, cp.publicSet, cp.threshold,
                                       cp.witness, cp.W_prime, cp.Y2, cp.iotaHat, e, q);

    // ② Difference (hidden D and hidden remainder): chain + coprimality + the division identity; the
    // R ≠ 1 guard replaces the plaintext gcd(D, ϱ) = 1 check of the opening layer.
    return moni.VerifyDifferenceHidden(sys.Y, sys.Y_tilde, C, cp.publicSet, cp.threshold,
                                       cp.witness, cp.W_prime, cp.R, cp.D_last,
                                       cp.accum, cp.copW, cp.copR,
                                       cp.elemY, cp.deltaHat, e, q);
}

bool VerifySetRelation(const MoniProof& proof, const SystemParams& sys) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (sys.Y.empty() || sys.Y.size() != sys.Y_tilde.size()) return false;
    if (proof.proofs.empty()) return false;

    // The inner challenge is derived from the first move only, exactly as the prover did; the Sigma
    // responses are then checked against it (tampering with them does not move e, so they fail).
    const Big e = setRelationChallenge(proof);

    MoniPoly moni;
    for (const ClauseProof& cp : proof.proofs) {
        if (cp.clauseIndex < 0) return false;
        if (!verifyClause(sys, moni, proof.commitment, cp, e)) return false;
    }
    // Indices must be unique (two copies of one clause must not count as two clauses).
    for (size_t i = 0; i < proof.proofs.size(); ++i)
        for (size_t j = i + 1; j < proof.proofs.size(); ++j)
            if (proof.proofs[i].clauseIndex == proof.proofs[j].clauseIndex) return false;
    return true;
}

bool MoniMatchesPolicy(const MoniProof& proof, const Policy& policy, std::string* why) {
    auto fail = [&](const std::string& m) {
        if (why) *why = m;
        return false;
    };

    const int total = (int)policy.clauses.size();
    if (total < 1) return fail("policy is empty");
    if (proof.proofs.empty()) return fail("proof contains no clauses");

    // Every proven clause must exactly match the policy clause at the same index (type/set/threshold).
    for (const ClauseProof& cp : proof.proofs) {
        if (cp.clauseIndex >= total)
            return fail("clause index out of range: " + std::to_string(cp.clauseIndex));
        const PolicyClause& cl = policy.clauses[(size_t)cp.clauseIndex];
        const string tag = "clause " + std::to_string(cp.clauseIndex + 1);
        if (cp.type != cl.type) return fail(tag + " type mismatch");
        if (cp.threshold != cl.threshold) return fail(tag + " threshold mismatch");
        if (cp.publicSet.size() != cl.set.size()) return fail(tag + " set size mismatch");
        for (size_t i = 0; i < cl.set.size(); ++i)
            if (!(cp.publicSet[i] == cl.set[i])) return fail(tag + " set element mismatch");
    }

    // Composition: [logical AND] only ⇒ every policy clause must be proven (full coverage).
    const int satisfied = (int)proof.proofs.size();
    if (satisfied != total)
        return fail("AND: only " + std::to_string(satisfied) + "/" +
                    std::to_string(total) + " clauses were proven");
    return true;
}


// ================= Main path: blind coefficient signing (Design B′) =================
//
// π = (σ′, C̃, c, π_M), with C inside π_M.commitment. See the header for the two equations, the blind
// flow and the explicit limitations (bearer credential, honest-prover issuance, session linkability).

// Set commitment C = Σ_k f♯_k·Y[k] = g1^{f♯(x′)} (prover side; the only O(n) G1 object shared with π_M).
G1 MoniCommit(const SystemParams& sys, const vector<Big>& f) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (f.empty()) throw invalid_argument("MoniCommit: empty f");
    if (sys.Y.size() < f.size()) throw invalid_argument("MoniCommit: SRS too short (need maxAttrs+3 entries)");
    return commit_g1(sys.Y, f);
}

// C̃ = Σ_{j≥1} f♯_j·Ỹ_j = g2^{f♯(x′)}. The PS message keys are x′^1..x′^{n+2} with message f♯_j, so the
// index is j itself; the dummy root f♯_0 = 0 sits in the (unused) Ỹ_0 slot. Needs Ỹ up to index n+2.
G2 MoniCommitG2(const SystemParams& sys, const vector<Big>& f) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (f.size() < 2) throw invalid_argument("MoniCommitG2: f must be f♯ (dummy root + n+2 coefficients)");
    if (f[0] != 0) throw invalid_argument("MoniCommitG2: f♯_0 must be 0 (dummy root)");
    if (sys.Y_tilde.size() < f.size())
        throw invalid_argument("MoniCommitG2: SRS too short (need maxAttrs+3 entries)");
    G2 Ct = ctx.mult(sys.Y_tilde[1], f[1]);
    for (size_t j = 2; j < f.size(); ++j) Ct = Ct + ctx.mult(sys.Y_tilde[j], f[j]);
    return Ct;
}

// Blinding: C' = C·g1^t. All the issuer ever sees.
G1 MoniBlindPoint(const SystemParams& sys, const G1& C, const Big& t) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (C.g.iszero()) throw invalid_argument("MoniBlindPoint: commitment is the identity");
    return C + ctx.mult(sys.g1, t);
}

// Challenge of one presentation: c = H(domain, P, C, C̃, σ₁′, σ₂′, π_M) with the fixed domain-separation
// label "BA-PRES-v10". P (the proven statement) is absorbed first through hashPolicy — clause count,
// type, threshold and public set only, never a witness or a commitment — so a presentation made for
// one policy can never be replayed against another. C, C̃, σ′ and π_M follow, so any change to the
// commitment, the credential or a clause proof changes c as well.
static Big presentationChallenge(const Policy& P, const MoniProof& mp,
                                 const PSCredential& sig, const G2& Ctilde) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    ctx.pfc->start_hash();
    fsAbsorb(ctx.pfc, string("BA-PRES-v10"));
    hashPolicy(ctx.pfc, P);             // P: clause count / types / thresholds / public sets
    fsAbsorb(ctx.pfc, mp.commitment);   // C  = g1^{f♯(x′)}
    fsAbsorb(ctx.pfc, Ctilde);          // C̃  = g2^{f♯(x′)}
    fsAbsorb(ctx.pfc, sig.sigma1);
    fsAbsorb(ctx.pfc, sig.sigma2);
    hashProof(ctx.pfc, mp);
    return ctx.pfc->finish_hash_to_group() % ctx.pfc->order();
}

// Public read-only view of the same hash (used by both MoniProve and MoniDecide above / below), so a
// test can re-derive c over an arbitrary (mp, σ′, C̃) and show that π_M is fully bound by the challenge.
Big MoniPresentationChallenge(const Policy& P, const MoniProof& mp,
                              const PSCredential& sig, const G2& C_tilde) {
    return presentationChallenge(P, mp, sig, C_tilde);
}

// Consistency ①: e(C, g2) == e(g1, C̃) ⇔ C̃ = g2^{log_{g1} C}. This is what ties the KZG commitment C
// (the value every clause proof is about) to the group element ② authenticates. Implementation note:
// MIRACL evaluates pairings as (G2, G1), so the equality is checked as e(C̃, g1) == e(g2, C).
static bool verifyCommitmentConsistency(const SystemParams& sys, const G1& C, const G2& Ctilde) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (C.g.iszero() || Ctilde.g.iszero()) return false;
    return ctx.pairEq(Ctilde, sys.g1, sys.g2, C);
}


// Credential equation ②: e(X̃ + C̃, σ₁′) == e(g2, σ₂′). C̃ already carries Σ_j f♯_j·x′^j in its
// exponent (the message keys are x′^1..x′^{n+2}), so the verifier needs no per-coefficient work
// (2 pairing terms, constant).
static bool verifyCredentialEquation(const SystemParams& sys, const PSVerifyKey& pk,
                                     const PSCredential& sig, const G2& Ctilde) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    // Anti-degeneracy: σ = (O,O) or C̃ = O makes both sides 1_T ⇒ the equation would hold vacuously.
    if (sig.sigma1.g.iszero() || sig.sigma2.g.iszero()) return false;
    if (Ctilde.g.iszero()) return false;
    const G2 A = pk.X2 + Ctilde;
    return ctx.pairEq(A, sig.sigma1, sys.g2, sig.sigma2);
}

// [Presentation] π_M ← ProveSetRelation(A, o, P); σ′ ← PSRandomize(σ); π_pres = (σ′, C̃, c) with
// c binding P and π_M. Generating π_M here (and not at issuance) is what keeps issuance policy-free:
// MoniSessionInit never sees P, so the same session can be presented against different policies.
// No PoP and no presentation context: the credential is a bearer credential.
MoniPresentation MoniProve(const SystemParams& sys, const MoniSession& session,
                           const PSVerifyKey& issuerPub, const Policy& P, MoniProof& mp_out) {
    PFCContext& ctxp = PFCContext::getInstance();
    if (!ctxp.pfc) ctxp.init();

    // Messages are f♯_1..f♯_{n+2} ⇒ n+2 keys for n+3 coefficients; Y2[j] = Ỹ_j, so index n+2 must exist.
    if (issuerPub.Y2.size() < session.f.size())
        throw invalid_argument("MoniProve: pk view does not cover the n+2 coefficient slots");
    if (session.C_tilde.g.iszero())
        throw invalid_argument("MoniProve: degenerate coefficient combination C~");

    // ===== π_M is generated here, from (the prover's state, the required policy) =====
    // Reuses session.C, so the O(n) commitment is not recomputed; the postcondition below ties π_M to
    // the very commitment the issued credential authenticates (whatever the verifier will check in ①).
    // (Built after the cheap O(1) credential self-check below, so a broken credential fails fast.)
    MoniPresentation out;
    out.credential = PSRandomize(session.cred);
    out.C_tilde = session.C_tilde;

#ifndef MONI_SOK_NO_SELFCHECK
    // Fail fast: the issued credential must be a signature on exactly these coefficients.
    if (!verifyCredentialEquation(sys, issuerPub, out.credential, out.C_tilde))
        throw invalid_argument("MoniProve: credential is not a PS signature on the presented coefficients");
#endif

    MoniProof fresh = ProveSetRelationCore(sys, session.A, session.o, P, &session.C);
    if (!(fresh.commitment == session.C))
        throw invalid_argument("MoniProve: internal error, pi_M.commitment != session.C");

    // Publish the freshly generated π_M *before* hashing, so c always commits to the object the caller
    // will hand to MoniDecide (a stale π_M then fails ③ instead of silently verifying).
    mp_out = std::move(fresh);
    out.c = presentationChallenge(P, mp_out, out.credential, out.C_tilde);
    return out;
}

// Five checks, all required, in the documented order ① consistency → ② PS → ③ challenge →
// ④ set relation → ⑤ policy structure. Every step is O(#clauses); nothing depends on n.
bool MoniDecide(const MoniPresentation& pr, const PSVerifyKey& issuerPub,
                const SystemParams& sys,
                const MoniProof& mp, const Policy& required,
                string* why, DecideStats* stats) {
    PFCContext& ctxp = PFCContext::getInstance();
    if (!ctxp.pfc) ctxp.init();
    auto fail = [&](const string& m) { if (why) *why = m; return false; };

    long p0 = ctxp.pairingCount, g0 = ctxp.gtPowCount, m0 = ctxp.g1MultCount, n0 = ctxp.g2MultCount;
    Timer t1;

    // ===== ① consistency: e(C, g2) == e(g1, C̃) =====
    // Ties the KZG commitment C (the value every clause proof is about) to the G2 element that ②
    // consumes; both sides equal e(g1,g2)^{f♯(x′)}.
    if (sys.Y.size() < 2 || sys.Y_tilde.size() < 2)
        return fail("system parameters lack the SRS (SRS not initialized)");
    if (mp.commitment.g.iszero()) return fail("degenerate input: commitment is the identity");
    if (pr.C_tilde.g.iszero()) return fail("degenerate input: coefficient combination C~ is the identity");
    if (pr.credential.sigma1.g.iszero() || pr.credential.sigma2.g.iszero())
        return fail("degenerate input: credential sigma is the identity");
    if (!verifyCommitmentConsistency(sys, mp.commitment, pr.C_tilde))
        return fail("consistency failed: e(C,g2) != e(g1,C~) (signed coefficients do not match the commitment)");

    // ===== ② PS equation e(X̃ + C̃, σ₁′) == e(g2, σ₂′) =====
    if (!verifyCredentialEquation(sys, issuerPub, pr.credential, pr.C_tilde))
        return fail("PS credential equation failed (not a signature on the presented coefficients)");

    // ①② are done — stop the shared timer *before* the challenge work. (It used to run through ③ and then
    // have t2 appended, which billed the challenge re-derivation twice in stats->sok.ms.)
    const double ms12 = t1.elapsed_ms();

    // ===== ③ challenge re-derivation (binds P, C, C̃, σ′ and π_M) =====
    Timer t2;
    const Big c = presentationChallenge(required, mp, pr.credential, pr.C_tilde);
    if (!(c == pr.c)) return fail("challenge mismatch (transcript was modified)");
    long p1 = ctxp.pairingCount, g1c = ctxp.gtPowCount, m1c = ctxp.g1MultCount, n1c = ctxp.g2MultCount;
    if (stats) { stats->sok.ms = ms12 + t2.elapsed_ms(); stats->sok.pair = p1 - p0;
                 stats->sok.gtpow = g1c - g0; stats->sok.g1 = m1c - m0; stats->sok.g2 = n1c - n0; }

    // ===== ④ KZG set relation on the very commitment C that the credential covers =====
    Timer t3;
    if (!VerifySetRelation(mp, sys)) return fail("set relation verification failed");
    long p2 = ctxp.pairingCount, g2c = ctxp.gtPowCount, m2c = ctxp.g1MultCount, n2c = ctxp.g2MultCount;
    if (stats) { stats->rel.ms = t3.elapsed_ms(); stats->rel.pair = p2 - p1;
                 stats->rel.gtpow = g2c - g1c; stats->rel.g1 = m2c - m1c; stats->rel.g2 = n2c - n1c; }

    // ===== ⑤ policy compliance (public structure of the clause proofs only) =====
    Timer t4;
    const bool ok = MoniMatchesPolicy(mp, required, why);
    if (stats) { stats->match.ms = t4.elapsed_ms(); stats->match.pair = ctxp.pairingCount - p2;
                 stats->match.gtpow = ctxp.gtPowCount - g2c;
                 stats->match.g1 = ctxp.g1MultCount - m2c; stats->match.g2 = ctxp.g2MultCount - n2c; }
    return ok;
}

// Contract of the *issuance* stage only: A non-empty, a ≠ 0, o ≠ 0, o ∉ A. Policy-dependent conditions
// (o ∉ policy sets) are not checked here — issuance never receives P; ProveSetRelationCore enforces
// them when the policy is actually known.
static bool MoniCheckContract(const vector<Big>& attrs, const Big& o, string* why) {
    auto fail = [&](const string& m) { if (why) *why = m; return false; };
    if (attrs.empty()) return fail("attrs empty");
    if (o == 0) return fail("opening o must be non-zero");
    for (const Big& a : attrs) {
        if (a == 0) return fail("attribute must be non-zero");
        if (a == o) return fail("o must not be in attributes");
    }
    return true;
}

// Preconditions of a session (policy-free): the (A,o) contract plus the basic shape of f♯.
// f is produced by MoniSessionInit from MoniPoly::MPEncode itself, so it is deliberately *not* recomputed
// here (that was a second O(n) encoding pass over the same input). Only the invariants MPEncode guarantees
// are checked: non-empty with exactly |A|+3 coefficients (dummy root + (x′+o) factor) and f♯_0 = 0.
static bool MoniValidateSessionInputs(const vector<Big>& attrs, const Big& o,
                                      const vector<Big>& f, string* why) {
    auto fail = [&](const string& m) { if (why) *why = m; return false; };
    if (!MoniCheckContract(attrs, o, why)) return false;
    if (f.empty() || f.size() != attrs.size() + 3) return fail("f size mismatch vs (attrs,o)");
    if (!(f[0] == 0)) return fail("f != MPEncode(attrs,o)");   // MPEncode always prepends the dummy root 0
    return true;
}

// Session-opening sampler (prover side): o ≠ 0 and o ∉ forbidden (normally the attribute set A; the
// caller may pass further values it wants to avoid). Deliberately takes no Policy: issuance must not
// depend on P. If o ever collided with a policy value, ProveSetRelationCore rejects the proof — so this
// remains a *self-check*, not an issuer step (under blind issuance the issuer sees only C').
Big MoniIssuerSampleOpening(const vector<Big>& forbidden) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    Big o;
    for (;;) {
        ctx.pfc->random(o);
        if (o == 0) continue;
        bool clash = false;
        for (const Big& v : forbidden) if (v == o) { clash = true; break; }
        if (!clash) break;
    }
    return o;
}

// [Issuance] The only online step: (A,o) contract → f♯ → C/C̃ → blind credential on the n+2 messages
// f♯_1..f♯_{n+2}. The credential authenticates exactly the polynomial that C commits to (consistency ①
// later proves that link to the verifier), and the presentation stays constant-size because the
// verifier only ever sees the aggregate C̃.
// Session state is st = (A, o, f♯). π_M is *not* built here: issuance is policy-free, so the same
// session can be presented later against any policy (MoniProve generates π_M from (st, P)).
MoniSession MoniSessionInit(const SystemParams& sys, const vector<Big>& attrs, const Big& o,
                            const AttributeIssuer& issuer) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (attrs.empty()) throw invalid_argument("MoniSessionInit: empty attributes");
    const Big q = ctx.pfc->order();
    const vector<Big> f = MoniPoly::MPEncode(attrs, o, q);
    {
        std::string bad;
        if (!MoniValidateSessionInputs(attrs, o, f, &bad))
            throw invalid_argument("MoniSessionInit: " + bad);
    }
    // The issuer must be able to issue on every message (key x′^j for f♯_j, j = 1..n+2); the pk view is
    // indexed from Y2[0] = Ỹ_0 = g2, so covering slot n+2 needs f.size() = n+3 entries.
    if (f.size() < 2) throw invalid_argument("MoniSessionInit: degenerate f♯ (no messages)");
    if (issuer.publicKey().Y2.size() < f.size())
        throw invalid_argument("MoniSessionInit: issuer key view does not cover the n+2 coefficient slots");

    // One commitment, reused by the attribute-side proof (built later, in MoniProve) and by the
    // credential statement.
    const G1 C = MoniCommit(sys, f);
    const G2 Ctilde = MoniCommitG2(sys, f);

    MoniSession session;
    session.A = attrs;
    session.o = o;
    session.f = f;
    session.C = C;
    session.C_tilde = Ctilde;
    // ★ Blind flow — the issuer receives C' only and learns neither A nor o:
    //   C' = C·g1^t  →  (σ1, σ2') = issueBlind(C')  →  σ2 = σ2'·σ1^{−t}.
    Big t;
    do { ctx.pfc->random(t); } while (t == 0);
    const G1 Cprime = MoniBlindPoint(sys, C, t);
    const PSCredential blind = issuer.issueBlind(Cprime);
    session.cred = PSUnblind(blind, t);
#ifndef MONI_SOK_NO_SELFCHECK
    // Self-check: the unblinded credential must verify against C̃ (catches a faulty blind flow early).
    if (!verifyCredentialEquation(sys, issuer.publicKey(), session.cred, Ctilde))
        throw runtime_error("MoniSessionInit: blind issuance did not yield a credential on f♯");
#endif
    return session;
}
