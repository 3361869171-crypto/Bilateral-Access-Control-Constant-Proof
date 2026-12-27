// Set commitment and intersection/difference relation proofs over a KZG SRS.
#ifndef MONIPOLY_H
#define MONIPOLY_H


#include <vector>
#include <utility>
#include <string>
#include "pfc_global.h"
#include "trusted_authority.h"
#include "ps_signatures.h"

// Attribute set 鈫?ascending coefficients of 鈭?x鈥?a_i) (last entry 1); the shared encoding for PS
// credentials and commitments. Fails on an empty attribute list.
std::vector<Big> AttributeCoefficients(const std::vector<Big>& attributes);

// Polynomial layer: set commitments, KZG intersection/difference witnesses, and the shared encodings.
class MoniPoly {
public:
    G1 CommitSet(const std::vector<G1>& Y, const std::vector<Big>& A, const Big& o, const Big& p) const;
    // ---- Intersection predicate (MoniPoly ANY): I is NOT disclosed ----------------------
    // The relation proven is  e(C路a0^{F_A'}, X0) = e(W路W', r路F_I) 路 ... 鈥?in exponents
    //   f鈾?+ F_A' = r^{-1}路[X(x'+o)F_{A\I} + F_{A'\I}] 路 r路F_I ,
    // so the hidden set I is carried only by the blinded encoding {喂_j} = r路MPEncode(I).
    // First move: sample I 鈯?(A' 鈭?A) with |I| = l and r 鈫?Zq*, return
    //   W  = a0^{X路r^{-1}路(x'+o)路F_{A\I}}   (the X factor is the dummy root 鈬?the Y[j+1] shift)
    //   W' = a0^{r^{-1}路F_{A'\I}}
    //   Y2 = prod_{j=0}^{l} 峄竉j^{tilde iota_j}      (fresh tilde iota per clause)
    // together with (I, r, tildeIota), which the Sigma response needs. I never leaves the prover.
    bool OpenIntersection(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                          const std::vector<Big>& A, const Big& o,
                          const std::vector<Big>& Aprime, int l,
                          std::vector<Big>& I, Big& r,
                          G1& W, G1& W_prime, std::vector<Big>& tildeIota, G2& Y2,
                          const Big& p) const;

    // Sigma response: hat iota_j = tilde iota_j + e路r路i_j, where {i_j} = MPEncode(I).
    static std::vector<Big> IntersectionRespond(const std::vector<Big>& I, const Big& r,
                                                const std::vector<Big>& tildeIota,
                                                const Big& e, const Big& p);

    // Verifies one Intersection clause:
    //   e(W路W', Y2^{-1}路prod_{j=0}^{l} 峄竉j^{hat iota_j}) = e(C路commit(A'), g2)^{e}
    bool VerifyIntersection(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                            const G1& C, const std::vector<Big>& Aprime, int l,
                            const G1& W, const G1& W_prime, const G2& Y2,
                            const std::vector<Big>& iotaHat, const Big& e, const Big& p) const;
    // ---- Difference predicate (MoniPoly NANY), D and the remainder NOT disclosed ---------
    // f鈾?= X(x'+o)F_A. For D = {d_1..d_l虅} 鈯?A'\A (|D| = l虅, f_D = 鈭?X+d_i), f鈾?= q路f_D + 媳):
    //     f鈾?+ F_{A'} = [ q(x') + F_{A'\D}(x') ]路f_D(x') + 媳(x'),
    // so the verifier checks  e(W路W', D_l虅) = e(g2, C路a0^{F_{A'}}路R^{-1})  with R = a0^{媳(x')},
    // plus the chain D_i = D_{i-1}^{未_i} (未_i = r(X+d_i)) and, for l虅 鈮?2, one coprimality check per
    // element. l虅 = 1 collapses to the NAND case (R 鈮?1 alone is the non-membership test).
    bool OpenDifferenceHidden(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                              const std::vector<Big>& A, const Big& o,
                              const std::vector<Big>& Aprime, int l_bar,
                              std::vector<Big>& D, Big& r,
                              G1& W, G1& W_prime, G1& R, G2& D_last,
                              std::vector<G1>& accum, std::vector<G1>& copW, std::vector<G1>& copR,
                              std::vector<G2>& elemY, std::vector<Big>& tildeDelta,
                              const Big& p) const;

    // Response: hat 未_{i,0} = tilde 未_{i,0} + e路r路d_i, hat 未_{i,1} = tilde 未_{i,1} + e路r.
    static std::vector<Big> DifferenceRespond(const std::vector<Big>& D, const Big& r,
                                              const std::vector<Big>& tildeDelta,
                                              const Big& e, const Big& p);

    // Verification of one Difference clause (any l虅 鈮?1).
    bool VerifyDifferenceHidden(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                                const G1& C, const std::vector<Big>& Aprime, int l_bar,
                                const G1& W, const G1& W_prime, const G1& R, const G2& D_last,
                                const std::vector<G1>& accum,
                                const std::vector<G1>& copW, const std::vector<G1>& copR,
                                const std::vector<G2>& elemY, const std::vector<Big>& deltaHat,
                                const Big& e, const Big& p) const;

    static std::vector<Big> MPEncode_set(const std::vector<Big>& S, const Big& p);
    static std::vector<Big> MPEncode(const std::vector<Big>& A, const Big& o, const Big& p);
    static std::pair<std::vector<Big>, std::vector<Big>> poly_div(const std::vector<Big>& f, const std::vector<Big>& d, const Big& p);

private:
    static bool isInSet(const Big& m, const std::vector<Big>& S);
    static std::vector<Big> setIntersection(const std::vector<Big>& S1, const std::vector<Big>& S2);
    static std::vector<Big> setDifference(const std::vector<Big>& S1, const std::vector<Big>& S2);
};

enum class MoniClauseType { Intersection, Difference };

struct PolicyClause {
    MoniClauseType type;
    std::vector<Big> set;
    int threshold;

    static PolicyClause Intersection(const std::vector<Big>& cands, int t) {
        PolicyClause c;
        c.type = MoniClauseType::Intersection; c.set = cands; c.threshold = t;
        return c;
    }
    static PolicyClause Intersection(const Big& attr) {
        PolicyClause c;
        c.type = MoniClauseType::Intersection; c.set.assign(1, attr); c.threshold = 1;
        return c;
    }
    static PolicyClause Intersection(const Big& attr, int t) {
        PolicyClause c;
        c.type = MoniClauseType::Intersection; c.set.assign(1, attr); c.threshold = t;
        return c;
    }
    static PolicyClause Difference(const std::vector<Big>& set, int t) {
        PolicyClause c;
        c.type = MoniClauseType::Difference; c.set = set; c.threshold = t;
        return c;
    }
};

// Composition: logical AND only 鈥?every clause is required, each with its own witness and pairing
// equation; construct with Single(c) or And(cs).
struct Policy {
    std::vector<PolicyClause> clauses;

    static Policy Single(const PolicyClause& c) {
        Policy p; p.clauses.push_back(c); return p;
    }
    static Policy And(std::vector<PolicyClause> cs) {
        Policy p; p.clauses = std::move(cs); return p;
    }
};

std::string ClauseDesc(const PolicyClause& c);
std::string PolicyDesc(const Policy& p);

// One clause of 蟺_M. Nothing hidden is ever written into the proof:
//   Intersection (ANY, I hidden) : `witness`=W, `W_prime`=W', `Y2`, `iotaHat`
//   Difference   (NANY, D hidden): `witness`=W, `W_prime`=W', `R`, `accum`, `D_last`,
//                                  `copW`, `copR`, `elemY`, `deltaHat`
struct ClauseProof {
    int clauseIndex;
    MoniClauseType type;
    int threshold;
    std::vector<Big> publicSet;
    G1 witness;                       // W
    G1 W_prime;                       // W' (both types)
    G2 Y2;                            // Intersection: g2^{tilde 喂(x')}
    std::vector<Big> iotaHat;         // Intersection: Sigma response {喂虃_j}_{j=0..l}
    G1 R;                             // Difference: remainder commitment a0^{媳(x')}
    std::vector<G1> accum;            // Difference: D_1 .. D_{l虅-1} (G1 chain)
    G2 D_last;                        // Difference: chain terminal D_l虅 = g2^{r^{l虅}路f_D}
    std::vector<G1> copW;             // Difference (l虅 鈮?2): {W_i} = a0^{r^{-1}q_i}
    std::vector<G1> copR;             // Difference (l虅 鈮?2): {R_i} = a0^{媳_i}
    std::vector<G2> elemY;            // Difference: per-element Sigma commitments {Y_i}
    std::vector<Big> deltaHat;        // Difference: 2路l虅 responses
    size_t size() const;
};

// Public attribute-side statement: C plus one witness per clause (no secret material); the
// credential 鈫?coefficients 鈫?commitment binding is carried by the presentation.
struct MoniProof {
    G1 commitment;
    std::vector<ClauseProof> proofs;
    // Size (G1=64 B / field element=32 B / GT=384 B): C + clause count + 危 clauses.
    size_t size() const;
};

bool VerifySetRelation(const MoniProof& proof, const PublicKey& sys, const Big& c);

bool MoniMatchesPolicy(const MoniProof& proof,
                       const Policy& policy,
                       std::string* why = nullptr);

// ---- Main path: prove / verify (constant-size 蟺, O(1) verifier) --------------
// [Design B鈥瞉 Blind coefficient signing, one G1 commitment, dummy root 0.
//   f鈾?x鈥? = x鈥猜穎(x鈥? = x鈥猜封垙(x鈥?a_i)路(x鈥?o): n+3 coefficients, f鈾痏0 = 0. The dummy root is never an
//   attribute, so it cannot satisfy a clause and the PS keys stay at x鈥瞊1..x鈥瞊{n+2} (no SRS shift).
//   C = g1^{f鈾?x鈥?} = 蟺_M.commitment (KZG); C虄 = g2^{f鈾?x鈥?} = 危_{j=1}^{n+2} f鈾痏j路峄竉j (PS messages
//   f鈾痏1..f鈾痏{n+2} under keys x鈥瞊1..x鈥瞊{n+2}).
//   Issuance is policy-free (only C' = C路g1^t is sent); 蟺_M is generated by MoniProve at
//   presentation time. The challenge binds (P, C, C虄, 蟽鈥? 蟺_M). Verification: 鈶?e(C,g2)=e(g1,C虄)
//   鈶?e(X虄+C虄,蟽鈧佲€?=e(g2,蟽鈧傗€? 鈶?challenge 鈶?KZG clause checks 鈶?policy match.
//
// 鈿?Limitations (by design):
//   路 Bearer credential: no pk_U / PoP / sid / nonce / context 鈫?presentations are transferable.
//   路 Honest prover: C' is signed with no well-formedness proof; an o aligned with a policy value is rejected only prover-side, never by the issuer.
//   路 Linkable: C and C虄 are deterministic per session (only 蟽 is re-randomised); a fresh o per session keeps sessions unlinked.
//   路 Leakage-relative ZK: NEITHER witness set is disclosed. An Intersection clause hides I (MoniPoly ANY,
//     carried only by the blinded encoding {喂_j} = r路MPEncode(I)); a Difference clause hides D and the
//     remainder 媳 (MoniPoly NANY), so the verifier sees only e(W路W', D_l虅) = e(g2, C路a0^{F_{A'}}路R^{-1}).
//     A verifier never learns A, o, f鈾?or the original 蟽; it receives only a re-randomised 蟽鈥?
//   路 蟺_M is RE-RANDOMISED per presentation (fresh r, witnesses and 危 commitments) 鈥?it is not a
//     deterministic function of (A, o, P) any more.
//   路 Still open: the Difference identity does not force f_D | F_{A'}, and R is a deterministic function
//     of (A, clause), so Difference clauses are linkable across sessions of the same user.

// Presentation: re-randomised credential 蟽鈥?plus C虄, bound by one challenge over (P, C, C虄, 蟽鈥? 蟺_M);
// C is 蟺_M.commitment and is not duplicated here.
struct MoniPresentation {
    PSCredential credential; // sigma' = PSRandomize(sigma, rho, t)
    G2 C_tilde;              // C~ = g2^{f(x')}
    GT R_t;                  // R_t = e(sigma'_1, g2)^{a_t}
    Big z_t;                 // z_t = a_t + c t
    // Size: 2*|G1| + |G2| + |GT| + |Zq| = 128 + 128 + 384 + 32 = 672 B.
    size_t size() const;
};

// Prover-side commitment C = sum_k f_k a[k] = g1^{f(x')}.
G1 MoniCommit(const PublicKey& pk, const std::vector<Big>& f);

// Prover-side C~ = sum_{j>=1} f_j X[j] = g2^{f(x')}.
G2 MoniCommitG2(const PublicKey& pk, const std::vector<Big>& f);

// Prover-side session opening: o != 0 and o not in forbidden (normally A).
Big MoniSampleOpening(const std::vector<Big>& forbidden = std::vector<Big>());

// C' = C g1^tau, the only value the issuer receives.
G1 MoniBlindPoint(const PublicKey& pk, const G1& C, const Big& tau);

// Session credential: issued once, then presented offline any number of times.
// The user retains (A, o, f); the credential is cred = (sigma, C, C~).
struct MoniSession {
    std::vector<Big> A;
    Big o;
    std::vector<Big> f;
    PSCredential cred;
    G1 C;
    G2 C_tilde;
};

// Obtain, first part: sample o, build f, C, C~, tau and C'.
struct ObtainState {
    std::vector<Big> A;
    Big o;
    std::vector<Big> f;
    G1 C;
    G2 C_tilde;
    G1 Cprime;
    Big tau;
};

ObtainState Obtain(const PublicKey& pk, const std::vector<Big>& attrs);

// Issue: input C', output bar-sigma = (sigma_1, bar-sigma_2).
PSCredential Issue(const PublicKey& pk, const SecretKey& sk, const G1& Cprime);

// Obtain, final part: unblind bar-sigma, verify it against C~, and retain (A, o, f).
MoniSession ObtainFinalize(const PublicKey& pk, const ObtainState& state,
                           const PSCredential& barSigma);

// [Presentation] (offline): build the MoniPoly first move, the PS proof first move,
// derive one common challenge c, then compute all responses.
MoniPresentation MoniProve(const PublicKey& pk, const MoniSession& session,
                           const Policy& P, MoniProof& mp_out);

// Common challenge c = H("BA-PRES-v10", pk, phi_stmt, C, C~, sigma', R_t,
// all first-round messages).  Exposed for auditing/tests.
Big MoniPresentationChallenge(const PublicKey& pk, const Policy& P,
                              const MoniProof& mp, const PSCredential& sig,
                              const G2& C_tilde, const GT& R_t);

// [Verification] five required checks, in this order 鈥?鈶?e(C,g2)=e(g1,C虄), 鈶?e(X虄+C虄,蟽鈧佲€?=e(g2,蟽鈧傗€?,
// 鈶?challenge re-derivation, 鈶?KZG set relation on C, 鈶?policy match. 鈶?ties C (the value every clause
// proof is about) to the authenticated element, so no prover can switch polynomials per clause; 鈶犫憽 cost
// 2 pairing terms each and 鈶?costs 2 per clause 鈥?never O(n).
// Verification statistics: elapsed milliseconds and group-operation counts.
struct CheckStat {
    double ms = 0;
    long pair = 0, gtpow = 0, g1 = 0, g2 = 0;
};
struct DecideStats {
    CheckStat ps, rel, match;
};

bool MoniDecide(const MoniPresentation& pr, const PublicKey& sys,
                const MoniProof& mp, const Policy& required,
                std::string* why = nullptr, DecideStats* stats = nullptr);

#endif
