// Set commitment and intersection/difference relation proofs over a KZG SRS.
#ifndef MONIPOLY_H
#define MONIPOLY_H


#include <vector>
#include <utility>
#include <string>
#include "pfc_global.h"
#include "trusted_authority.h"
#include "ps_credential.h"
#include "knowledge_signature.h"

// Attribute set → ascending coefficients of ∏(x′+a_i) (last entry 1); the shared encoding for PS
// credentials and commitments. Fails on an empty attribute list.
std::vector<Big> AttributeCoefficients(const std::vector<Big>& attributes);

// Polynomial layer: set commitments, KZG intersection/difference witnesses, and the shared encodings.
class MoniPoly {
public:
    G1 CommitSet(const std::vector<G1>& Y, const std::vector<Big>& A, const Big& o, const Big& p) const;
    // ---- Intersection predicate (MoniPoly ANY): I is NOT disclosed ----------------------
    // The relation proven is  e(C·a0^{F_A'}, X0) = e(W·W', r·F_I) · ... — in exponents
    //   f♯ + F_A' = r^{-1}·[X(x'+o)F_{A\I} + F_{A'\I}] · r·F_I ,
    // so the hidden set I is carried only by the blinded encoding {ι_j} = r·MPEncode(I).
    // First move: sample I ⊆ (A' ∩ A) with |I| = l and r ← Zq*, return
    //   W  = a0^{X·r^{-1}·(x'+o)·F_{A\I}}   (the X factor is the dummy root ⇒ the Y[j+1] shift)
    //   W' = a0^{r^{-1}·F_{A'\I}}
    //   Y2 = prod_{j=0}^{l} Ỹ_j^{tilde iota_j}      (fresh tilde iota per clause)
    // together with (I, r, tildeIota), which the Sigma response needs. I never leaves the prover.
    bool OpenIntersection(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                          const std::vector<Big>& A, const Big& o,
                          const std::vector<Big>& Aprime, int l,
                          std::vector<Big>& I, Big& r,
                          G1& W, G1& W_prime, std::vector<Big>& tildeIota, G2& Y2,
                          const Big& p) const;

    // Sigma response: hat iota_j = tilde iota_j + e·r·i_j, where {i_j} = MPEncode(I).
    static std::vector<Big> IntersectionRespond(const std::vector<Big>& I, const Big& r,
                                                const std::vector<Big>& tildeIota,
                                                const Big& e, const Big& p);

    // Verifies one Intersection clause:
    //   e(W·W', Y2^{-1}·prod_{j=0}^{l} Ỹ_j^{hat iota_j}) = e(C·commit(A'), g2)^{e}
    bool VerifyIntersection(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                            const G1& C, const std::vector<Big>& Aprime, int l,
                            const G1& W, const G1& W_prime, const G2& Y2,
                            const std::vector<Big>& iotaHat, const Big& e, const Big& p) const;
    // ---- Difference predicate (MoniPoly NANY), D and the remainder NOT disclosed ---------
    // f♯ = X(x'+o)F_A. For D = {d_1..d_l̄} ⊆ A'\A (|D| = l̄, f_D = ∏(X+d_i), f♯ = q·f_D + ϱ):
    //     f♯ + F_{A'} = [ q(x') + F_{A'\D}(x') ]·f_D(x') + ϱ(x'),
    // so the verifier checks  e(W·W', D_l̄) = e(g2, C·a0^{F_{A'}}·R^{-1})  with R = a0^{ϱ(x')},
    // plus the chain D_i = D_{i-1}^{δ_i} (δ_i = r(X+d_i)) and, for l̄ ≥ 2, one coprimality check per
    // element. l̄ = 1 collapses to the NAND case (R ≠ 1 alone is the non-membership test).
    bool OpenDifferenceHidden(const std::vector<G1>& Y, const std::vector<G2>& Y_tilde,
                              const std::vector<Big>& A, const Big& o,
                              const std::vector<Big>& Aprime, int l_bar,
                              std::vector<Big>& D, Big& r,
                              G1& W, G1& W_prime, G1& R, G2& D_last,
                              std::vector<G1>& accum, std::vector<G1>& copW, std::vector<G1>& copR,
                              std::vector<G2>& elemY, std::vector<Big>& tildeDelta,
                              const Big& p) const;

    // Response: hat δ_{i,0} = tilde δ_{i,0} + e·r·d_i, hat δ_{i,1} = tilde δ_{i,1} + e·r.
    static std::vector<Big> DifferenceRespond(const std::vector<Big>& D, const Big& r,
                                              const std::vector<Big>& tildeDelta,
                                              const Big& e, const Big& p);

    // Verification of one Difference clause (any l̄ ≥ 1).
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

// Composition: logical AND only — every clause is required, each with its own witness and pairing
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

// One clause of π_M. Nothing hidden is ever written into the proof:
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
    G2 Y2;                            // Intersection: g2^{tilde ι(x')}
    std::vector<Big> iotaHat;         // Intersection: Sigma response {ι̂_j}_{j=0..l}
    G1 R;                             // Difference: remainder commitment a0^{ϱ(x')}
    std::vector<G1> accum;            // Difference: D_1 .. D_{l̄-1} (G1 chain)
    G2 D_last;                        // Difference: chain terminal D_l̄ = g2^{r^{l̄}·f_D}
    std::vector<G1> copW;             // Difference (l̄ ≥ 2): {W_i} = a0^{r^{-1}q_i}
    std::vector<G1> copR;             // Difference (l̄ ≥ 2): {R_i} = a0^{ϱ_i}
    std::vector<G2> elemY;            // Difference: per-element Sigma commitments {Y_i}
    std::vector<Big> deltaHat;        // Difference: 2·l̄ responses
    size_t size() const;
};

// Public attribute-side statement: C plus one witness per clause (no secret material); the
// credential ↔ coefficients ↔ commitment binding is carried by the presentation.
struct MoniProof {
    G1 commitment;
    std::vector<ClauseProof> proofs;
    // Size (G1=64 B / field element=32 B / GT=384 B): C + clause count + Σ clauses.
    size_t size() const;
};

MoniProof ProveSetRelation(const SystemParams& sys,
                           const std::vector<Big>& attributes,
                           const Big& opening,
                           const Policy& policy);

bool VerifySetRelation(const MoniProof& proof, const SystemParams& sys);

bool MoniMatchesPolicy(const MoniProof& proof,
                       const Policy& policy,
                       std::string* why = nullptr);

// ---- Main path: prove / verify (constant-size π, O(1) verifier) --------------
// [Design B′] Blind coefficient signing, one G1 commitment, dummy root 0.
//   f♯(x′) = x′·f(x′) = x′·∏(x′+a_i)·(x′+o): n+3 coefficients, f♯_0 = 0. The dummy root is never an
//   attribute, so it cannot satisfy a clause and the PS keys stay at x′^1..x′^{n+2} (no SRS shift).
//   C = g1^{f♯(x′)} = π_M.commitment (KZG); C̃ = g2^{f♯(x′)} = Σ_{j=1}^{n+2} f♯_j·Ỹ_j (PS messages
//   f♯_1..f♯_{n+2} under keys x′^1..x′^{n+2}).
//   Issuance is policy-free (only C' = C·g1^t is sent); π_M is generated by MoniProve at
//   presentation time. The challenge binds (P, C, C̃, σ′, π_M). Verification: ① e(C,g2)=e(g1,C̃)
//   ② e(X̃+C̃,σ₁′)=e(g2,σ₂′) ③ challenge ④ KZG clause checks ⑤ policy match.
//
// ⚠ Limitations (by design):
//   · Bearer credential: no pk_U / PoP / sid / nonce / context → presentations are transferable.
//   · Honest prover: C' is signed with no well-formedness proof; an o aligned with a policy value is rejected only prover-side, never by the issuer.
//   · Linkable: C and C̃ are deterministic per session (only σ is re-randomised); a fresh o per session keeps sessions unlinked.
//   · Leakage-relative ZK: NEITHER witness set is disclosed. An Intersection clause hides I (MoniPoly ANY,
//     carried only by the blinded encoding {ι_j} = r·MPEncode(I)); a Difference clause hides D and the
//     remainder ϱ (MoniPoly NANY), so the verifier sees only e(W·W', D_l̄) = e(g2, C·a0^{F_{A'}}·R^{-1}).
//     A verifier never learns A, o, f♯ or the original σ; it receives only a re-randomised σ′.
//   · π_M is RE-RANDOMISED per presentation (fresh r, witnesses and Σ commitments) — it is not a
//     deterministic function of (A, o, P) any more.
//   · Still open: the Difference identity does not force f_D | F_{A'}, and R is a deterministic function
//     of (A, clause), so Difference clauses are linkable across sessions of the same user.

// Presentation: re-randomised credential σ′ plus C̃, bound by one challenge over (P, C, C̃, σ′, π_M);
// C is π_M.commitment and is not duplicated here.
struct MoniPresentation {
    PSCredential credential; // σ′ = PSRandomize(σ)
    G2 C_tilde;              // C̃ = g2^{f♯(x′)}
    Big c;                   // c = H(domain, P, C, C̃, σ′, π_M) (re-derived by the verifier)
    // Size: 2·|G1| + |G2| + |Zq| = 128 + 128 + 32 = 288 B — constant, no dependence on n.
    size_t size() const;
};

// Prover-side KZG commitment C = Σ_k f♯_k·Y[k] = g1^{f♯(x′)} (the only O(n) G1 object; shared with π_M).
G1 MoniCommit(const SystemParams& sys, const std::vector<Big>& f);

// Prover-side C̃ = Σ_{j≥1} f♯_j·Ỹ_j = g2^{f♯(x′)}: O(n) G2 mults, needs Ỹ up to index n+2.
// f♯_0 = 0 fills the Ỹ_0 slot, so the index is j (no x′-shift).
G2 MoniCommitG2(const SystemParams& sys, const std::vector<Big>& f);

// Prover-side session opening: o ≠ 0 and o ∉ forbidden (typically A). It takes no Policy (issuance is
// policy-free), so "o must not be aligned with a policy value" is enforced at prove time by
// ProveSetRelationCore, not here. ⚠ Self-check only: an o equal to a policy value would forge that
// clause, and the issuer (which sees only C') cannot prevent it — honest-prover assumption.
Big MoniIssuerSampleOpening(const std::vector<Big>& forbidden = std::vector<Big>());

// C' = C·g1^t (t ← Zq* unless given) — the only value the issuer ever receives.
G1 MoniBlindPoint(const SystemParams& sys, const G1& C, const Big& t);

// Session credential: issued once (blindly), then presented offline any number of times.
// st = (A, o, f♯) is prover-local; only C′ = C·g1^t is sent to the issuer at issuance.
struct MoniSession {
    std::vector<Big> A; // A — prover-local, never sent to the issuer
    Big o;
    std::vector<Big> f; // f♯ = x′·∏(x′+a_i)·(x′+o): n+3 coefficients, f♯_0 = 0
    PSCredential cred;  // σ over the n+2 messages f♯_1..f♯_{n+2}
    G1 C;               // C = g1^{f♯(x′)} (also π_M.commitment)
    G2 C_tilde;         // C̃ = g2^{f♯(x′)}
};

// [Issuance] (the only online step): checks the (A,o) contract, builds f♯, computes C/C̃, then runs the
// blind flow C' → issueBlind → PSUnblind; throws runtime_error/invalid_argument on any violation.
// Policy-free by construction: no Policy argument, no π_M (MoniProve produces it at presentation time),
// and only C' is sent — the issuer learns neither A nor o and cannot link issuances (honest prover).
MoniSession MoniSessionInit(const SystemParams& sys, const std::vector<Big>& attrs,
                            const Big& o, const AttributeIssuer& issuer);

// [Presentation] (offline): builds π_M over (st, P), re-randomises σ, derives one challenge over
// (P, C, C̃, σ′, π_M). Credential part O(1); π_M costs O(n) once. mp_out is overwritten (unspecified on
// throw) — pass the same object to MoniDecide so the verifier checks this very π_M.
MoniPresentation MoniProve(const SystemParams& sys, const MoniSession& session,
                           const PSVerifyKey& issuerPub, const Policy& P, MoniProof& mp_out);

// c = H("BA-PRES-v10", P, C, C̃, σ′, π_M), C taken from mp.commitment; the single implementation used
// by MoniProve and MoniDecide, exposed for auditing/tests so c can be re-derived for any (mp, σ′, C̃).
Big MoniPresentationChallenge(const Policy& P, const MoniProof& mp,
                              const PSCredential& sig, const G2& C_tilde);

// [Verification] five required checks, in this order — ① e(C,g2)=e(g1,C̃), ② e(X̃+C̃,σ₁′)=e(g2,σ₂′),
// ③ challenge re-derivation, ④ KZG set relation on C, ⑤ policy match. ① ties C (the value every clause
// proof is about) to the authenticated element, so no prover can switch polynomials per clause; ①② cost
// 2 pairing terms each and ④ costs 2 per clause — never O(n).
bool MoniDecide(const MoniPresentation& pr, const PSVerifyKey& issuerPub,
                const SystemParams& sys,
                const MoniProof& mp, const Policy& required,
                std::string* why = nullptr, DecideStats* stats = nullptr);

#endif
