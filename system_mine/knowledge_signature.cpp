// SoK over the coefficient vector (Pedersen ablation path only) and its single decision entry point.
#include "knowledge_signature.h"
#include "pedersen.h"
#include "monipoly.h"
#include "fs_transcript.h"
#include <stdexcept>
using namespace std;

static bool hasDuplicates(const vector<Big>& v) {
    for (size_t i = 0; i < v.size(); ++i)
        for (size_t j = i + 1; j < v.size(); ++j)
            if (v[i] == v[j]) return true;
    return false;
}

// ---- Canonical encoding of the Fiat–Shamir challenge c (prevents byte-stream ambiguity from yielding forged statements) ----


// Identity-proof size for the Pedersen ablation: credential σ′ + responses s (one per coefficient, O(n)) + Up + challenge c.
size_t CoeffKnowledgeSignature::size() const {
    const size_t G1B  = size_of_g1_fixed(credential.sigma1);
    const size_t BIGB = BN_FIELD_BYTES;
    const size_t GTB  = 12 * BIGB;

    size_t total = 2 * G1B;
    total += 4 + bind.sm.size() * BIGB;
    total += GTB;
    total += BIGB;
    return total;
}

// Domain-separation label "SOK-LINK-v8|MODE-PED" ⇒ never confused with main-path transcripts.
static Big pedChallenge(const SystemParams& sys,
                        const std::string& bound, // statement/context label
                        const PSCredential& sig,
                        const std::vector<PSVerifyKey>& pks,
                        const GT& Up,
                        const PedRelationProof& pr) {
    PFCContext& ctx = PFCContext::getInstance();
    ctx.pfc->start_hash();
    // A different domain-separation label from the main path ⇒ the two modes' transcripts never collide.
    fsAbsorb(ctx.pfc, std::string("SOK-LINK-v8|MODE-PED"));
    fsAbsorb(ctx.pfc, bound); // statement/context label
    fsAbsorb(ctx.pfc, sys.g1);
    fsAbsorb(ctx.pfc, sys.g2);
    fsAbsorb(ctx.pfc, sys.h);
    fsAbsorb(ctx.pfc, sys.Xtilde1);
    fsAbsorb(ctx.pfc, Big((long)sys.Y.size()));
    fsAbsorb(ctx.pfc, Big((long)sys.Y_tilde.size()));
    // [Public values of the reference-mode relation proof]: per-attribute commitments + plaintext attributes + blinds
    fsAbsorb(ctx.pfc, Big((long)pr.com.size()));
    for (const G1& e : pr.com) fsAbsorb(ctx.pfc, e);
    fsAbsorb(ctx.pfc, Big((long)pr.attrs.size()));
    for (const Big& v : pr.attrs) fsAbsorb(ctx.pfc, v);
    fsAbsorb(ctx.pfc, Big((long)pr.blinds.size()));
    for (const Big& b : pr.blinds) fsAbsorb(ctx.pfc, b);
    fsAbsorb(ctx.pfc, sig.sigma1);
    fsAbsorb(ctx.pfc, sig.sigma2);
    fsAbsorb(ctx.pfc, Big((long)pks.size()));
    for (const PSVerifyKey& pk : pks) {
        fsAbsorb(ctx.pfc, pk.X2);
        for (const G2& e : pk.Y2) fsAbsorb(ctx.pfc, e);
    }
    // GT commitment on the identity-proof side (Up = ∏B_i^{t_i}, same as MoniPoly mode)
    fsAbsorb(ctx.pfc, Up);
    return ctx.pfc->finish_hash_to_group() % ctx.pfc->order();
}

CoeffKnowledgeSignature SignOfKnowledgeCoeffPed(const SystemParams& sys,
                                                const PSCredential& credential,
                                                const PSVerifyKey& issuerPub,
                                                const std::string& msg,
                                                const PedRelationProof& pr) {
    // [P0 fix] The credential must cover exactly the plaintext attributes presented in pr: the coefficient vector is derived uniquely from pr.attrs.
    const std::vector<Big>& attributes = pr.attrs;
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();

    const int n = (int)attributes.size();
    if (n < 1) throw std::invalid_argument("no attributes");
    if (n > sys.maxAttrs) throw std::invalid_argument("attributes exceed maxAttrs");
    if (hasDuplicates(attributes)) throw std::invalid_argument("attributes must be a set (no duplicates)");

    // 1) Coefficient vector (the credential still signs it — consistent with MoniPoly mode ⇒ identical credential semantics across modes).
    std::vector<Big> coefs = AttributeCoefficients(attributes);
    const size_t n1 = coefs.size();
    // Y2[j] = Ỹ_j and messages are 1-based: coefficient i is signed under Y2[i+1] ⇒ n1+1 entries needed.
    if (issuerPub.Y2.size() < n1 + 1)
        throw std::invalid_argument("public key view (pp slice) does not cover the coefficient count");

    // 2) Draw a fresh set of Σ random t, compute Up, and self-check that credential messages == coefficients.
    PSCredential sig = PSRandomize(credential);
    std::vector<Big> t(n1);
    for (size_t j = 0; j < n1; ++j) ctx.pfc->random(t[j]);
    GT Up;
    SigmaCommitZkPs(sig, issuerPub, coefs, t, Up);

    // 3) Unified challenge (Pedersen mode).
    const Big c = pedChallenge(sys, msg, sig, std::vector<PSVerifyKey>{issuerPub}, Up, pr);

    // 4) Responses sm_i = t_i + c·q_i + assembly (this mode carries only the identity proof).
    CoeffKnowledgeSignature ks;
    ks.credential = sig;
    ks.bind.Up = Up;
    ks.bind.c = c;
    zkPsResponses(coefs, t, c, ks.bind.sm);
    return ks;
}

// [Reference-mode verification] Recompute c = pedChallenge and require it to equal ks.bind.c (defensive), then verify zkPsVerifyWithChallenge(ks.bind.sm, ks.bind.Up).
bool VerifyKnowledgeSignatureCoeffPed(const CoeffKnowledgeSignature& ks,
                                      const PSVerifyKey& issuerPub,
                                      const SystemParams& sys,
                                      const std::string& msg,
                                      const PedRelationProof& pr) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (issuerPub.Y2.size() < 2) return false; // need at least Y2[1] = Ỹ_1 (first message key)
    const Big q = ctx.pfc->order();

    const Big c = pedChallenge(sys, msg, ks.credential,
                               std::vector<PSVerifyKey>{issuerPub}, ks.bind.Up, pr);
    if (!(c == ks.bind.c)) return false; // defensive: the prover-recorded challenge must match the recomputation
    // This mode verifies only the identity proof (credential messages = presented coefficients); relation verification is delegated to VerifyRelationPedersen.
    return zkPsVerifyWithChallenge(ks.credential, issuerPub, ks.bind.sm, ks.bind.Up, q, c);
}

// [Reference-mode single entry] ① VerifyKnowledgeSignatureCoeffPed ∧ ② VerifyRelationPedersen ∧ ③ PolicySatisfiedByPlaintext (plaintext policy), all required; per-step timings go to stats.
bool DecidePresentationPed(const CoeffKnowledgeSignature& ks,
                           const PSVerifyKey& issuerPub,
                           const SystemParams& sys,
                           const std::string& msg,
                           const PedRelationProof& pr,
                           const Policy& required,
                           std::string* why,
                           DecideStats* stats) {
    PFCContext& ctx = PFCContext::getInstance();

    Timer t1;
    long p0 = ctx.pairingCount, g0 = ctx.gtPowCount, m0 = ctx.g1MultCount, n0 = ctx.g2MultCount;
    bool ok1 = VerifyKnowledgeSignatureCoeffPed(ks, issuerPub, sys, msg, pr);
    long p1 = ctx.pairingCount, g1c = ctx.gtPowCount, m1c = ctx.g1MultCount, n1c = ctx.g2MultCount;
    if (stats) { stats->sok.ms = t1.elapsed_ms(); stats->sok.pair = p1 - p0;
                 stats->sok.gtpow = g1c - g0; stats->sok.g1 = m1c - m0; stats->sok.g2 = n1c - n0; }

    Timer t2;
    bool ok2 = VerifyRelationPedersen(pr, sys);
    long p2 = ctx.pairingCount, g2c = ctx.gtPowCount, m2c = ctx.g1MultCount, n2c = ctx.g2MultCount;
    if (stats) { stats->rel.ms = t2.elapsed_ms(); stats->rel.pair = p2 - p1;
                 stats->rel.gtpow = g2c - g1c; stats->rel.g1 = m2c - m1c; stats->rel.g2 = n2c - n1c; }

    Timer t3;
    bool ok3 = PolicySatisfiedByPlaintext(pr.attrs, required, why);
    if (stats) { stats->match.ms = t3.elapsed_ms(); stats->match.pair = ctx.pairingCount - p2;
                 stats->match.gtpow = ctx.gtPowCount - g2c;
                 stats->match.g1 = ctx.g1MultCount - m2c; stats->match.g2 = ctx.g2MultCount - n2c; }

    if (!ok1) { if (why) *why = "identity proof (SoK, Pedersen mode) verification failed"; return false; }
    if (!ok2) { if (why) *why = "relation verification failed (Pedersen commitment ↔ opening mismatch)"; return false; }
    return ok3;
}
