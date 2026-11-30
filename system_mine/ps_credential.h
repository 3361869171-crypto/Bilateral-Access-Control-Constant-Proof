// Pointcheval-Sanders multi-message credentials: sign, randomize, verify.
#ifndef PS_CREDENTIAL_H
#define PS_CREDENTIAL_H

#include <stdexcept>
#include <vector>
#include "pfc_global.h"


struct PSCredential {
    G1 sigma1;
    G1 sigma2;
};

struct PSSignKey {
    Big x;
    Big xprime;
};

struct PSVerifyKey {
    G2 X2;
    // Y2[j] = Ỹ_j (j = 0..maxAttrs+2). Messages are 1-based: message i uses x′^{i+1} = Y2[i+1].
    // Y2[0] = Ỹ_0 = g2 is published for completeness and is never used as a message key.
    std::vector<G2> Y2;
};

struct PSKeyPair {
    PSSignKey   sk;
    PSVerifyKey pk;
};


// Fails if msgs is empty or some message key x′^{i+1} == 1 (forbidden).
PSCredential PSSign(const PSSignKey& sk, const std::vector<Big>& msgs);
PSCredential PSRandomize(const PSCredential& cred);

// Blind issuance on a single group element (main path). The issuer never sees the messages: it is
// handed only the blinded commitment C' = C·g1^t and returns (σ1, σ2') with
//     σ1 = g1^u ,  σ2' = σ1^x · (C')^u        (u ← Zq*)
// so that σ2 = σ2'·σ1^{−t} = σ1^{x + log_{g1} C} after unblinding (PSUnblind). Message key view: the
// exponent log_{g1} C is Σ_j f♯_j·x′^j, i.e. exactly the coefficient combination f♯_1..f♯_{n+2}.
PSCredential PSBlindSign(const PSSignKey& sk, const G1& Cprime);
// σ2 = σ2'·σ1^{−t}; rejects t = 0 and degenerate blind signatures.
PSCredential PSUnblind(const PSCredential& blind, const Big& t);

// Bound check: |coefs| ≤ |pk view| (the Ỹ slice length in pp); otherwise the issued credential cannot be verified.
struct CredentialRequest {
    std::vector<Big> coefs;
};
CredentialRequest ObtainRequest(const std::vector<Big>& attributes);

// ⚠ Security boundary (read carefully): the issuer signs whatever it is given, and there is no
// well-formedness proof attached to the request. Two issuance interfaces exist:
//   • issueBlind(C') — the MoniPoly session path: the issuer sees a *single* G1 point C' = C·g1^t and
//     nothing else (not A, not o, not C, not C̃). Hiding is therefore structural, but *soundness* is
//     not: a malicious user may blind any point Z ∈ G1 and obtain σ on log_{g1} Z. The session path
//     assumes an honest prover (see the limitation note in monipoly.h).
//   • issue(coefs) / obtain(req) — plaintext coefficient signing, kept for the Pedersen reference path,
//     where the attribute vector is revealed to the verifier anyway.

// Member key: sk_ = (x, x′) is the combined secret key; pk_ is the pp slice view.
class AttributeIssuer {
public:
    AttributeIssuer(const PSSignKey& sk, const PSVerifyKey& pkView) : sk_(sk), pk_(pkView) {}

    PSCredential issue(const std::vector<Big>& coefs) const {
        return PSSign(sk_, coefs);
    }

    // ★ Main-path issuance: the only value the issuer receives is the blinded commitment C'.
    //   A, o, C and C̃ never leave the user side (no well-formedness proof is attached — the
    //   session path assumes an honest prover, see monipoly.h).
    PSCredential issueBlind(const G1& Cprime) const {
        return PSBlindSign(sk_, Cprime);
    }

    PSCredential obtain(const CredentialRequest& req) const {
        if (req.coefs.empty())
            throw std::invalid_argument("Obtain: empty credential request");
        if (req.coefs.size() + 1 > pk_.Y2.size())
            throw std::invalid_argument("Obtain: request exceeds published (merged) key view");
        return PSSign(sk_, req.coefs);
    }

    // Published view = a slice of pp (the secret key is never distributed).
    const PSVerifyKey& publicKey() const { return pk_; }

private:
    PSSignKey sk_;
    PSVerifyKey pk_;
};

// By default, verification folds the equation into e(Σ_i s_i·Y2_i, σ1) plus 2 U terms (3 multi-pairing terms in total); folding never changes the decision.
struct ZKPsVectorBinding {
    std::vector<Big> sm;
    GT Up;
    Big c;
};

// Commitment: compute Up from the given t (T3 fusion: Up = e(Σ_i t_i·Y2_i, σ1) ⇒ one pairing, zero GT exponentiations).
void SigmaCommitZkPs(const PSCredential& sig, const PSVerifyKey& pk,
                     const std::vector<Big>& msgs, const std::vector<Big>& sharedT,
                     GT& Up);

// Responses: sm_i = t_i + c·m_i.
void zkPsResponses(const std::vector<Big>& msgs, const std::vector<Big>& t,
                   const Big& challenge, std::vector<Big>& sm);

// Verify: ∏B_i^{s_i} = Up·U^c.
bool zkPsVerifyWithChallenge(const PSCredential& sig, const PSVerifyKey& pk,
                             const std::vector<Big>& responses, const GT& Up,
                             const Big& q, const Big& challenge);

#endif
