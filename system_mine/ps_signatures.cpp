// Pointcheval-Sanders multi-message signatures: sign, randomize, blind issue, verify.
#include "ps_signatures.h"
#include "monipoly.h"
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

// Sample a non-zero random element from Zq* (reject 0 so that u/t/blinds are non-degenerate).
static void randNonzero(Big& v) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    do { ctx.pfc->random(v); } while (v == 0);
}


// Derive y_i = x鈥瞊{i+1} on demand and reject pow == 1 at each step (otherwise the message key is public and the credential becomes linearly malleable); g1^x is issuer-private and is never published (N0/v8).
PSCredential PSSign(const PSSignKey& sk, const vector<Big>& msgs) {
    if (msgs.empty()) throw invalid_argument("PSSign: empty message vector");
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();

    const Big q = ctx.pfc->order();
    Big u;
    randNonzero(u);
    PSCredential cred;
    cred.sigma1 = ctx.mult(*ctx.P, u);

    // X = g1^x is issuer-private and is never published (N0/v8: publishing it enables forgery of arbitrary credentials).
    const Big a = sk.xprime % q;
    Big e = sk.x % q;
    Big pow = a;
    for (size_t i = 0; i < msgs.size(); ++i) {
        if (pow == 1) throw logic_error("PSSign: message key == 1 forbidden");
        e = (e + modmult(pow, msgs[i], q)) % q;
        pow = modmult(pow, a, q);
    }
    cred.sigma2 = ctx.mult(cred.sigma1, e);
    return cred;
}

// Randomize: (sigma1,sigma2) -> (sigma1^rho, (sigma2 * sigma1^t)^rho).
PSCredential PSRandomize(const PSCredential& cred, const Big& rho, const Big& t) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    const Big q = ctx.pfc->order();
    const Big rhoq = rho % q;
    const Big tq = t % q;
    if (rhoq == 0 || tq == 0)
        throw invalid_argument("PSRandomize: rho and t must be non-zero mod q");

    PSCredential rnd;
    rnd.sigma1 = ctx.mult(cred.sigma1, rhoq);
    rnd.sigma2 = ctx.mult(cred.sigma2 + ctx.mult(cred.sigma1, tq), rhoq);
    return rnd;
}

// Direct PS.Verify for a public message vector:
// e(sigma1, X~ * prod_j X_j^{m_j}) = e(sigma2, g2).
bool PSVerify(const PublicKey& pk, const std::vector<Big>& msgs,
              const PSCredential& sig) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (msgs.empty()) return false;
    if (sig.sigma1.g.iszero() || sig.sigma2.g.iszero()) return false;
    if (pk.X.size() < msgs.size() + 1) return false;

    G2 Ctilde;
    for (size_t i = 0; i < msgs.size(); ++i)
        Ctilde = Ctilde + ctx.mult(pk.X[i + 1], msgs[i]);
    return ctx.pairEq(pk.Xtilde + Ctilde, sig.sigma1,
                      pk.g2, sig.sigma2);
}

// Blind issuance: 蟽1 = g1^u, 蟽2' = 蟽1^x路(C')^u. The issuer works on one group element only, so the
// message vector (the attribute-derived coefficients) never reaches it.
PSCredential PSBlindSign(const PSSignKey& sk, const G1& Cprime) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    if (Cprime.g.iszero()) throw invalid_argument("PSBlindSign: blinded point is the identity");

    const Big q = ctx.pfc->order();
    Big u;
    randNonzero(u);
    PSCredential cred;
    cred.sigma1 = ctx.mult(*ctx.P, u);
    // (X = g1^x stays issuer-private; 蟽1^x路(C')^u with C' = g1^{log C + t}.)
    cred.sigma2 = ctx.mult(cred.sigma1, sk.x % q) + ctx.mult(Cprime, u);
    return cred;
}

// Unblind: 蟽2 = 蟽2'路蟽1^{鈭抰} = 蟽1^{x + log_{g1} C} 鈬?a standard PS credential on the coefficient
// combination log_{g1} C = 危_j f鈾痏j路x鈥瞊j.
PSCredential PSUnblind(const PSCredential& blind, const Big& t) {
    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc) ctx.init();
    const Big q = ctx.pfc->order();
    const Big tf = t % q;
    if (tf == 0) throw invalid_argument("PSUnblind: zero blinding factor");
    if (blind.sigma1.g.iszero() || blind.sigma2.g.iszero())
        throw invalid_argument("PSUnblind: degenerate blind signature");
    PSCredential cred;
    cred.sigma1 = blind.sigma1;
    cred.sigma2 = blind.sigma2 + ctx.mult(blind.sigma1, q - tf);
    return cred;
}

