// TA Setup: pk = (g1, g2, {a_j, X_j}_{j=1}^{n+2}, X~), sk = (x, x').
#include "trusted_authority.h"
#include <stdexcept>

SetupResult TrustedAuthority::setup(int n) {
    if (n < 1)
        throw std::invalid_argument("Setup: n must be >= 1");

    PFCContext& ctx = PFCContext::getInstance();
    if (!ctx.pfc)
        ctx.init();

    const Big q = ctx.pfc->order();

    // sk = (x, x').  Exclude x' = 1 because x'^j = 1 would make every
    // message key X_j equal to g2.
    SecretKey sk;
    do {
        ctx.pfc->random(sk.x);
        sk.x %= q;
    } while (sk.x == 0);

    do {
        ctx.pfc->random(sk.xprime);
        sk.xprime %= q;
    } while (sk.xprime == 0 || sk.xprime == 1);

    PublicKey pk;
    pk.g1 = *ctx.P;
    pk.g2 = *ctx.Q;
    pk.n = n;

    // X~ = g2^x.
    pk.Xtilde = ctx.mult(pk.g2, sk.x);

    // a_0 = g1, X_0 = g2; a_j = g1^{x'^j}, X_j = g2^{x'^j}.
    pk.a.resize(static_cast<size_t>(n) + 3);
    pk.X.resize(static_cast<size_t>(n) + 3);
    pk.a[0] = pk.g1;
    pk.X[0] = pk.g2;

    Big pow = sk.xprime;
    for (int j = 1; j <= n + 2; ++j) {
        pk.a[j] = ctx.mult(pk.g1, pow);
        pk.X[j] = ctx.mult(pk.g2, pow);
        pow = modmult(pow, sk.xprime, q);
    }

    return {pk, sk};
}
