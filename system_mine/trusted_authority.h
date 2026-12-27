// TA Setup: pk = (g1, g2, {a_j, X_j}_{j=1}^{n+2}, X~), sk = (x, x').
#ifndef TRUSTED_AUTHORITY_H
#define TRUSTED_AUTHORITY_H

#include <vector>
#include "pfc_global.h"
#include "ps_signatures.h"


// Public key pk.  The vectors hold the MoniPoly parameters a_j = g1^{x'^j}
// and X_j = g2^{x'^j}; index 0 stores the bases a_0 = g1 and X_0 = g2.
struct PublicKey {
    G1 g1;
    G2 g2;
    int n;

    G2 Xtilde;              // X~ = g2^x

    std::vector<G1> a;      // a[0] = g1, a[j] = a_j for j = 1..n+2
    std::vector<G2> X;      // X[0] = g2, X[j] = X_j for j = 1..n+2
};

// The PS signing key is the setup secret key, sk = (x, x').
using SecretKey = PSSignKey;

struct SetupResult {
    PublicKey pk;
    SecretKey sk;
};

class TrustedAuthority {
public:
    // Setup(1^k, n) -> (pk, sk).
    SetupResult setup(int n);
};

#endif
