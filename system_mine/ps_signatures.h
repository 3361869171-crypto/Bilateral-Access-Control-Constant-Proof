// Pointcheval-Sanders multi-message signatures: sign, randomize, blind issue, verify.
#ifndef PS_SIGNATURES_H
#define PS_SIGNATURES_H

#include <stdexcept>
#include <vector>
#include "pfc_global.h"

struct PublicKey;

struct PSCredential {
    G1 sigma1;
    G1 sigma2;
};

struct PSSignKey {
    Big x;
    Big xprime;
};

// Fails if msgs is empty or some message key x'^{i+1} == 1 (forbidden).
PSCredential PSSign(const PSSignKey& sk, const std::vector<Big>& msgs);

// (sigma1,sigma2) -> (sigma1^rho, (sigma2 * sigma1^t)^rho).
PSCredential PSRandomize(const PSCredential& cred, const Big& rho, const Big& t);

// Direct PS verification on a public message vector.
bool PSVerify(const PublicKey& pk, const std::vector<Big>& msgs,
              const PSCredential& sig);

// Blind issuance on a single group element: the issuer receives only C'.
PSCredential PSBlindSign(const PSSignKey& sk, const G1& Cprime);

// sigma2 = bar-sigma2 * sigma1^{-tau}.
PSCredential PSUnblind(const PSCredential& blind, const Big& tau);

#endif
