// SoK (Pedersen reference mode) and the constant-size MoniPoly main path.
#ifndef KNOWLEDGE_SIGNATURE_H
#define KNOWLEDGE_SIGNATURE_H

#include <vector>
#include <string>
#include "pfc_global.h"
#include "ps_credential.h"
#include "trusted_authority.h"
struct Policy;
struct PedRelationProof;

// This module handles the [identity proof] of the Pedersen reference mode: the prover holds a PS
// multi-message signature over the coefficient vector (neither coefficients nor blinds are revealed).
// ⚠ The MoniPoly main path does not use this module: there the credential is also issued over the
// n+2 coefficients (Design B, coefficient signing), but it is shown by direct PS verification plus
// the single cross-group anchor — no response vector, hence O(1) verification (see monipoly.h).

// ① Same SRS-basis representation + opening relation; ② credential messages = this coefficient set (sharing the same responses s_i) ⇒ signed coefficients = committed coefficients = polynomial coefficients = the same attribute set.
struct CoeffKnowledgeSignature {
    PSCredential credential;
    ZKPsVectorBinding bind; // credential-side binding: Up = ∏B_i^{t_i} + responses s_i + challenge c (Pedersen mode only)

    size_t size() const;
};


// CheckStat: ms + pair/gtpow/g1/g2; DecideStats groups stats by step: sok (① identity proof) / rel (② set relation) / match (③ policy).
struct CheckStat { double ms = 0; long pair = 0, gtpow = 0, g1 = 0, g2 = 0; };
struct DecideStats { CheckStat sok, rel, match; };

// NOTE: no anti-replay layer in this build (no sid / nonce state); msg is a plain statement label.

// Challenge domain-separation label "MODE-PED" ⇒ cross-mode reuse is always rejected; ⚠ [P0 fix] the coefficient vector must be derived only from pr.attrs (otherwise "a credential for A_cred + plaintext A_fake" enables unauthorized claims).
CoeffKnowledgeSignature SignOfKnowledgeCoeffPed(const SystemParams& sys,
                                                const PSCredential& credential,
                                                const PSVerifyKey& issuerPub,
                                                const std::string& msg,
                                                const PedRelationProof& pr);

bool VerifyKnowledgeSignatureCoeffPed(const CoeffKnowledgeSignature& ks,
                                      const PSVerifyKey& issuerPub,
                                      const SystemParams& sys,
                                      const std::string& msg,
                                      const PedRelationProof& pr);

bool DecidePresentationPed(const CoeffKnowledgeSignature& ks,
                           const PSVerifyKey& issuerPub,
                           const SystemParams& sys,
                           const std::string& msg,
                           const PedRelationProof& pr,
                           const Policy& required,
                           std::string* why = nullptr,
                           DecideStats* stats = nullptr);

#endif
