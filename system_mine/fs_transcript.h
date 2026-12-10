// Fixed-width, unambiguous Fiat-Shamir transcript.
#ifndef FS_TRANSCRIPT_H
#define FS_TRANSCRIPT_H


#include <string>
#include "pfc_global.h"
#include "monipoly.h"

// [Fallback] Negative/oversized values or bytes too large (defensive; unreachable in the normal domain) ⇒ original cotstr implementation with unchanged semantics.
inline std::string fsHexFixed(const Big& v, size_t bytes) {
    static const char* HX = "0123456789ABCDEF";
    if (v >= 0 && bytes <= 64 && logb2(v.getbig()) <= (int)(bytes * 8)) {
        char buf[64];
        to_binary(v, (int)bytes, buf, TRUE);
        std::string s;
        s.resize(bytes * 2);
        for (size_t i = 0; i < bytes; ++i) {
            const unsigned char b = (unsigned char)buf[i];
            s[2 * i]     = HX[b >> 4];
            s[2 * i + 1] = HX[b & 0xF];
        }
        return s;
    }
    miracl* mip = get_mip();
    const int old = mip->IOBASE;
    mip->IOBASE = 16;
    char buf[4096];
    cotstr(v.getbig(), buf);
    mip->IOBASE = old;
    std::string s(buf);
    const size_t want = bytes * 2;
    if (s.size() < want) s.insert(0, want - s.size(), '0');
    return s;
}

inline std::string fsHexBytes(const char* data, size_t len) {
    static const char* H = "0123456789abcdef";
    std::string out;
    out.reserve(2 * len);
    for (size_t i = 0; i < len; ++i) {
        const unsigned char b = (unsigned char)data[i];
        out.push_back(H[b >> 4]);
        out.push_back(H[b & 0xF]);
    }
    return out;
}

inline void fsFeed(PFC* pfc, char tag, const std::string& hex) {
    const std::string len = std::to_string(hex.size());
    std::string env;
    env.reserve(10 + hex.size());
    env.push_back(tag);
    if (len.size() < 8) env.append(8 - len.size(), '0');
    env += len;
    env.push_back(':');
    env += hex;
    pfc->add_to_hash((char*)env.c_str());
}


// Per-type field encoding (overloads make the absorbed type and fixed width explicit at each call site).
inline void fsAbsorb(PFC* pfc, const Big& v)    { fsFeed(pfc, 'B', fsHexFixed(v, 32)); }
inline void fsAbsorb(PFC* pfc, const std::string& s) { fsFeed(pfc, 'S', fsHexBytes(s.data(), s.size())); }
inline void fsAbsorb(PFC* pfc, const G1& p) {
    Big X, Y; p.g.get(X, Y);
    fsFeed(pfc, '1', fsHexFixed(X, 32) + fsHexFixed(Y, 32));
}
inline void fsAbsorb(PFC* pfc, const G2& p) {
    ECn2 pt = p.g; ZZn2 X, Y; pt.get(X, Y);
    ZZn a, b, c, d; X.get(a, b); Y.get(c, d);
    fsFeed(pfc, '2', fsHexFixed((Big)a, 32) + fsHexFixed((Big)b, 32) +
                     fsHexFixed((Big)c, 32) + fsHexFixed((Big)d, 32));
}
inline void fsAbsorb(PFC* pfc, const GT& t) {
    ZZn12 v = t.g; ZZn4 u; v.get(u); ZZn2 l, h; u.get(l, h);
    ZZn a, b, c, d; l.get(a, b); h.get(c, d);
    fsFeed(pfc, 'T', fsHexFixed((Big)a, 32) + fsHexFixed((Big)b, 32) +
                     fsHexFixed((Big)c, 32) + fsHexFixed((Big)d, 32));
}

// One clause, first-move fields only (no Sigma response): everything the verifier must see before the
// challenge is derived. Only the fields that carry information for THIS clause type are absorbed — the
// unused ones hold default-constructed points, and a point at infinity has no canonical encoding to rely
// on. Neither witness set is absorbed, because neither is transmitted.
inline void hashClauseFirstMove(PFC* pfc, const ClauseProof& c) {
    fsAbsorb(pfc, Big((long)c.clauseIndex));
    fsAbsorb(pfc, Big(static_cast<long>(c.type)));
    fsAbsorb(pfc, Big((long)c.threshold));
    for (const Big& r : c.publicSet) fsAbsorb(pfc, r);
    fsAbsorb(pfc, c.witness);   // W
    fsAbsorb(pfc, c.W_prime);   // W'
    if (c.type == MoniClauseType::Intersection) {
        fsAbsorb(pfc, c.Y2);    // Intersection: Sigma commitment on {ι̃_j}
    } else {
        fsAbsorb(pfc, c.R);     // Difference: remainder commitment
        for (const G1& d : c.accum) fsAbsorb(pfc, d);   // Difference: chain D_1 .. D_{l̄-1}
        fsAbsorb(pfc, c.D_last);// Difference: chain terminal
        for (const G1& w : c.copW) fsAbsorb(pfc, w);    // Difference: {W_i}
        for (const G1& r : c.copR) fsAbsorb(pfc, r);    // Difference: {R_i}
        for (const G2& y : c.elemY) fsAbsorb(pfc, y);   // Difference: per-element commitments
    }
}

// The first move of π_M. This is what the *inner* Fiat--Shamir challenge of the set-relation proof is
// derived from (see setRelationChallenge in monipoly.cpp): the Sigma responses depend on that challenge,
// so the challenge can only cover the data that exists before them.
inline void hashFirstMove(PFC* pfc, const MoniProof& p) {
    fsAbsorb(pfc, p.commitment);
    fsAbsorb(pfc, Big((long)p.proofs.size()));
    for (const ClauseProof& c : p.proofs) hashClauseFirstMove(pfc, c);
}

// Full π_M, including the Sigma responses ({ι̂_j} for Intersection, {δ̂_j} for Difference). Used by the
// *outer* presentation challenge c = H(domain, P, C, C̃, σ′, π_M), which must bind every byte.
inline void hashProof(PFC* pfc, const MoniProof& p) {
    hashFirstMove(pfc, p);
    for (const ClauseProof& c : p.proofs) {
        for (const Big& r : c.iotaHat) fsAbsorb(pfc, r);
        for (const Big& r : c.deltaHat) fsAbsorb(pfc, r);
    }
}

// Deterministic encoding of a *policy statement* P (the statement behind the presentation challenge):
// clause count, then per clause {type, threshold, |set|, set...}. Statement only — no witness, no KZG
// commitment — so prover and verifier re-derive it identically from their own Policy.
// Goal: changing P in any way (a threshold, a set element, the clause order or the clause count) ⇒ c
// changes ⇒ a presentation made for one policy cannot be replayed against another.
inline void hashPolicy(PFC* pfc, const Policy& p) {
    fsAbsorb(pfc, Big((long)p.clauses.size()));
    for (const PolicyClause& c : p.clauses) {
        fsAbsorb(pfc, Big(static_cast<long>(c.type)));
        fsAbsorb(pfc, Big((long)c.threshold));
        fsAbsorb(pfc, Big((long)c.set.size()));
        for (const Big& v : c.set) fsAbsorb(pfc, v);
    }
}

#endif
