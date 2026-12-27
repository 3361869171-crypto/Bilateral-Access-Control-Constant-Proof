// Interactive bilateral access-control flow.
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include "bench.h"
#include "pfc_global.h"
#include "ps_signatures.h"
#include "trusted_authority.h"
#include "monipoly.h"
#include "pedersen.h"

using namespace std;

enum class CommitMode { MoniPoly = 1, Pedersen = 2 };

inline const char* CommitModeName(CommitMode m) {
    if (m == CommitMode::Pedersen) return "Pedersen";
    return "MoniPoly";
}

// Read one int from cin. On failure: clear the error state, drop the line,
// and return def instead of leaving the variable uninitialised.
static int readIntOr(int def) {
    int v = def;
    if (!(cin >> v)) {
        cin.clear();
        cin.ignore(numeric_limits<streamsize>::max(), '\n');
        return def;
    }
    return v;
}

static void printAttrs(const string& who, const vector<Big>& attrs) {
    cout << who << " attributes:";
    for (const Big& a : attrs) cout << " " << a;
    cout << "\n";
}

static int countMatches(const vector<Big>& attrs, const vector<Big>& cands) {
    int c = 0;
    for (const auto& a : attrs)
        for (const auto& v : cands)
            if (a == v) { ++c; break; }
    return c;
}

static int countMissing(const vector<Big>& attrs, const vector<Big>& cands) {
    int c = 0;
    for (const auto& v : cands) {
        bool held = false;
        for (const auto& a : attrs) if (a == v) { held = true; break; }
        if (!held) ++c;
    }
    return c;
}

// Read one policy clause. Type 1 = intersection (peer holds), type 2 = difference (peer lacks).
static PolicyClause readClause(const string& tag, int idx, const vector<Big>& peerAttrs,
                               int maxSetSize) {
    cout << "\n  " << tag << " [Clause " << idx << "]:\n";
    cout << "    Type (1 = intersection / peer holds, 2 = difference / peer lacks): ";
    int ty = readIntOr(1);
    if (ty != 2) ty = 1;
    const char* what = (ty == 1) ? "candidate" : "forbidden";
    cout << "    " << what << " attribute count m (the peer must "
         << (ty == 1 ? "include" : "lack") << " at least t of them): ";
    int m = readIntOr(1);
    if (m < 1) m = 1;
    if (m > maxSetSize) {
        cout << "    [Info] policy set size limit = maxAttrs = " << maxSetSize
             << "; using the limit\n";
        m = maxSetSize;
    }
    cout << "    Enter " << m << " " << what << " values (the peer's attribute line is above): ";
    vector<Big> setv;
    for (int i = 0; i < m; ++i) {
        long v = 1;
        if (!(cin >> v) || v <= 0) {
            cout << "    [Warning] value must be a positive integer; using 1\n";
            cin.clear();
            cin.ignore(numeric_limits<streamsize>::max(), '\n');
            v = 1;
        }
        setv.push_back(Big(v));
    }
    cout << "    Threshold t (1.." << m << "): ";
    int t = readIntOr(1);
    if (t < 1) t = 1;
    if (t > m) t = m;
    cout << "    Selected: {";
    for (size_t i = 0; i < setv.size(); ++i)
        cout << setv[i] << (i + 1 < setv.size() ? "," : "");
    cout << "}  t=" << t;
    if (ty == 1) cout << "  Peer matches=" << countMatches(peerAttrs, setv);
    else         cout << "  Peer missing=" << countMissing(peerAttrs, setv);
    cout << "\n";
    return (ty == 1) ? PolicyClause::Intersection(setv, t)
                     : PolicyClause::Difference(setv, t);
}

// Read one policy: clause count, then one clause per iteration, combined by AND.
static Policy readPolicy(const string& label, const vector<Big>& peerAttrs, int maxSetSize) {
    cout << "\n" << label << "\n";
    cout << "  Number of clauses (1 = single clause; clauses are combined by AND): ";
    int n = readIntOr(1);
    if (n < 1) n = 1;
    vector<PolicyClause> cs;
    for (int i = 0; i < n; ++i)
        cs.push_back(readClause(label, i + 1, peerAttrs, maxSetSize));
    Policy p = Policy::And(cs);
    cout << "  Policy: " << PolicyDesc(p) << "\n";
    return p;
}

static bool precheckPolicy(const Policy& p, const vector<Big>& peerAttrs, string& why) {
    for (size_t i = 0; i < p.clauses.size(); ++i) {
        const PolicyClause& c = p.clauses[i];
        int got = (c.type == MoniClauseType::Intersection)
                    ? countMatches(peerAttrs, c.set)
                    : countMissing(peerAttrs, c.set);
        if (got < c.threshold) {
            why = "clause " + to_string(i + 1) + " " + ClauseDesc(c) +
                  ": actual " + to_string(got) + " < t=" + to_string(c.threshold);
            return false;
        }
    }
    return true;
}

// Read an attribute set: count first, then that many positive, distinct values.
static bool readAttributes(const string& who, int maxAttrs, vector<Big>& out) {
    cout << "\nEnter number of " << who << " attributes (0 to exit): ";
    int n = readIntOr(0);
    if (n == 0) return false;
    if (n < 0 || n > maxAttrs) {
        cout << "  [Error] attribute count must be 1.." << maxAttrs << "\n";
        return false;
    }

    cout << "Enter " << n << " " << who << " attributes (positive, distinct): ";
    out.clear();
    for (int i = 0; i < n; ++i) {
        long v = 0;
        if (!(cin >> v) || v <= 0) {
            cout << "  [Error] each attribute must be a positive integer\n";
            cin.clear();
            cin.ignore(numeric_limits<streamsize>::max(), '\n');
            return false;
        }
        Big b(v);
        for (const Big& x : out) {
            if (x == b) {
                cout << "  [Error] duplicate attribute: " << b << "\n";
                return false;
            }
        }
        out.push_back(b);
    }
    printAttrs(who, out);
    return true;
}

// DU -> FN under P_do, then DO -> DU under P_du.
static int runMoniFlow(const PublicKey& pk, const SecretKey& sk,
                       const vector<Big>& A_do, const vector<Big>& A_du,
                       const Policy& P_do, const Policy& P_du,
                       Bench& bench) {
    PFCContext& ctx = PFCContext::getInstance();

    bench.start("Issue (both sides)");
    ObtainState st_du = Obtain(pk, A_du);
    PSCredential blind_du = Issue(pk, sk, st_du.Cprime);
    MoniSession sess_du = ObtainFinalize(pk, st_du, blind_du);

    ObtainState st_do = Obtain(pk, A_do);
    PSCredential blind_do = Issue(pk, sk, st_do.Cprime);
    MoniSession sess_do = ObtainFinalize(pk, st_do, blind_do);
    bench.stop("Issue (both sides)");

    bench.start("Prove (both sides)");
    MoniProof mp_du;
    MoniPresentation sp_du = MoniProve(pk, sess_du, P_do, mp_du);
    MoniProof mp_do;
    MoniPresentation sp_do = MoniProve(pk, sess_do, P_du, mp_do);
    bench.stop("Prove (both sides)");

    const long p0 = ctx.pairingCount;
    const long m0 = ctx.multiPairCalls;
    bench.start("Verify (both sides)");
    string why_du;
    const bool du_ok = MoniDecide(sp_du, pk, mp_du, P_do, &why_du);
    string why_do;
    const bool do_ok = MoniDecide(sp_do, pk, mp_do, P_du, &why_do);
    bench.stop("Verify (both sides)");

    bench.recordPairing((ctx.pairingCount - p0) / 2,
                        (ctx.multiPairCalls - m0) / 2);
    bench.recordProofSize(mp_du.size() + sp_du.size());
    bench.recordResult(du_ok && do_ok);

    cout << "\n[DU -> FN] P_do: " << (du_ok ? "pass" : "fail");
    if (!du_ok) cout << " (" << why_du << ")";
    cout << "\n[DO -> DU] P_du: " << (do_ok ? "pass" : "fail");
    if (!do_ok) cout << " (" << why_do << ")";
    cout << "\n";
    return (du_ok && do_ok) ? 0 : 1;
}

// Pedersen ablation: per-attribute commitments, direct PS verification, plaintext policy check.
static int runPedersenFlow(const PublicKey& pk, const SecretKey& sk,
                           const vector<Big>& A_do, const vector<Big>& A_du,
                           const Policy& P_do, const Policy& P_du,
                           Bench& bench) {
    PFCContext& ctx = PFCContext::getInstance();

    bench.start("Issue (both sides)");
    PedersenParams ped = PedersenSetup(pk);
    PSCredential cred_do = PSSign(sk, AttributeCoefficients(A_do));
    PSCredential cred_du = PSSign(sk, AttributeCoefficients(A_du));
    bench.stop("Issue (both sides)");

    bench.start("Prove (both sides)");
    PedRelationProof pr_du = ProveRelationPedersen(ped, A_du);
    PedRelationProof pr_do = ProveRelationPedersen(ped, A_do);
    bench.stop("Prove (both sides)");

    const long p0 = ctx.pairingCount;
    const long m0 = ctx.multiPairCalls;
    bench.start("Verify (both sides)");
    string why_du;
    bool rel_du = VerifyRelationPedersen(pr_du, ped);
    bool sig_du = PSVerify(pk, AttributeCoefficients(pr_du.attrs), cred_du);
    bool pol_du = PolicySatisfiedByPlaintext(pr_du.attrs, P_do, &why_du);
    bool du_ok = rel_du && sig_du && pol_du;

    string why_do;
    bool rel_do = VerifyRelationPedersen(pr_do, ped);
    bool sig_do = PSVerify(pk, AttributeCoefficients(pr_do.attrs), cred_do);
    bool pol_do = PolicySatisfiedByPlaintext(pr_do.attrs, P_du, &why_do);
    bool do_ok = rel_do && sig_do && pol_do;
    bench.stop("Verify (both sides)");

    bench.recordPairing((ctx.pairingCount - p0) / 2,
                        (ctx.multiPairCalls - m0) / 2);
    bench.recordProofSize(pr_du.size());
    bench.recordResult(du_ok && do_ok);

    cout << "\n[DU -> FN] P_do: " << (du_ok ? "pass" : "fail");
    if (!du_ok)
        cout << " (relation=" << rel_du << ", ps=" << sig_du << ", policy=" << pol_du << ")";
    cout << "\n[DO -> DU] P_du: " << (do_ok ? "pass" : "fail");
    if (!do_ok)
        cout << " (relation=" << rel_do << ", ps=" << sig_do << ", policy=" << pol_do << ")";
    cout << "\n";
    return (du_ok && do_ok) ? 0 : 1;
}

static void printUsage() {
    cout << "Usage:\n"
         << "  ./main                  MoniPoly bilateral flow\n"
         << "  ./main --commit=moni    MoniPoly bilateral flow\n"
         << "  ./main --commit=ped     Pedersen bilateral flow\n"
         << "  ./main --help           Show this help\n";
}

int main(int argc, char** argv) {
    CommitMode mode = CommitMode::MoniPoly;

    if (argc > 1) {
        if (argc != 2) {
            printUsage();
            return 1;
        }
        const string arg = argv[1];
        if (arg == "--help" || arg == "-h") {
            printUsage();
            return 0;
        } else if (arg == "--commit=moni" || arg == "--commit=monipoly") {
            mode = CommitMode::MoniPoly;
        } else if (arg == "--commit=ped" || arg == "--commit=pedersen") {
            mode = CommitMode::Pedersen;
        } else {
            printUsage();
            return 1;
        }
    }

    PFCContext& ctx = PFCContext::getInstance();
    ctx.init();
    get_mip()->IOBASE = 10;

    try {
        Bench bench;
        bench.start("Setup");
        TrustedAuthority authority;
        SetupResult keys = authority.setup(64);
        PublicKey pk = keys.pk;
        SecretKey sk = keys.sk;
        bench.stop("Setup");

        cout << "\n[1] Setup done (maxAttrs=" << pk.n << ")\n";

        vector<Big> A_do;
        vector<Big> A_du;
        if (!readAttributes("DO", pk.n, A_do)) return 0;
        if (!readAttributes("DU", pk.n, A_du)) return 0;

        Policy P_do = readPolicy("P_do (DO's requirement on DU)", A_du, pk.n);
        Policy P_du = readPolicy("P_du (DU's requirement on DO)", A_do, pk.n);

        string why;
        if (!precheckPolicy(P_do, A_du, why)) {
            cout << "[Skip] DU attributes do not satisfy P_do: " << why << "\n";
            return 1;
        }
        if (!precheckPolicy(P_du, A_do, why)) {
            cout << "[Skip] DO attributes do not satisfy P_du: " << why << "\n";
            return 1;
        }

        cout << "\n[Scheme] " << CommitModeName(mode) << "\n";

        int rc;
        if (mode == CommitMode::MoniPoly)
            rc = runMoniFlow(pk, sk, A_do, A_du, P_do, P_du, bench);
        else
            rc = runPedersenFlow(pk, sk, A_do, A_du, P_do, P_du, bench);

        bench.print();
        return rc;
    } catch (const exception& e) {
        cout << "[Error] " << e.what() << "\n";
        return 1;
    }
}
