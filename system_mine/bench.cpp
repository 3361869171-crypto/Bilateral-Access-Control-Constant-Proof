#include "bench.h"

#include <iomanip>
#include <iostream>

using namespace std;

static double mean(const vector<double>& v) {
    if (v.empty()) return 0.0;
    double s = 0.0;
    for (double x : v) s += x;
    return s / static_cast<double>(v.size());
}

void Bench::start(const string& stage) {
    start_[stage] = chrono::high_resolution_clock::now();
}

void Bench::stop(const string& stage) {
    auto it = start_.find(stage);
    if (it == start_.end()) return;

    const auto now = chrono::high_resolution_clock::now();
    const double ms = chrono::duration<double, milli>(now - it->second).count();

    if (times_.find(stage) == times_.end())
        order_.push_back(stage);

    times_[stage].push_back(ms);
    start_.erase(it);
}

void Bench::recordProofSize(size_t bytes) {
    proofSize_ = bytes;
}

void Bench::recordPairing(long terms, long calls) {
    pairingTerms_ = terms;
    multiPairCalls_ = calls;
}

void Bench::recordResult(bool ok) {
    ++runs_;
    if (ok) ++pass_;
}

void Bench::print() const {
    cout << left << setw(24) << "Stage" << "Mean (ms)\n";

    for (const string& stage : order_) {
        const auto it = times_.find(stage);
        if (it != times_.end())
            cout << left << setw(24) << stage << mean(it->second) << "\n";
    }

    cout << "Proof size (per side): " << proofSize_ << " B\n";
    cout << "Pairing terms (per side): " << pairingTerms_
         << ", multiPair calls (per side): " << multiPairCalls_ << "\n";
    cout << "Result: " << pass_ << "/" << runs_ << " pass\n";
}
