#ifndef BENCH_H
#define BENCH_H

#include <chrono>
#include <cstddef>
#include <map>
#include <string>
#include <vector>

class Bench {
public:
    void start(const std::string& stage);
    void stop(const std::string& stage);

    void recordProofSize(size_t bytes);
    void recordPairing(long terms, long calls);
    void recordResult(bool ok);

    void print() const;

private:
    std::map<std::string, std::chrono::high_resolution_clock::time_point> start_;
    std::map<std::string, std::vector<double>> times_;
    std::vector<std::string> order_;

    size_t proofSize_ = 0;
    long pairingTerms_ = 0;
    long multiPairCalls_ = 0;
    int pass_ = 0;
    int runs_ = 0;
};

#endif
