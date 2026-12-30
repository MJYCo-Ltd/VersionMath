#ifndef VERSIONMATH_CHECK_BENCHMARK_H
#define VERSIONMATH_CHECK_BENCHMARK_H

// Private to the standalone checks; no library implementation is used here.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace CheckBenchmark
{
struct Options { int repeats{7}; unsigned size{129}; };
inline bool Parse(int argc, char** argv, Options& options, const char* option = "--benchmark")
{
    if(argc < 2 || argc > 4 || std::strcmp(argv[1], option) != 0) return false;
    for(int i = 2; i < argc; ++i)
    {
        // Bound before multiplication, including arbitrarily long arguments.
        unsigned value = 0;
        for(const char* p = argv[i]; *p; ++p)
        {
            if(*p < '0' || *p > '9' || value > 513) return false;
            value = value * 10 + unsigned(*p - '0');
        }
        if(i == 2)
        {
            if(value < 1 || value > 51) return false;
            options.repeats = int(value);
        }
        else
        {
            if(value < 3 || value > 513) return false;
            options.size = value;
        }
    }
    return true;
}

struct Values
{
    bool valid{true};
    std::vector<double> data;
    void Require(bool condition) { valid = valid && condition; }
    void Add(double value) { Require(std::isfinite(value)); data.push_back(value); }
    void AddMissing(double value)
    {
        Require(std::isfinite(value) || std::isnan(value));
        data.push_back(value);
    }
};
inline std::uint64_t Bits(double value)
{
    // A missing vertex is one semantic value, independent of NaN payload.
    if(std::isnan(value)) return UINT64_C(0x7ff8000000000000);
    std::uint64_t bits;
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}
template<class Operation, class Describe>
bool Run(const char* name, int repeats, Operation operation, Describe describe)
{
    const auto warmup = operation();
    const Values expected = describe(warmup);
    if(!expected.valid || expected.data.empty())
    {
        std::fprintf(stderr, "benchmark FAIL: %s invalid warmup\n", name);
        return false;
    }
    std::vector<double> times;
    for(int repeat = 0; repeat < repeats; ++repeat)
    {
        const auto start = std::chrono::steady_clock::now();
        const auto result = operation();
        const auto end = std::chrono::steady_clock::now();
        // Validation, fingerprints, comparison, and destruction are untimed.
        const Values actual = describe(result);
        bool same = actual.valid && actual.data.size() == expected.data.size();
        if(same) for(std::size_t i = 0; i < actual.data.size(); ++i)
            if(Bits(actual.data[i]) != Bits(expected.data[i])) { same = false; break; }
        if(!same)
        {
            std::fprintf(stderr, "benchmark FAIL: %s inconsistent result at repeat %d\n", name, repeat);
            return false;
        }
        times.push_back(std::chrono::duration<double, std::milli>(end - start).count());
    }
    std::sort(times.begin(), times.end());
    const auto middle = times.size() / 2;
    const double median = times.size() % 2 ? times[middle] : (times[middle-1] + times[middle]) * 0.5;
    std::uint64_t fingerprint = UINT64_C(14695981039346656037);
    double checksum = 0;
    for(double value : expected.data)
    {
        if(std::isfinite(value)) checksum += value;
        const auto bits = Bits(value);
        for(unsigned byte = 0; byte < 8; ++byte)
        {
            fingerprint ^= (bits >> (8 * byte)) & 255;
            fingerprint *= UINT64_C(1099511628211);
        }
    }
    if(!std::isfinite(median) || !std::isfinite(checksum)) return false;
    std::printf("bench=%s median_ms=%.17g checksum=%.17g\n", name, median, checksum);
    // Ordered IEEE-754 values, encoded least-significant byte first. The
    // fingerprint covers every scalar, including lengths, indices and NaNs.
    std::printf("fingerprint=%s values=%zu hash=%016llx\n", name, expected.data.size(),
        static_cast<unsigned long long>(fingerprint));
    return true;
}
}
#endif
