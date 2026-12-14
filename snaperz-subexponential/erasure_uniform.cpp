// Uniform growth lower bounds from finite deletion records.
// Build with g++ -O3 -std=c++17 erasure_uniform.cpp -o /tmp/erasure_uniform
#include "erasure_driver.h"

#include <algorithm>
#include <charconv>
#include <iostream>
#include <limits>
#include <numeric>
#include <string_view>
#include <vector>

namespace {
using namespace snaperz_erasure;
using Weight = std::uint64_t;
using Values = std::vector<Weight>;
using Words = std::vector<Index>;
constexpr Index none = std::numeric_limits<Index>::max();

struct Lookup {
    const Words& words;
    int skip;
    Words bucket;

    Lookup(const Words& words, int h) : words(words), skip(std::max(0, h-16)),
                                      bucket((1u << (h-skip))+1) {
        for (Index w : words) ++bucket[1+(w >> skip)];
        std::partial_sum(bucket.begin(), bucket.end(), bucket.begin());
    }

    Index find(Index w) const {
        Index b = w >> skip;
        auto p = std::lower_bound(words.begin()+bucket[b], words.begin()+bucket[b+1], w);
        return (p == words.end() || *p != w) ? none : Index(p-words.begin());
    }

    Words growths(int h) const {
        Row singleton;
        singleton.size = singleton.a[0] = 1;
        Driver driver(singleton);
        Words out;
        out.reserve(words.size());
        for (Index w : words) {
            Index j = find(driver.drive(w, h, false));
            if (j == none) throw std::logic_error("infeasible insertion");
            out.push_back(j);
        }
        return out;
    }
};

// The positive 4^h q(w,1/4) sum to 4^h, so 62 bits suffice.
Words feasible(int horizon) {
    Words words{0};
    Values q{1};
    for (int h = 0; h < horizon; ++h) {
        Values zero(q);
        for (auto& x : zero) x *= 4;
        {
            Words grow = Lookup(words, h).growths(h);
            for (Index i = 0; i < words.size(); ++i) {
                Weight& x = zero[grow[i]];
                if (x < q[i]) throw std::logic_error("negative prefix weight");
                x -= q[i];
            }
        }
        Words out;
        size_t size = words.size()+std::count_if(zero.begin(), zero.end(),
                                                 [](Weight x) { return x != 0; });
        out.reserve(size);
        size_t j = 0;
        for (Index i = 0; i < words.size(); ++i)
            if (zero[i]) {
                out.push_back(words[i]);
                zero[j++] = zero[i];
            }
        zero.resize(j);
        zero.reserve(size);
        for (Index w : words) out.push_back(w | (1u << h));
        zero.insert(zero.end(), q.begin(), q.end());
        words.swap(out);
        q.swap(zero);
    }
    return words;
}

struct Wait {
    Index lo, hi;
};

struct Model {
    Words grow;
    std::vector<Wait> waits;

    explicit Model(int h) {
        Words words = feasible(h);
        Lookup lookup(words, h);
        grow = lookup.growths(h);
        Index first = 1u << (h-1);
        waits.reserve(std::lower_bound(words.begin(), words.end(), first)-words.begin());
        for (Index w : words) {
            if (w >= first) break;
            Index lo = w == 0 ? none : lookup.find(2*w);
            Index hi = lookup.find(2*w+1);
            if (lo == none) lo = hi;
            if (hi == none) hi = lo;
            if (lo == none || std::min(lo, hi) <= waits.size())
                throw std::logic_error("no increasing wait");
            waits.push_back({lo, hi});
        }
    }

    // Before each step f < 2^53. At most h successive waits occur,
    // so the sums fit in 58 bits. Work holds J, with Kf[i] = J[grow[i]].
    void accumulate(const Values& f, Values& work) const {
        work = f;
        for (size_t j = waits.size(); j; --j) {
            const auto& w = waits[j-1];
            work[j-1] += std::min(work[w.lo], work[w.hi]);
        }
    }

    void certify(int steps) const {
        Values f(grow.size(), 1), work;
        for (int t = 0; t < steps; ++t) {
            accumulate(f, work);
            Weight largest = 0;
            for (size_t i = 0; i < grow.size(); ++i) {
                f[i] = work[grow[i]];
                largest = std::max(largest, f[i]);
            }
            // Only the last inequality matters. Truncation is permitted
            // when constructing a positive test vector.
            if (largest >= (Weight{1} << 53))
                for (auto& x : f) x = std::max(Weight{1}, x >> 10);
        }
        accumulate(f, work);
        Weight num = work[grow[0]], den = f[0];
        for (size_t i = 1; i < grow.size(); ++i) {
            Weight a = work[grow[i]], b = f[i];
            if (__uint128_t(a)*den < __uint128_t(num)*b) {
                num = a;
                den = b;
            }
        }
        auto [lo, hi] = std::minmax_element(f.begin(), f.end());
        Weight d = std::gcd(num, den);
        std::cout << grow.size() << " " << num/d << "/" << den/d
                  << " " << *lo << " " << *hi << "\n";
    }
};

int integer(std::string_view s, int low, int high) {
    int value;
    auto end = s.data()+s.size();
    auto r = std::from_chars(s.data(), end, value);
    if (r.ec != std::errc{} || r.ptr != end || value < low || value > high)
        throw std::invalid_argument("out of range argument");
    return value;
}
} // namespace

int main(int argc, char **argv) {
    try {
        if (argc != 3) throw std::invalid_argument("usage: erasure_uniform H STEPS");
        int h = integer(argv[1], 1, max_forward);
        int steps = integer(argv[2], 0, std::numeric_limits<int>::max());
        Model(h).certify(steps);
    } catch (const std::exception& e) {
        std::cerr << e.what() << "\n";
        return 1;
    }
}
