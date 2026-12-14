// Fast lower witnesses for exceptional factors. See carry-return-exceptional.md.
#pragma once

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <vector>

#include "local_history_measure.h"

namespace snaperz::exceptional {
using complexity::List;
using U64 = std::uint64_t;
inline constexpr U64 scale = 1U << 24;

struct Order {
    List index, lcp;

    Order(const List& text, int d) {
        const int n = int(text.size());
        List letters, origins;
        letters.reserve(n+1);
        origins.reserve(n);
        for (int a = 0; a < d; ++a) {
            for (int x = a; x < n; x += d) {
                letters.push_back(text[x]+1);
                origins.push_back(x);
            }
        }
        letters.push_back(0);
        const int alphabet = 1+*std::max_element(letters.begin(), letters.end());
        index = complexity::suffix_array(letters, alphabet);
        List rank(n);
        lcp.resize(n+1);
        for (int i = 1; i <= n; ++i) rank[index[i]] = i;
        int common = 0;
        for (int i = 0; i < n; ++i) {
            int j = index[rank[i]-1];
            while (letters[i+common] == letters[j+common]) ++common;
            lcp[rank[i]] = common;
            if (common) --common;
        }
        for (int i = 1; i <= n; ++i) index[i] = origins[index[i]];
    }

    void update(int k, List& worst) const {
        int n = int(index.size())-1, starts = int(worst.size());
        // Every admitted start has k letters within its own lane, so
        // suffixes crossing a lane boundary never affect the counts.
        for (int left = 1; left <= n;) {
            int end = left+1;
            while (end <= n && lcp[end] >= k) ++end;
            if (end > left+1) {
                int count = 0;
                for (int i = left; i < end; ++i) count += index[i] < starts;
                if (count > 1)
                    for (int i = left; i < end; ++i) {
                        int x = index[i];
                        if (x < starts) worst[x] = std::max(worst[x], count);
                    }
            }
            left = end;
        }
    }
};

inline int tested(int k) {
    int answer = 0;
    for (std::int64_t a = 1; 5*a <= k; a *= 2)
        answer = int((7*a <= k ? 7 : 5)*a);
    return answer;
}

struct Plan {
    int root;
    bool sparse;
    List lengths, worst;

    Plan(int n, int q, int k, bool selected) : root(k), sparse(selected) {
        if (k > n || (sparse && tested(k) != k)) return;
        lengths.resize(q+1);
        lengths[1] = k;
        for (int d = 2; d <= q; ++d) {
            int height = (k-1)/d+1;
            if (sparse) {
                for (int m = 2; m <= d; ++m)
                    if (d%m == 0) height = std::min(height, (lengths[d/m]-1)/m+1);
                height = tested(height);
                if (!height) return;
            }
            lengths[d] = height;
        }
        worst.assign(n-k+1, 1);
    }

    void report(int n, int q) const {
        U64 numerator = 0, denominator = 0;
        int unique = 0;
        for (int count : worst) {
            numerator += scale/count;
            unique += count == 1;
        }
        for (int k : lengths) denominator += scale*k;
        std::cout << n << ' ' << q << ' ' << root << ' ' << (sparse ? 'Z' : 'g')
                  << ' ' << unique << ' ' << numerator << ' ' << denominator << '\n';
    }
};

inline void report(const List& text, int q, const List& roots) {
    int n = int(text.size());
    std::vector<Plan> plans;
    for (int k : roots) {
        for (bool sparse : {false, true}) {
            plans.emplace_back(n, q, k, sparse);
            if (plans.back().worst.empty()) plans.pop_back();
        }
    }
    if (plans.empty()) return;
    for (int d = 1; d <= q; ++d) {
        Order order(text, d);
        for (auto& plan : plans) order.update(plan.lengths[d], plan.worst);
    }
    for (const auto& plan : plans) plan.report(n, q);
}
} // namespace snaperz::exceptional
