// g++ -O3 -std=c++17 rank_block_snapshots.cpp -o /tmp/snapshots
// /tmp/snapshots n B
// Each line: l r distinct k, maximizing distinct/k for [l,r).
// Last line: summary n B lap samples mean_log2(2E) best_l best_r distinct k
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "local_history_measure.h"

using snaperz::complexity::List;
using snaperz::complexity::Peak;
using snaperz::complexity::peak;

static int integer(std::string_view x) {
    int value;
    auto end = x.data() + x.size();
    auto result = std::from_chars(x.data(), end, value);
    return result.ec == std::errc{} && result.ptr == end ? value : -1;
}

static void scan(int n, int bound) {
    // Sample at the packed root, at each subsequent sixteen-zero visit,
    // and after each full chunk within a section. Attach the NEXT gap.
    // The row has a zero guard at both ends for the parallel inverse rule.
    List x(n+2), next(n+2), gaps;
    std::vector<List> prefix(n+1);
    x[1] = n;
    std::int64_t lap = 0;
    int gap = 0;
    do {
        if (!gap) {
            if (gaps.size() >= (std::numeric_limits<int>::max()-2u)/2)
                throw std::length_error("too many samples for suffix array");
            int mass = 0;
            for (int i = 0; i <= n; ++i) {
                mass += x[i];
                prefix[i].push_back(mass);
            }
        }
        for (int i = 1; i <= n; ++i)
            next[i] = x[i] ? (x[i+1] ? x[i] : 0) + !x[i-1]
                           : std::max(0, x[i-1]-1);
        x.swap(next);
        ++lap;
        if (++gap == bound || (x[1] >= 17 && !x[2])) {
            gaps.push_back(gap);
            gap = 0;
        }
    } while (x[1] != n);

    // Give each observed gap a disjoint range of n+1 positive symbols.
    std::map<int,int> names;
    for (int& d : gaps) {
        int rank = names.try_emplace(d, int(names.size())).first->second;
        if ((rank+1LL)*(n+1) > std::numeric_limits<int>::max()-2)
            throw std::length_error("alphabet too large for suffix array");
        d = 1 + rank*(n+1);
    }

    // With s samples and a distinct gaps, E >= a. No k > s/a
    // improves on that. Appending this much overlap minus one makes
    // the linear and cyclic factor sets identical at every relevant k.
    int s = int(gaps.size()), limit = s/int(names.size());
    List text(s + limit);  // includes final zero sentinel

    // Equal prefix columns can share a cut. Cuts zero and n also agree
    // up to a constant. Sorting the pair can negate the mass difference,
    // still a bijection of letters. Count every interval in the mean.
    List cut(n+1);
    for (int i = 1; i <= n; ++i)
        cut[i] = prefix[i] == prefix[i-1] ? cut[i-1] : i;
    const int last = cut[n];
    std::replace(cut.begin(), cut.end(), last, 0);
    std::map<std::pair<int,int>, Peak> cache;
    std::int64_t count = 0;
    long double sum = 0;
    Peak best{0};
    int left = 0, right = 0;
    for (int l = 0; l < n; ++l) {
        for (int r = l+1; r <= n; ++r) {
            if (l == 0 && r == n) continue;
            auto key = std::minmax(cut[l], cut[r]);
            auto [it, fresh] = cache.try_emplace(key, Peak{0});
            if (fresh) {
                for (int j = 0; j < s; ++j)
                    text[j] = gaps[j] + (prefix[r][j] - prefix[l][j]);
                std::copy_n(text.begin(), limit-1, text.begin()+s);
                it->second = peak(text, 0);
            }
            auto score = it->second;
            std::cout << l << ' ' << r << ' ' << score.d << ' ' << score.k << '\n';
            sum += std::log2(2.L*score.d/score.k);
            ++count;
            if (best < score) {
                best = score;
                left = l;
                right = r;
            }
        }
    }
    std::cout << "summary " << n << ' ' << bound << ' ' << lap << ' ' << s << ' '
              << std::setprecision(16) << sum/count << ' ' << left << ' ' << right
              << ' ' << best.d << ' ' << best.k << '\n';
}

int main(int argc, char** argv) {
    int n = argc == 3 ? integer(argv[1]) : -1;
    int bound = argc == 3 ? integer(argv[2]) : -1;
    if (n < 17 || n > std::numeric_limits<int>::max()-2 || bound < 1) {
        std::cerr << "usage: rank-block-snapshots n B  (n >= 17, B >= 1)\n";
        return 2;
    }
    try {
        scan(n, bound);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
