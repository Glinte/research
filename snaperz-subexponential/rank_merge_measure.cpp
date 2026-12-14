// Literal measurement of the distinct isolated endpoints in rank-merge.md.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

namespace {
using Time = std::uint64_t;

struct Level {
    Time value, previous;
    int start;
};

// Prefix endpoints within one maximal free interval at this left cut.
// The two maxima may be attained in different intervals.
struct Local {
    std::unordered_set<std::string> rows, long_rows;
    Time count = 0, peak = 0, long_peak = 0, duration = 0, start = 0;

    void finish(Time first, Time length, Time minimum) {
        if (length >= minimum) {
            ++count;
            if (rows.size() > peak) {
                peak = rows.size();
                duration = length;
                start = first;
            }
            long_peak = std::max<Time>(long_peak, long_rows.size());
        }
        for (auto *pool : {&rows, &long_rows}) {
            if (pool->bucket_count() > 256)
                std::unordered_set<std::string>().swap(*pool);
            else if (!pool->empty())
                pool->clear();
        }
    }
};

void measure(int n, Time cap, bool prefix, Time minimum) {
    std::vector<std::unordered_set<std::string>> names(n + 1);
    std::vector<Local> local(n);
    std::vector<Time> hits(n + 1), last(n + 1);
    std::vector<Time> linked(n + 1), duration(n + 1, 1);
    std::vector<int> x(n + 1);
    std::vector<Level> stack;
    std::string gaps(n - 1, '\0');
    x[n] = n;
    Time tick = 0;
    do {
        ++tick;
        Time earliest = tick;
        // Cut n is a sentinel with zero last-contact time.
        for (int k = 1; k <= n; ++k) {
            const Time old = last[k];
            if (k < n) {
                const int gap = x[k] - x[k-1];
                x[k] += int(gap == 0 && x[k+1] > x[k]) - int(gap == 1);
                gaps[k-1] = static_cast<char>(x[k] - x[k-1]);
                if (gap < 2) {
                    if (minimum && tick-old > 1)
                        local[k].finish(old+1, tick-old-1, minimum);
                    last[k] = tick;
                }
            }

            // Pop each maximal interval whose minimum exceeds both exteriors.
            int start = k;
            Time previous = UINT64_MAX;
            while (!stack.empty() && stack.back().value > last[k]) {
                auto level = stack.back();
                stack.pop_back();
                start = level.start;
                previous = std::min(previous, level.previous);
                if (previous < level.value) {
                    const int w = k - start + 1;
                    ++hits[w];
                    if (minimum) {
                        auto& entry = local[start-1];
                        auto key = gaps.substr(start-1, w-1);
                        entry.rows.insert(key);
                        Time first = std::max({previous, last[start-1], last[k]});
                        if (tick-first > minimum)
                            entry.long_rows.insert(key);
                    } else if (!prefix || start == 1)
                        names[w].insert(gaps.substr(start-1, w-1));
                    if (prefix) {
                        // See rank-prefix-reach.md. The right exterior is
                        // excluded from earliest, but limits the witness.
                        Time full = tick - earliest + 1;
                        Time span = tick - std::max({previous, last[start-1], last[k]});
                        if (__uint128_t(full) * duration[w] > __uint128_t(linked[w]) * span) {
                            linked[w] = full;
                            duration[w] = span;
                        }
                    }
                }
            }
            if (prefix)
                earliest = std::min(earliest, last[k]);
            if (last[k]) {
                previous = std::min(previous, old);
                if (!stack.empty() && stack.back().value == last[k])
                    stack.back().previous = std::min(stack.back().previous, previous);
                else
                    stack.push_back({last[k], previous, start});
            }
        }
    } while (x[n-1] && tick < cap);

    if (minimum) {
        // Cut zero uses the entire lap, regardless of minimum.
        local[0].finish(1, tick, 1);
        std::cout << "lap " << tick << " minimum " << minimum << '\n'
                  << "cut intervals peak long_peak start duration\n";
        for (int c = 0; c < n; ++c) {
            const auto& g = local[c];
            std::cout << c << ' ' << g.count << ' ' << g.peak << ' '
                      << g.long_peak << ' ' << g.start << ' ' << g.duration << '\n';
        }
        return;
    }

    Time total = 0;
    for (const auto& rows : names)
        total += rows.size();
    std::cout << (x[n-1] ? "cap " : "lap ") << tick << " distinct " << total << '\n';
    if (prefix) {
        std::cout << "width events prefix full span\n";
        for (int w = 2; w <= n; ++w)
            std::cout << w << ' ' << hits[w] << ' ' << names[w].size() << ' '
                      << linked[w] << ' ' << duration[w] << '\n';
        return;
    }
    std::cout << "width events distinct solid\n";
    for (int w = 2; w <= n; ++w) {
        Time solid = 0;
        for (const auto& g : names[w])
            solid += std::all_of(g.begin(), g.end(), [](unsigned char a) { return a < 2; });
        std::cout << w << ' ' << hits[w] << ' ' << names[w].size() << ' ' << solid << '\n';
    }
}
}  // namespace

int main(int argc, char** argv) {
    try {
        const bool local = argc == 4 && std::string(argv[2]) == "--gaps";
        const bool prefix = !local && argc > 1 && std::string(argv[argc-1]) == "--prefix";
        if (prefix) --argc;
        if (!local && argc != 2 && argc != 3)
            throw std::invalid_argument("usage: measure width [tick-cap] [--prefix] | width --gaps minimum");
        const int n = std::stoi(argv[1]);
        const Time cap = argc == 3 ? std::stoull(argv[2]) : UINT64_MAX;
        const Time minimum = local ? std::stoull(argv[3]) : 0;
        if (n < 1 || n > 256 || !cap || (local && (!minimum || argv[3][0] == '-')))
            throw std::invalid_argument("width must be in [1,256] with positive limits");
        measure(n, cap, prefix, minimum);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
