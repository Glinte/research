// Packed role histories. See carry-return-roles.md.
#include <array>
#include <charconv>
#include <iostream>
#include <map>
#include <string_view>

#include "carry_return_sparse.h"

namespace {
using namespace snaperz::complexity;
using Label = std::array<int, 4>;  // c, b, now, old

int number(std::string_view text, int low, int high) {
    int value;
    auto end = text.data()+text.size();
    auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < low || value > high)
        throw std::invalid_argument("invalid argument");
    return value;
}

struct History {
    List gaps;
    std::map<Label, List> ones;

    void measure(int i, Peak& gap, Peak& excess, std::map<Label, Peak>& best) {
        const int length = int(gaps.size());
        for (auto& a : gaps) ++a;
        gaps.push_back(0);
        gap = std::max(gap, peak(gaps, i));
        for (int t = 0; t < length; ++t) gaps[t] = std::max(1, gaps[t]-2);
        excess = std::max(excess, peak(gaps, i));
        for (const auto& [label, times] : ones) {
            Peak& current = best[label];
            if (!(current < Peak{i, int(times.size())+1, 1})) continue;
            if (int(times.size()) <= length/8) {
                current = std::max(current, sparse_peak(times, length, i));
            } else {
                std::fill(gaps.begin(), gaps.end()-1, 1);
                for (int t : times) gaps[t] = 2;
                current = std::max(current, peak(gaps, i));
            }
        }
    }
};

int record(int width, int depth, int cap, int start, int end, History* histories) {
    List row(width), past(width+1), idle(width);
    const auto root = row;
    int t = 0;
    std::vector<Label> labels(end-start);
    do {
        if (t == cap) throw std::runtime_error("period cap reached");
        for (int i = 0; i < width; ++i) {
            int c = row[i], b = i+1 < width ? row[i+1] : 2;
            int flow = (c == 1) - (c == 0 && b > 0);
            row[i] -= flow;
            if (i+1 < width) row[i+1] += flow;
            idle[i] = c == 0 && b == 0;
            if (start <= i && i < end) {
                histories[i-start].gaps.push_back(row[i]);
                labels[i-start] = {std::min(c, 2), std::min(b, 3), b+flow == 0,
                                   b == 0 ? past[i+1] : 0};
            }
            past[i] = idle[i] ? std::min(depth, past[i+1]+1) : 0;
        }
        int run = 0;
        for (int i = width-1; i >= start; --i) {
            if (i < end) {
                auto& label = labels[i-start];
                label[2] *= run;
                histories[i-start].ones[label].push_back(t);
            }
            run = idle[i] ? std::min(depth, run+1) : 0;
        }
        ++t;
    } while (row != root);
    return t;
}

void report(int n, int depth, int cap) {
    Peak gap{0}, excess{0};
    std::map<Label, Peak> best;
    int length = 0;
    // Replay in batches to bound the number of large lists held at once.
    constexpr int batch = 4;
    for (int i = 0; i < n-1; i += batch) {
        History histories[batch];
        int end = std::min(n-1, i+batch);
        length = record(n-1, depth, cap, i, end, histories);
        for (int j = i; j < end; ++j)
            histories[j-i].measure(j, gap, excess, best);
    }
    auto print = [](Peak x) {
        std::cout << ' ' << x.d << ' ' << x.k << ' ' << x.site << '\n';
    };
    std::cout << n << ' ' << depth << ' ' << length << '\n';
    std::cout << 'A';
    print(gap);
    std::cout << 'Z';
    print(excess);
    for (const auto& [label, result] : best) {
        auto [c, b, now, old] = label;
        std::cout << c << ' ' << b << ' ' << now << ' ' << old;
        print(result);
    }
}
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 3 && argc != 4)
            throw std::invalid_argument("usage: roles n depth [period-cap]");
        constexpr int limit = std::numeric_limits<int>::max()-2;
        report(number(argv[1], 2, limit), number(argv[2], 0, limit),
               argc == 4 ? number(argv[3], 1, limit) : 2000000);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
