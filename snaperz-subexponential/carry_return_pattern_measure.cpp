// Literal binary indicator maxima for one packed lap. See carry-return-patterns.md.
#include <charconv>
#include <iostream>
#include <string_view>
#include <unordered_map>
#include <utility>
#include "carry_return_sparse.h"

namespace {
using namespace snaperz::complexity;
using Key = std::uint64_t;
using Column = std::vector<Key>;

int number(std::string_view text, int low, int high) {
    int value;
    auto end = text.data()+text.size();
    auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < low || value > high)
        throw std::invalid_argument("invalid argument");
    return value;
}

struct Lap {
    int p = 0;
    std::vector<Column> bits;

    Lap(int n, int cap) : bits(2*n) {
        List row(2*n);
        std::fill(row.begin(), row.begin()+n, 1);
        auto root = row;
        do {
            if (p == cap) throw std::runtime_error("period cap reached");
            for (int j = 0; j < 2*n; ++j) {
                if (p%64 == 0) bits[j].push_back(0);
                bits[j].back() |= Key(row[j]) << (p%64);
            }
            for (int j = 0; j+2 < 2*n; ++j)
                if (row[j]) std::swap(row[j+1], row[j+2]);
            ++p;
        } while (row != root);
    }

    Key at(int j, int t) const { return (bits[j][t/64] >> (t%64)) & 1; }
};

struct Maximum {
    std::int64_t size = 0;
    Peak best{0};
    Key winner = 0;
    int occurrences = 0;

    void measure(const Column& codes, int j) {
        int p = int(codes.size());
        std::unordered_map<Key, List> groups;
        for (int t = 0; t < p; ++t) groups[codes[t]].push_back(t);
        size += groups.size();
        std::vector<std::pair<int, Key>> order;
        for (const auto& pair : groups) {
            int r = int(pair.second.size());
            if (best < Peak{j, r+1, 1}) order.emplace_back(-r, pair.first);
        }
        std::sort(order.begin(), order.end());
        for (auto [minus_r, key] : order) {
            // Every nonzero factor meets one of the recorded ones.
            if (!(best < Peak{j, 1-minus_r, 1})) break;
            const auto& ones = groups.at(key);
            Peak trial{j};
            if (p >= 1000 && -minus_r > p/8) {
                List text(p+1, 1);
                text.back() = 0;
                for (int t : ones) text[t] = 2;
                trial = peak(text, j);
            } else {
                trial = sparse_peak(ones, p, j);
            }
            if (best < trial) {
                best = trial;
                winner = key;
                occurrences = -minus_r;
            }
        }
    }
};

void report(const Lap& lap, int n, int b, int position) {
    Column codes(lap.p);
    for (int i = 0; i < b; ++i)
        for (int t = 0; t < lap.p; ++t) codes[t] |= lap.at(i, t) << i;
    Maximum maximum;
    for (int j = 0; j <= 2*n-b; ++j) {
        if (position == -1 || position == j) maximum.measure(codes, j);
        if (position == j || j+b == 2*n) break;
        // First bit is least significant. Apply the gate, drop its control
        // and append the next untouched old bit.
        for (int t = 0; t < lap.p; ++t) {
            Key x = codes[t];
            if ((x & 1) && ((x ^ (x >> 1)) & 2)) x ^= 6;
            codes[t] = (x >> 1) | (lap.at(j+b, t) << (b-1));
        }
    }
    Peak best = maximum.best;
    std::cout << n << ' ' << b << ' ' << lap.p << ' ' << maximum.size << ' '
              << best.d << ' ' << best.k << ' ' << best.site << ' ';
    for (int i = 0; i < b; ++i) std::cout << ((maximum.winner >> i) & 1);
    std::cout << ' ' << maximum.occurrences << '\n';
}

void report_parity(const Lap& lap, int n) {
    Peak v{0}, r{0};
    List prefix(lap.p), text(lap.p+1);
    for (int j = 0; j < 2*n; ++j) {
        for (int t = 0; t < lap.p; ++t) prefix[t] ^= int(lap.at(j, t));
        if (j && j < 2*n-1) {
            for (int t = 0; t < lap.p; ++t) text[t] = 1+prefix[(t+1)%lap.p];
            v = std::max(v, peak(text, j));
        }
        if (j >= 2) {
            for (int t = 0; t < lap.p; ++t)
                text[t] = 1+(prefix[t] ^ int(lap.at(j-2, (t+1)%lap.p)));
            r = std::max(r, peak(text, j-2));
        }
    }
    std::cout << n << ' ' << lap.p << ' ' << v.d << ' ' << v.k << ' ' << v.site
              << ' ' << r.d << ' ' << r.k << ' ' << r.site << '\n';
}

void report_ties(const Lap& lap, int n) {
    Peak a{0}, r{0};
    List left(lap.p), right(lap.p), text(lap.p+1);
    for (int j = 0; j < n-1; ++j) {
        // Tape coordinate of particle j is j+P_j. Count the zeros up to
        // the next particle, then use the following tape bit for a tie.
        for (int t = 0; t < lap.p; ++t) {
            int i = left[t]+1;
            while (!lap.at(i, t)) ++i;
            right[t] = i;
        }
        for (int t = 0; t < lap.p; ++t) {
            int s = (t+1)%lap.p;
            text[t] = right[s]-left[s];
        }
        a = std::max(a, peak(text, j));
        if (j < n-2) {
            for (int t = 0; t < lap.p; ++t) {
                bool c_zero = right[t] == left[(t+1)%lap.p]+1;
                bool b_zero = lap.at(right[t]+1, t);
                text[t] = 1+(c_zero != b_zero);
            }
            r = std::max(r, peak(text, j));
        }
        std::swap(left, right);
    }
    std::cout << n << ' ' << lap.p << ' ' << a.d << ' ' << a.k << ' ' << a.site
              << ' ' << r.d << ' ' << r.k << ' ' << r.site << '\n';
}
} // namespace

int main(int argc, char** argv) {
    try {
        if ((argc == 3 || argc == 4) && (std::string_view(argv[1]) == "--parity"
                                      || std::string_view(argv[1]) == "--ties")) {
            int n = number(argv[2], 2, std::numeric_limits<int>::max()/2);
            int cap = argc == 4 ? number(argv[3], 1, std::numeric_limits<int>::max()-2) : 2000000;
            if (std::string_view(argv[1]) == "--parity") report_parity(Lap(n, cap), n);
            else report_ties(Lap(n, cap), n);
            return 0;
        }
        if (argc < 3 || argc > 5)
            throw std::invalid_argument("usage: patterns n b [cap [position]] | --parity/--ties n [cap]");
        int n = number(argv[1], 2, std::numeric_limits<int>::max()/2);
        int b = number(argv[2], 3, std::min(64, 2*n));
        int cap = argc >= 4 ? number(argv[3], 1, std::numeric_limits<int>::max()-2) : 2000000;
        int position = argc == 5 ? number(argv[4], 0, 2*n-b) : -1;
        report(Lap(n, cap), n, b, position);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
