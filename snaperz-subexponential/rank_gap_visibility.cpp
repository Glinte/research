// Exact context needed for a head factor to specify its first component.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "local_history_measure.h"

namespace {
using snaperz::complexity::List;
using snaperz::complexity::Peak;
using snaperz::complexity::peak;
using snaperz::complexity::suffix_array;

int number(std::string_view text) {
    int value;
    auto parsed = std::from_chars(text.data(), text.data()+text.size(), value);
    if (parsed.ec != std::errc{} || parsed.ptr != text.data()+text.size() || value < 1)
        throw std::invalid_argument("expected a positive integer");
    return value;
}

struct Match {
    int first, second, length, limit, cost;

    int margin(int start, const List& before, const List& after) const {
        int mid = start + (length-1)/2;
        return std::max({0, before[mid]-start+1, start+length-after[mid]});
    }
};

struct Lap {
    int n;
    std::vector<unsigned char> data;

    explicit Lap(int width, int cap) : n(width) {
        List x(n+1);
        x[n] = n;
        int ticks = 0;
        do {
            if (++ticks > cap)
                throw std::runtime_error("cap reached before a full lap");
            for (int j = 1; j < n; ++j) {
                int gap = x[j]-x[j-1];
                x[j] += int(!gap && x[j+1] > x[j]) - int(gap == 1);
            }
            data.insert(data.end(), x.begin(), x.begin()+n);
        } while (x[n-1]);
    }

    auto row(int tick) const {
        return data.data() + std::size_t(tick)*n;
    }

    bool contact(int t, int c) const {
        return row(t)[c]-row(t)[c-1] < 2;
    }

    // Within [start,stop), the first particle after cut c is fixed.
    // The full trajectory at c=0 uses outputs 1 through p, without wrapping.
    void gap(int c, int start, int stop, int phase) const {
        const int len = stop-start;
        List text(len+1);
        for (int i = 0; i < len; ++i) {
            auto x = row(start+i);
            int j = c+1;
            while (j < n && x[j] == x[c]) ++j;
            text[i] = j-c;
        }
        const Peak head = peak(text, c);
        // Output the minimum margin at this exact phase modulus.
        // If every phase is different, no comparison is required.
        int max_lcp = 0, radius = 0;
        if (phase < len) {
            for (int i = 0; i < len; ++i)
                text[i] += n*(i%phase);
            auto sa = suffix_array(text, 1+*std::max_element(text.begin(), text.end()));
            List rank(len+1);
            for (int i = 0; i <= len; ++i) rank[sa[i]] = i;
            std::vector<Match> matches;
            int common = 0;
            for (int i = 0; i < len; ++i) {
                int j = sa[rank[i]-1];
                while (text[i+common] == text[j+common]) ++common;
                max_lcp = std::max(max_lcp, common);
                if (!common) continue;
                int mid = (common-1)/2;
                auto x = row(start+i+mid), y = row(start+j+mid);
                int h = c+1;
                while (h < n && x[h] == y[h]) ++h;
                if (h < n)
                    matches.push_back({i, j, common, h, (common+1)/2});
                --common;
            }

            // For a fixed cut one pair of linear scans answers all
            // nearest-contact queries. Retire a match at its last cut.
            List before(len), after(len);
            for (int a = c+1; a < n && !matches.empty(); ++a) {
                int last = -1;
                for (int i = 0; i < len; ++i) {
                    if (contact(start+i, a)) last = i;
                    before[i] = last;
                }
                last = len;
                for (int i = len-1; i >= 0; --i) {
                    if (before[i] == i) last = i;
                    after[i] = last;
                }
                std::size_t keep = 0;
                for (auto v : matches) {
                    v.cost = std::min(v.cost, std::max(v.margin(v.first, before, after),
                                                      v.margin(v.second, before, after)));
                    if (a == v.limit)
                        radius = std::max(radius, v.cost);
                    else if (v.cost > radius)
                        matches[keep++] = v;
                }
                matches.resize(keep);
            }
        }
        std::cout << c << ' ' << start+1 << ' ' << len << ' ' << head.d << ' '
                  << head.k << ' ' << max_lcp << ' ' << radius << '\n';
    }

    void measure(int minimum, int phase) const {
        int p = int(data.size()/n);
        std::cout << "cut start duration numerator denominator match radius\n";
        gap(0, 0, p, phase);
        for (int c = 1; c < n; ++c) {
            int start = 0;
            for (int t = 0; t < p; ++t) {
                if (!contact(t, c)) continue;
                if (t-start >= minimum)
                    gap(c, start, t, phase);
                start = t+1;
            }
        }
    }
};
}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc != 5)
            throw std::invalid_argument("usage: visibility width cap minimum modulus");
        int n = number(argv[1]), cap = number(argv[2]);
        int minimum = number(argv[3]), phase = number(argv[4]);
        if (n > 255 || cap > 3000000 || phase > 65536)
            throw std::invalid_argument("use width <= 255, cap <= 3000000, modulus <= 65536");
        Lap(n, cap).measure(minimum, phase);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
