// Exact cyclic scores for two tests on paths. See rank-mask-diagonals.md.
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

#include "local_history_measure.h"

using snaperz::complexity::List;
using snaperz::complexity::peak;

static int integer(std::string_view x) {
    int value;
    auto end = x.data() + x.size();
    auto result = std::from_chars(x.data(), end, value);
    return result.ec == std::errc{} && result.ptr == end ? value : -1;
}

static void score(const List& word) {
    // All cyclic factors of length <= p occur in two copies. Longer
    // factors have ratio <= 1, which cannot improve the maximum.
    int p = int(word.size());
    List text(2*p+1);
    for (int j = 0; j < p; ++j) text[j] = text[j+p] = 1+word[j];
    auto best = peak(text, 0);
    std::cout << ' ' << best.d << ' ' << best.k;
}

int main(int argc, char** argv) {
    int n = 0, l = 0, i = 0, w = 0, top = 0;
    if (argc == 6) {
        n = integer(argv[1]);
        l = integer(argv[2]);
        i = integer(argv[3]);
        w = integer(argv[4]);
        top = integer(argv[5]);
    }
    if (n < 3 || n > 64 || l < 1 || l >= n || i < 1 || i >= n ||
            i == l || w < 1 || w > n || top < 0 || top >= w) {
        std::cerr << "usage: rank-mask-diagonals n l i w max_b\n"
                     "3 <= n <= 64, distinct internal l,i, 0 <= max_b < w <= n\n";
        return 2;
    }
    std::vector<std::uint64_t> masks;
    List x(n), zeros;
    x[0] = n;
    do {
        if (masks.size() >= (std::numeric_limits<int>::max()-2u)/2) {
            std::cerr << "doubled lap too long for suffix array\n";
            return 1;
        }
        std::uint64_t support = 0;
        for (int j = 0; j < n; ++j)
            if (x[j]) support |= std::uint64_t(1) << j;
        auto m = support & (support << 1);
        if (!((m >> l) & 1)) zeros.push_back(int(masks.size()));
        masks.push_back(m);
        for (int j = n-2; j >= 0; --j) {
            if (!x[j]) continue;
            if (x[j+1]) {
                ++x[j];
                --x[j+1];
            } else {
                x[j+1] = x[j]-1;
                x[j] = 1;
            }
        }
    } while (x[0] != n);

    int p = int(masks.size()), z = int(zeros.size());
    auto bit = [&](int j, int t) { return int((masks[t] >> j) & 1); };
    auto gamma = [&](int q, int offset) {
        int j = l+offset;
        if (j < 1 || j >= n) return 0;
        int t = (zeros[q]-offset)%p;
        if (t < 0) t += p;
        if (bit(j, t)) return 0;
        int run = 0;
        while (bit(j, t ? t-1 : p-1)) {
            ++run;
            t = t ? t-1 : p-1;
        }
        return run;
    };

    std::cout << "base " << p << ' ' << z;
    List word(p);
    for (int t = 0; t < p; ++t) word[t] = bit(i,t);
    score(word);
    for (int t = 0; t < p; ++t) word[t] += 2*bit(l,t);
    score(word);
    for (int t = 0; t < p; ++t) word[t] = bit(l,t) + 2*bit(l,t ? p-t : 0);
    score(word);
    std::cout << '\n';

    List h(z), last(z,-1), pair(z);
    for (int q = 0; q < z; ++q) {
        h[q] = gamma(q,0);
        if (!h[q]) continue;
        int d = 0;
        while (d < w && gamma(q,d+1)) ++d;
        last[q] = d;
    }
    for (int b = 0; b <= top; ++b) {
        std::fill(word.begin(), word.end(), 0);
        int eligible = 0, endings = 0;
        for (int q = 0; q < z; ++q) {
            if (b && h[q])
                h[q] = std::min({h[q], gamma(q,-b), gamma(q,b)});
            if (h[q]) {
                ++eligible;
                if (last[q] < w) {
                    // The actual transfer with this reflected diagonal
                    // is at ordinary zero index -q, by the emission rule.
                    word[zeros[q ? z-q : 0]] = last[q]+1;
                    ++endings;
                }
            }
        }
        for (int q = 0; q < z; ++q)
            pair[q] = h[q]*(n+1) + h[q ? z-q : 0];
        std::cout << b << ' ' << eligible << ' ' << endings;
        score(pair);
        score(word);
        for (int t = 0; t < p; ++t) word[t] = 2*word[t] + bit(i,t);
        score(word);
        std::cout << '\n';
    }
}
