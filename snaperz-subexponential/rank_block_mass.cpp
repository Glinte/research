// Literal interval scores on one inverse packed lap. See rank-block-mass.md.
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

#include "local_history_measure.h"

using snaperz::complexity::List;
using snaperz::complexity::peak;

int main(int argc, char** argv) {
    int n = 0;
    if (argc == 2) {
        std::string_view s(argv[1]);
        auto end = s.data() + s.size();
        auto result = std::from_chars(s.data(), end, n);
        if (result.ec != std::errc{} || result.ptr != end) n = 0;
    }
    if (n < 2 || n > 32768) {
        std::cerr << "usage: rank-block-mass n   (2 <= n <= 32768)\n";
        return 2;
    }

    std::vector<List> prefix(n+1);
    List x(n);
    x[0] = n;
    do {
        if (prefix[0].size() >= std::numeric_limits<int>::max()-1u) {
            std::cerr << "lap too long for the suffix array\n";
            return 1;
        }
        int mass = 0;
        prefix[0].push_back(0);
        for (int j = 0; j < n; ++j) {
            mass += x[j];
            prefix[j+1].push_back(mass);
        }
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

    const int p = int(prefix[0].size());
    List text(p+1);  // One extra zero terminates each suffix array.
    long long count = 0;
    double sum = 0;
    for (int b = 1; b < n; ++b) {
        for (int j = 0; j <= n-b; ++j) {
            for (int t = 0; t < p; ++t)
                text[t] = 1 + prefix[j+b][t] - prefix[j][t];
            auto best = peak(text, j);
            std::cout << b << ' ' << j << ' ' << best.d << ' ' << best.k << '\n';
            sum += std::log2(double(best.d) / best.k);
            ++count;
        }
    }
    std::cout << "mean " << n << ' ' << p << ' ' << std::setprecision(12)
              << sum / count << '\n';
}
