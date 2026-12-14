// Measure repeated closing prefixes inside a single enclosing gap.
// All time indices refer to ordinary outputs 1..p.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Time = std::uint64_t;
using Times = std::vector<Time>;
using Row = std::vector<int>;

template<class Visit>
Time scan(int n, Visit visit) {
    Times last(n+1), gaps(n+1);
    Row row(n+1);
    row[n] = n;
    Time t = 0;
    do {
        ++t;
        for (int c = 1; c < n; ++c) {
            const int gap = row[c] - row[c-1];
            row[c] += int(gap == 0 && row[c+1] > row[c]) - int(gap == 1);
            gaps[c] = 0;
            if (gap < 2) {
                gaps[c] = t-last[c]-1;
                last[c] = t;
            }
        }
        visit(t, row, last, gaps);
    } while (row[n-1]);
    return t;
}

void measure(int n, int d, Time floor) {
    Time overlap = 0;
    Times longest(n+1), length(n+1, 1);
    longest[n] = scan(n, [&](Time t, const Row&, const Times& last, const Times& gaps) {
        for (int c = 1; c < n; ++c) {
            longest[c] = std::max(longest[c], gaps[c]);
            if (gaps[c] <= overlap)
                continue;
            for (int a = std::max(1, c-d+2); a < c; ++a)
                if (last[a] < t)
                    overlap = std::max(overlap, std::min(gaps[c], t-last[a]-1));
        }
    });
    Time lower = std::max(floor, overlap+1);
    for (int m = 1; m <= n; ++m) {
        if (m > d)
            lower = std::max(lower, longest[m-d]+1);
        while (length[m] < lower) {
            if (length[m] > UINT64_MAX/2)
                throw std::overflow_error("scale exceeds 64 bits");
            length[m] *= 2;
        }
    }

    // List all closing events. Clear the dictionary at each enclosing
    // contact, so multiplicities never mix two gaps at the same cut.
    std::vector<std::unordered_map<std::string, Time>> counts(n+1);
    Times total(n+1), repeats(n+1), largest(n+1);
    scan(n, [&](Time t, const Row& row, const Times& last, const Times& gaps) {
        for (int m = 1; m < n; ++m)
            if (last[m] == t && !counts[m].empty())
                counts[m].clear();
        for (int c = 1; c < n; ++c) {
            if (gaps[c] < length[c+1])
                continue;
            std::string key(row.begin(), row.begin()+c+1);
            for (int m = c+1; m <= n && m < c+d && gaps[c] >= length[m]; ++m) {
                if (last[m] == t)
                    continue;
                Time hits = ++counts[m][key];
                ++total[m];
                repeats[m] += hits > 1;
                largest[m] = std::max(largest[m], hits);
            }
        }
    });
    std::cout << "period " << longest[n] << " overlap " << overlap << '\n'
              << "mass longest scale events repeats max\n";
    for (int m = 1; m <= n; ++m)
        std::cout << m << ' ' << longest[m] << ' ' << length[m] << ' '
                  << total[m] << ' ' << repeats[m] << ' ' << largest[m] << '\n';
}

int main(int argc, char** argv) {
    try {
        if (argc != 3 && argc != 4)
            throw std::invalid_argument("usage: measure width depth [minimum-scale]");
        const int n = std::stoi(argv[1]), d = std::stoi(argv[2]);
        const Time floor = argc == 4 ? std::stoull(argv[3]) : 1;
        if (n < 2 || n > 256 || d < 2 || d > n || !floor || (argc == 4 && argv[3][0] == '-'))
            throw std::invalid_argument("use 2 <= depth <= width <= 256, positive minimum scale");
        measure(n, d, floor);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
