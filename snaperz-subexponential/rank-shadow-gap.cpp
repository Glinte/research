// Long balanced-prefix matches between ordinary all-one trajectories.
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

using Row = std::vector<int>;
constexpr int horizon = 5117;
constexpr int threshold = 500;

void check(bool value) {
    if (!value) throw std::runtime_error("balanced interval verification failed");
}

void sweep(Row& x) {
    for (int i = 1; i < int(x.size()); ++i) {
        if (x[i-1] == 1) {
            x[i-1] += x[i];
            x[i] = 0;
        } else if (x[i-1] > 1) {
            --x[i-1];
            ++x[i];
        }
    }
}

int erase_one(Row& x) {
    sweep(x);
    if (!x.back()) return 0;
    check(x.back() == 1);
    x.pop_back();
    return 1;
}

// A negative duration means that the interval contains the last sample.
int listed(int m, int k, int start) {
    if (m >= 52 && m%32 == 20 && k == 9 && start == 432) return 1234;
    if (m >= 50 && m%32 == 18 && start == 434 &&
        (k == 4 || k == 6 || k == 7 || k == 12 || k >= 14)) return 1402;
    if (m >= 82 && m%32 == 18 && k == 6) {
        if (start == 2026) return 1402;
        if (start == 3618) return m == 82 ? 1402 : -1;
    }
    return 0;
}

void certificate() {
    Row a(128, 1), b(160, 1), c(224, 1);
    std::vector<Row> rows(225);
    Row hits(225);
    for (int n = 1; n <= 224; ++n) rows[n] = Row(n, 1);
    std::vector<int> last(162);
    std::vector<Row> tails(162);
    int long_count = 0, expected = 0;
    for (int m = 3; m <= 161; ++m)
        for (int k = 1; k <= 224-m; ++k)
            for (int t : {432, 434, 2026, 3618})
                expected += listed(m, k, t) != 0;

    auto close = [&](int m, int length) {
        for (int k : tails[m]) {
            if (length > threshold || length < 0) {
                ++long_count;
                check(length == listed(m, k, last[m]));
            }
        }
    };
    for (int t = 0; t <= horizon; ++t) {
        if (t) {
            check(erase_one(a) == erase_one(b));
            erase_one(c);
            for (int n = 3; n <= 224; ++n) sweep(rows[n]);
        }
        for (int n = 3; n <= 224; ++n) hits[n] += rows[n].back();
        for (int m = 3; m <= 161; ++m) {
            const Row& x = rows[m];
            if (!x.back()) continue;
            close(m, t-last[m]);
            last[m] = t;
            tails[m].clear();
            for (int n = m+1; n <= 224; ++n) {
                const Row& y = rows[n];
                if (!y[m] || !std::equal(x.begin(), x.end(), y.begin())) continue;
                tails[m].push_back(n-m);
                if (m%32 == 18 && m >= 114 && n == m+6 && t == 3618) {
                    check(hits[m] == 394 && hits[n] == 349);
                    check(Row(y.begin()+m, y.end()) == Row({5,1,0,0,0,0}));
                }
            }
        }
    }
    check(a.size() == 96 && b.size() == 128 && c.size() == 192);
    for (int m = 3; m <= 161; ++m) {
        if (tails[m].empty()) continue;
        if (horizon-last[m] >= threshold) {
            close(m, -1);
            continue;
        }
        // No unresolved short match at widths subject to the 32-shift.
        check(m < 130);
        int t = horizon;
        do {
            sweep(rows[m]);
            ++t;
        } while (!rows[m].back() && t-last[m] < threshold);
        check(rows[m].back() && t-last[m] <= threshold);
    }
    check(long_count == expected);
    std::cout << "verified " << long_count << " long balanced intervals\n";
}

int main() {
    certificate();
    for (int m : {114, 242}) {
        Row x(m, 1);
        for (int t = 0; t < 3618; ++t) sweep(x);
        check(x.back());
        const int length = m == 114 ? 98218 : 296924;
        for (int i = 1; i <= length; ++i) {
            sweep(x);
            check(bool(x.back()) == (i == length));
        }
    }
}
