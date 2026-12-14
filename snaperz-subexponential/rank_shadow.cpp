// Finite certificate for agreement through the penultimate rank.
// Compile with g++ -std=c++17 -O3 rank_shadow.cpp -o /tmp/snaperz-shadow
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Row = std::vector<int>;
constexpr int horizon = 5117;

void check(bool ok) {
    if (!ok) throw std::runtime_error("shadow certificate failed");
}

// Occupancies for the common-prefix certificates.
int erase_one(Row& x) {
    for (int i = 1; i < int(x.size()); ++i) {
        if (x[i-1] == 1) {
            x[i-1] += x[i];
            x[i] = 0;
        } else if (x[i-1] > 1) {
            --x[i-1];
            ++x[i];
        }
    }
    if (x.empty() || !x.back()) return 0;
    check(x.back() == 1);
    x.pop_back();
    return 1;
}

// Ordinary one-based ranks, stored at indices 0 through n-1.
void advance(Row& row) {
    for (int i = 1; i < int(row.size()); ++i) {
        if (row[i] == row[i-1]+1) --row[i];
        else if (row[i] == row[i-1] &&
                 (i+1 == int(row.size()) || row[i+1] > row[i])) ++row[i];
    }
}

struct Sample {
    int first, changed, longest;
};

Sample measure(int m, int k, int steps) {
    Row x(m), y(m+k);
    std::iota(x.begin(), x.end(), 0);
    std::iota(y.begin(), y.end(), 0);
    int changed = 0, longest = 0, streak = 0;
    for (int t = 1; t <= steps; ++t) {
        advance(x);
        advance(y);
        // Until failure only the last retained rank can first differ.
        if (x[m-2] != y[m-2]) return {t, changed, longest};
        if (x.back() != y[m-1]) {
            ++changed;
            longest = std::max(longest, ++streak);
        } else streak = 0;
    }
    return {steps+1, changed, longest};
}

using Word = std::uint64_t;
constexpr Word even = ~Word(0)/3;

// Each block has a zero-padded successor. If there is a larger tape,
// check for a right swap that its first extra mark would suppress.
template<bool compare>
bool layer(Word* a, int blocks, Word mask, const Word* larger = nullptr) {
    Word prev = 0, carry = 0, blocked = 0;
    for (int i = 0; i < blocks; ++i) {
        const Word x = a[i], right = (x >> 1) | (a[i+1] << 63);
        const Word enabled = mask & ((x << 1) | (prev >> 63) | (x << 2) | (prev >> 62));
        const Word swap = (x ^ right) & enabled;
        if constexpr (compare) {
            const Word neighbor = (larger[i] >> 1) | (larger[i+1] << 63);
            blocked |= x & swap & neighbor;
        }
        a[i] ^= swap | (swap << 1) | carry;
        carry = swap >> 63;
        prev = x;
    }
    return blocked != 0;
}

Word scan(int m, int k, Word limit, int blocks) {
    const int p = m/2, r = p+k/2;
    std::vector<Word> x(blocks+1), y(blocks+1);
    for (int i = 0; i < r; ++i) {
        y[i/64] |= Word(1) << (i%64);
        if (i < p) x[i/64] |= Word(1) << (i%64);
    }
    for (int q = 1; q <= 2*p-2; ++q)
        layer<false>(x.data(), blocks, even << ((p+q)%2));
    for (int q = 1; q <= r+p-2; ++q)
        layer<false>(y.data(), blocks, even << ((r+q)%2));
    Word mask = even << ((p-1)%2);
    for (Word t = 1; t <= limit; ++t) {
        if (layer<true>(x.data(), blocks, mask, y.data())) return t;
        layer<false>(y.data(), blocks, mask);
        mask = ~mask;
    }
    return limit+1;
}

Word paired(int m, int k, Word limit) {
    if (m < 4 || k < 2 || m%2 || k%2 || m > 1000000000-k ||
        limit == std::numeric_limits<Word>::max())
        throw std::invalid_argument("use even m >= 4 and k >= 2 with m+k <= 10^9");
    const int blocks = (3*((m+k)/2)+63)/64;
    if (blocks <= 4) return scan(m, k, limit, 4);
    return scan(m, k, limit, blocks);
}

bool exceptional(int m, int k) {
    return (m == 50 && (k == 4 || k == 6 || k == 7 || k == 12 || k >= 14))
        || (m == 66 && k == 12)
        || (m >= 114 && m%32 == 18 && k == 6);
}

// Ordinary time from the all-one phase to the next packed state.
int to_root(int n, int cap) {
    Row x(n);
    std::iota(x.begin(), x.end(), 0);
    for (int t = 1; t <= cap; ++t) {
        advance(x);
        if (!x.back()) return t;
    }
    return cap+1;
}

// On every width at least 64 the second position is known at these dates.
// Find all long palindromic suffixes by exact comparison.
void suffix_check() {
    Row x(64, 1), second;
    for (int t = 0; t < 439772; ++t) {
        check(x.size() >= 2 && x.front() > 0);
        second.push_back(x.front() == 1);
        erase_one(x);
    }
    for (int start = 0; start <= 439772-2321; ++start) {
        int i = start, j = 439771;
        while (i < j && second[i] == second[j]) ++i, --j;
        check((i >= j) == (start == 1 || start == 439772-2321));
    }
    check(to_root(50, 439773) == 439773);
}

void small_returns(const std::vector<Row>& table) {
    Row periods(64);
    int early = 0, tight = 0;
    // The cap covers both alternatives for every pair ending at n.
    // Censored periods exceed all thresholds being compared.
    for (int n = 3; n < 64; ++n) {
        int cap = 2*horizon+64;
        if (n == 54 || n == 56 || n == 57) cap = 2*73079+64;
        if (n == 62) cap = 2*366649+64;
        periods[n] = n-1+to_root(n, cap);
        for (int m = 3; m < n; ++m) {
            const int k = n-m;
            int length = table[m][k];
            if (length > horizon) length = measure(m, k, cap).first;
            check(2*length+m <= cap);
            const bool listed = (m == 3 && k == 1) ||
                ((m == 4 || m == 5) && k <= 2) ||
                (m == 6 && (k == 2 || k == 3 || k == 4 || k == 6)) ||
                ((m == 8 || m == 16) && (k <= 2 || k == 4)) ||
                ((m == 9 || m == 17) && k <= 3) ||
                (m == 10 && k == 2) || (m == 18 && k%2 == 0 && k <= 6);
            check(listed == (periods[n] == n-3+length));
            if (listed) {
                ++early;
                check(periods[m] < 1000 && (periods[n]-k) % periods[m] == 0);
            } else {
                const int slack = periods[n]-(n+m-5+2*length);
                check(slack >= 0);
                if (!slack) {
                    ++tight;
                    check(n <= 24 && (m%2 || k%2));
                }
            }
        }
    }
    check(early == 25 && tight == 16);
}

void certificate() {
    Row a(128, 1), b(160, 1), c(224, 1);
    for (int t = 1; t <= horizon; ++t) {
        check(erase_one(a) == erase_one(b));
        erase_one(c);
    }
    check(a.size() == 96 && b.size() == 128 && c.size() == 192);

    std::vector<Row> table(162, Row(222));
    int count = 0;
    for (int m = 3; m <= 161; ++m) {
        for (int k = 1; m+k <= 224; ++k) {
            const int v = measure(m, k, horizon).first;
            if (m%2 == 0 && k%2 == 0) check(paired(m, k, horizon) == Word(v));
            table[m][k] = v;
            ++count;
            check((v > horizon) == exceptional(m, k));
            if (k >= 38) check(v == table[m][38]);
            if (m >= 131) check(v == table[m-32][k]);
        }
    }
    check(table[82][6] == horizon);
    check(table[18][37] != table[18][38]);
    check(table[98][12] != table[130][12]);

    Row large(64, 1);
    for (int t = 1; t <= 366649; ++t) erase_one(large);
    check(large.size() == 56);
    check(measure(50, 4, 73079).first == 73079);
    for (int k : {6, 7}) check(measure(50, k, 73065).first == 73065);
    for (int k : {12, 14}) check(measure(50, k, 366649).first == 366649);
    check(measure(66, 12, 366883).first == 366883);
    check(measure(114, 6, 101933).first == 101933);
    check(paired(242, 6, 300547) == 300547);
    check(measure(242, 6, 300547).first == 300547);
    const auto sample = measure(50, 19, 366649);
    check(sample.first == 366649 && sample.changed == 11989 && sample.longest == 1);
    suffix_check();
    small_returns(table);
    std::cout << "verified " << count << " short comparisons, classified long cases"
              << " and return bounds\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc == 1) certificate();
    else if (argc == 5 && std::string(argv[1]) == "--paired") {
        const int m = std::stoi(argv[2]), k = std::stoi(argv[3]);
        const Word limit = std::stoull(argv[4]);
        std::cout << paired(m, k, limit) << '\n';
    }
    else if (argc == 4) {
        const int m = std::stoi(argv[1]), k = std::stoi(argv[2]), t = std::stoi(argv[3]);
        if (m < 3 || k < 1 || t < 0 || t >= 2147483647 || m > 2147483647-k)
            throw std::invalid_argument("use m >= 3, k >= 1 and a nonnegative horizon");
        const auto result = measure(m, k, t);
        std::cout << result.first << ' ' << result.changed << ' ' << result.longest << '\n';
    } else throw std::invalid_argument("usage: rank_shadow [[--paired] m k horizon]");
}
