// Finite certificates for rank-section-connector.md.
// g++ -std=c++17 -O3 rank_section_connector.cpp -o /tmp/connector
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using Row = std::vector<int>;

void inverse(Row& x, bool right) {
    if (x.back()) x.back() = right ? x.back() + 1 : 1;
    for (int i = int(x.size()) - 1; i > 0; --i) {
        if (!x[i - 1]) continue;
        if (x[i]) {
            ++x[i - 1];
            --x[i];
        } else {
            x[i] = x[i - 1] - 1;
            x[i - 1] = 1;
        }
    }
}

Row times(int q, int limit = 500000) {
    Row x(q, 1), d(q + 1);
    for (int t = 1; !x.empty() && t <= limit; ++t) {
        for (int i = 1; i < int(x.size()); ++i) {
            if (x[i - 1] == 1) {
                x[i - 1] = 1 + x[i];
                x[i] = 0;
            } else if (x[i - 1] > 1) {
                --x[i - 1];
                ++x[i];
            }
        }
        if (x.back()) {
            assert(x.back() == 1 && (t + x.size()) % 2 == 0);
            d[x.size()] = t;
            x.pop_back();
        }
    }
    return d;
}

Row horizons(const Row& d, bool native) {
    int q = int(d.size()) - 1;
    int e = native ? q % 2 : 0;
    assert(d[1] > 0);
    Row h(q + 1);
    h[q] = d[q] + q + e;
    for (int i = q - 1; i >= 1; --i) {
        e = std::max(native ? 2 - i % 2 : 1, e + 2 - (d[i] - d[i + 1]));
        h[i] = d[i] + i + e;
    }
    return h;
}

struct Program {
    Row x;
    bool bit = false;
    uint32_t seed;
    int threshold;

    Program(int q, uint32_t s, int p) : x(q), seed(s), threshold(p) {
        x.front() = 1 << 20;
    }

    void step(int t) {
        bool old = bit;
        if (x.back()) {
            if (!old) {
                bit = x.back() > 1;
            } else if ((t + x.size()) % 2 == 0) {
                seed = 1664525u * seed + 1013904223u;
                bit = (seed >> 8) % 100 < unsigned(threshold);
            }
        }
        inverse(x, old);
    }
};

int section(const Row& x) {
    if (!std::all_of(x.begin() + 1, x.begin() + 17, [](int a) { return !a; }))
        return 0;
    return x[0] - 16;
}

void sharp(const Row& h, const Row& wide) {
    Program a(63, 3728480095u, 89);
    Row b(64), first(64);
    b[0] = 64;
    int mask = 0;
    Row sa, sb;
    for (int t = 0; t <= 2342; ++t) {
        if (t == 64) assert(a.bit && a.x[62] == 1 && b[63] == 0);
        int u = 0, v = 0;
        for (int i = 1; i <= 63; ++i) {
            u += a.x[i - 1];
            v += b[i - 1];
            if (t >= i && !first[i] && u != v) first[i] = t;
        }
        if (!mask && (a.x[16] && a.x[17]) != (b[16] && b[17])) mask = t;
        if (section(a.x)) sa.push_back(t);
        if (section(b)) sb.push_back(t);
        a.step(t);
        inverse(b, false);
    }
    assert(first == h);
    for (int i = 1; i <= 63; ++i) assert(h[i] < wide[i]);
    assert(mask == 1904);
    assert(sa == Row({0, 468, 936, 1404, 1872, 2340}));
    assert(sb == Row({0, 468, 936, 1404, 1872, 2342}));
}

void wider() {
    Program a(128, 1496798784u, 92);
    Row b(224);
    b[0] = 224;
    int mask = 0, count = 0, last = 0, following = 0;
    for (int t = 0; t < 618712; ++t) {
        if (t == 128) assert(std::accumulate(a.x.begin(), a.x.end(), 0) == 128);
        if (!(t % 2)) assert(a.x.front() % 2 == 0 && (!a.x.back() || a.bit));
        for (int j = 2 - t % 2; j < 128; j += 2) {
            int u = a.x[j - 1], v = a.x[j];
            assert((!u && !(v % 2)) || (u % 2 && v % 2));
        }
        if (t <= 439354) {
            if (section(b)) {
                if (t + 450 < 439353) {
                    ++count;
                    last = t;
                } else {
                    following = t;
                }
            }
            if (!mask && (a.x[16] && a.x[17]) != (b[16] && b[17])) mask = t;
            inverse(b, false);
        }
        a.step(t);
    }
    assert(count == 935 && last == 438854 && following == 439322);
    assert(mask == 439354 && times(224, 439355)[18] == 0);
    const auto& x = a.x;
    assert(section(x) == 14 && x[125] > 0);
    for (int i = 17; i < 125; ++i) assert(3 <= x[i] && x[i] <= 137);
    std::cout << "excess " << section(x) << ", max label "
              << *std::max_element(x.begin() + 17, x.begin() + 125) << '\n';
}

void steady() {
    constexpr int q = 125;
    Row x(q, 467);
    x[0] = 18;
    std::fill(x.begin() + 1, x.begin() + 17, 0);
    x[17] = 451;
    Row start = x;
    std::vector<Row> p(468, Row(q));
    for (int t = 0; t < 468; ++t) {
        std::partial_sum(x.begin(), x.end(), p[t].begin());
        inverse(x, t + q - 17 != 452);
    }
    assert(x == start);
    for (int t = 0; t < 468; ++t)
        for (int i = 0; i < q; ++i) {
            int h = p[t][i], u = (451 - t + h + 468) % 468;
            assert(p[(u + 467) % 468][i] >= h && h >= p[u][i]);
        }
}

int main() {
    auto d = times(64);
    auto a = horizons(d, false), b = horizons(d, true);
    assert(a[18] == 439353 && b[18] == 439354);
    assert(a[16] > a[18] && a[17] > a[18]);
    assert(b[16] > b[18] && b[17] > b[18]);
    sharp(horizons(times(63), true), a);
    wider();
    steady();
    std::cout << "Opening and connector checks passed.\n";
}
