// Measure normalized phase rows using an enumerated packed lap.
// See phase-rows.md. Hash matches are verified by exact comparison.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string_view>
#include <vector>

using Key = std::uint64_t;
using List = std::vector<int>;
using Byte = std::uint8_t;
using Word = std::vector<Byte>;

Key pair_key(int a, int b) {
    return (Key(a) << 32) + b;
}

Key mix(Key z) {
    z ^= z >> 30;
    z *= 0xbf58476d1ce4e5b9ULL;
    z ^= z >> 27;
    z *= 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

struct Index {
    List index;
    std::vector<Key> keys;
    int count = 0;

    explicit Index(int p) : keys(p) {
        size_t m = 2;
        while (m < 2 * size_t(p)) m *= 2;
        index.assign(m, -1);
    }

    void reset() {
        std::fill(index.begin(), index.end(), -1);
        count = 0;
    }

    template<class Equal>
    int name(Key hash, Equal equal) {
        size_t mask = index.size()-1;
        size_t i = mix(hash) & mask;
        while (index[i] >= 0) {
            int k = index[i];
            if (keys[k] == hash && equal(k)) return k;
            i = (i+1) & mask;
        }
        keys[count] = hash;
        return index[i] = count++;
    }

    int intern(int a, int b) {
        return name(pair_key(a, b), [](int) { return true; });
    }
};

struct Lap {
    int n, p = 0;
    std::vector<Word> site, mass;

    Lap(int n, int cap) : n(n), site(n), mass(n+1) {
        Word x(n);
        x[0] = n;
        do {
            if (p == cap) throw std::runtime_error("cap reached before root");
            int s = 0;
            for (int i = 0; i < n; ++i) {
                mass[i].push_back(s);
                site[i].push_back(x[i]);
                s += x[i];
            }
            mass[n].push_back(n);
            ++p;
            for (int i = n-2; i >= 0; --i) {
                if (!x[i]) continue;
                if (x[i+1]) {
                    ++x[i];
                    --x[i+1];
                } else {
                    x[i+1] = x[i]-1;
                    x[i] = 1;
                }
            }
        } while (x[0] != n);
    }
};

struct Rows {
    int p;
    Index index;
    List head, tail, next, representative, multiplicity;
    std::vector<Key> outside, codes, powers;
    static constexpr Key base = 0x9e3779b185ebca87ULL;

    explicit Rows(int p) : p(p), index(p), head(p), tail(p), next(p),
        representative(p), multiplicity(p), outside(p), codes(p), powers(p+1, 1) {
        for (int k = 1; k <= p; ++k) powers[k] = powers[k-1]*base;
    }

    int gap(int t) const {
        return next[t] > t ? next[t]-t : p-t+next[t];
    }

    Key token(int t) const {
        return mix(outside[t] + base*gap(t));
    }

    // row[t] identifies the interval. outside[t] identifies the complement.
    // Rotating the origin by one changes only the row containing that time.
    List measure(const List& row, int size, int shifts) {
        index.reset();
        std::fill_n(head.begin(), size, -1);
        for (int t = p-1; t >= 0; --t) {
            int a = row[t];
            if (head[a] < 0) tail[a] = t;
            next[t] = head[a];
            head[a] = t;
        }
        for (int a = 0; a < size; ++a) next[tail[a]] = head[a];
        int distinct = 0;
        auto id = [&](int t, Key hash) {
            auto equal = [&](int k) {
                int x = t, y = representative[k];
                do {
                    if (outside[x] != outside[y] || gap(x) != gap(y)) return false;
                    x = next[x];
                    y = next[y];
                } while (x != t);
                return y == representative[k];
            };
            int z = index.count;
            int k = index.name(hash, equal);
            if (k == z) {
                representative[k] = t;
                multiplicity[k] = 0;
            }
            return k;
        };
        // At most p distinct names can occur, since a starting time
        // completely specifies its cyclic list of contexts and gaps.
        for (int a = 0; a < size; ++a) {
            int t = head[a], u = t, m = 0;
            Key hash = 0;
            do {
                hash = hash*base + token(u);
                ++m;
                u = next[u];
            } while (u != t);
            tail[a] = m;
            codes[a] = hash;
            if (++multiplicity[id(t, hash)] == 1) ++distinct;
        }
        List result{distinct};
        for (int t = 0; t < shifts; ++t) {
            int a = row[t];
            Key old = codes[a];
            if (--multiplicity[id(t, old)] == 0) --distinct;
            codes[a] = old*base + token(t)*(1-powers[tail[a]]);
            if (++multiplicity[id(next[t], codes[a])] == 1) ++distinct;
            result.push_back(distinct);
        }
        return result;
    }
};

struct Analysis {
    int n, p;
    const Lap& data;
    Rows rows;
    std::vector<List> prefix, suffix;
    std::map<Key, List> table;

    explicit Analysis(const Lap& data) : n(data.n), p(data.p), data(data), rows(p),
        prefix(n+1, List(p)), suffix(n+1, List(p)) {
        for (int i = 0; i < n; ++i) {
            rows.index.reset();
            for (int t = 0; t < p; ++t)
                prefix[i+1][t] = rows.index.intern(prefix[i][t], data.site[i][t]);
        }
        for (int i = n-1; i >= 0; --i) {
            rows.index.reset();
            for (int t = 0; t < p; ++t)
                suffix[i][t] = rows.index.intern(suffix[i+1][t], data.site[i][t]);
        }
    }

    // Independent leading coordinates on either side give a lower bound
    // for the largest monomial rank in a single mass block.
    void rank_bounds() const {
        int lower = 1, upper = 1, cut = 0, mass = 0;
        for (int i = 1; i < n; ++i) {
            Word left(p), right(p);
            List rows(n+1), cols(n+1), first_col(n+1), first_row(n+1);
            for (int t = 0; t < p; ++t) {
                int a = prefix[i][t], b = suffix[i][t], m = data.mass[i][t];
                if (!(left[a] & 1)) {
                    left[a] |= 1;
                    ++rows[m];
                    if (!(right[b] & 2)) {
                        right[b] |= 2;
                        ++first_col[m];
                    }
                }
                if (!(right[b] & 1)) {
                    right[b] |= 1;
                    ++cols[m];
                    if (!(left[a] & 2)) {
                        left[a] |= 2;
                        ++first_row[m];
                    }
                }
            }
            for (int m = i; m <= n; ++m) {
                int d = std::max(first_col[m], first_row[m]);
                if (d > lower) {
                    lower = d;
                    cut = i;
                    mass = m;
                }
                upper = std::max(upper, std::min(rows[m], cols[m]));
            }
        }
        std::cout << n << " period " << p << " lower " << lower << " upper " << upper
                  << " cut " << cut << " mass " << mass << "\n";
    }

    int phase(int t, int d) const { return t >= p-d ? t-(p-d) : t+d; }
    Key key(int i, int j, int d) const { return pair_key(i*(n+1)+j, d); }

    void build(bool retime) {
        List slope(p), row(p);
        for (int i = 0; i < n; ++i) {
            std::fill(slope.begin(), slope.end(), 0);
            int max_d = i && retime ? n-1-i : 0;
            for (int d = 0; d <= max_d; ++d) {
                if (d) {
                    int k = i+d;
                    rows.index.reset();
                    for (int t = 0; t < p; ++t) {
                        int a = data.mass[k][phase(t, d)]-data.mass[k-1][phase(t, d-1)];
                        slope[t] = rows.index.intern(slope[t], a);
                    }
                }
                row = slope;
                int size = rows.index.count;
                for (int j = i+d; j <= n-int(d > 0); ++j) {
                    if (j > i+d) {
                        rows.index.reset();
                        for (int t = 0; t < p; ++t)
                            row[t] = rows.index.intern(row[t], data.site[j-1][phase(t, d)]);
                        size = rows.index.count;
                    }
                    if (j == i) continue;
                    for (int t = 0; t < p; ++t)
                        rows.outside[t] = pair_key(prefix[i][t], suffix[j][phase(t, d)]);
                    int shifts = retime ? (i ? i-1 : j-1) : 0;
                    table[key(i, j, d)] = rows.measure(row, size, shifts);
                }
            }
        }
    }

    int width(int i, int j, int a = 0, int b = 0) const {
        return table.at(key(i, j, i && j < n ? b-a : 0)).at(i ? a : b);
    }

    int best(bool retime) const {
        std::map<Key, int> memo;
        auto opt = [&](auto& f, int i, int j, int a, int b) -> int {
            Key k = pair_key(i*(n+1)+j, a*(n+1)+b);
            auto it = memo.find(k);
            if (it != memo.end()) return it->second;
            int root = width(i, j, a, b);
            int child = j == i+1 ? 1 : p;
            for (int s = i+1; s < j && child > root; ++s) {
                int lo = std::max(a, b-(j-s));
                int hi = retime ? std::min({s-1, a+s-i, j < n ? b : n}) : 0;
                for (int m = lo; m <= hi && child > root; ++m) {
                    int left = f(f, i, s, a, m);
                    if (left < child)
                        child = std::min(child, std::max(left, f(f, s, j, m, b)));
                }
            }
            return memo[k] = std::max(root, child);
        };
        return opt(opt, 0, n, 0, 0);
    }
};

int number(std::string_view s, int maximum) {
    int x;
    auto r = std::from_chars(s.data(), s.data()+s.size(), x);
    if (r.ec != std::errc{} || r.ptr != s.data()+s.size() || x < 1 || x > maximum)
        throw std::invalid_argument("number outside range");
    return x;
}

int main(int argc, char** argv) try {
    bool rank = argc == 4 && std::string_view(argv[3]) == "--rank";
    if (argc < 3 || argc > 4 || (argc == 4 && !rank && std::string_view(argv[3]) != "--orders"))
        throw std::invalid_argument("usage: phase_measure width lap_cap [--orders|--rank]");
    Lap data(number(argv[1], 255), number(argv[2], std::numeric_limits<int>::max()-1));
    Analysis a(data);
    if (rank) {
        a.rank_bounds();
        return 0;
    }
    a.build(argc == 4);
    int left = 1, right = 1;
    for (int i = 1; i < a.n; ++i) {
        left = std::max(left, a.width(0, i));
        right = std::max(right, a.width(i, a.n));
    }
    std::cout << a.n << " period " << a.p << " prefix " << left
              << " suffix " << right << " tree " << a.best(false);
    if (argc == 4) std::cout << " orders " << a.best(true);
    std::cout << "\n";
} catch (const std::exception& e) {
    std::cerr << e.what() << "\n";
    return 1;
}
