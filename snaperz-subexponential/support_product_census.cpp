// Literal least scales for two varying marks. See support-product-census.md.
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

#include "repeat_scale.h"

namespace {
using std::vector;
using snaperz::repetition::Result;
using Column = vector<uint8_t>;

struct Edge {
    int from, to, next;
};

int find(vector<int>& parents, int i) {
    while (i != parents[i]) {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    return i;
}

// Return two connected indices differing in both coordinates, numbered from one.
Result measure(vector<int> clock, const vector<int>& a, const vector<int>& b, int phase) {
    const int n = clock.size();
    if (n < 4 || phase > (n-1)/3) return {};
    if (phase > 1) {
        std::map<std::pair<int, int>, int> ids;
        for (int i = 0; i < n; ++i)
            clock[i] = ids.emplace(std::make_pair(clock[i], i%phase), ids.size()).first->second;
    }
    int kinds = *std::max_element(clock.begin(), clock.end()) + 1;
    vector<int> first(kinds, -1), varies(kinds);
    for (int i = 0; i < n; ++i) {
        int c = clock[i];
        if (first[c] == -1) first[c] = i;
        if (a[i] != a[first[c]]) varies[c] |= 1;
        if (b[i] != b[first[c]]) varies[c] |= 2;
    }
    if (std::find(varies.begin(), varies.end(), 3) == varies.end()) return {};

    vector<Edge> edges;
    vector<int> head(n, -1), pending(n+1);
    int end = 1;
    // Keep the first shift for each starting point within a dyadic band.
    snaperz::repetition::cubes(clock, [&](const auto&, int lo, int hi, int d) {
        if (d >= end) {
            while (d >= end) end *= 2;
            pending[n] = n;
            for (int i = n; i-- > 0;)
                pending[i] = varies[clock[i]] == 3 ? i : pending[i+1];
        }
        // clock[t] == clock[t+d] on [lo, hi-d).
        for (int i = find(pending, lo+d); i < hi-2*d; i = pending[i]) {
            int scale = std::min(i-lo, hi-d-1-i)/d;
            edges.push_back({i, i+d, head[scale]});
            head[scale] = int(edges.size()) - 1;
            pending[i] = find(pending, i+1);
        }
    });

    vector<int> parent(n), size(n, 1), da(n, -1), db(n, -1);
    std::iota(parent.begin(), parent.end(), 0);
    for (int s = n; --s > 0;) {
        for (int j = head[s]; j >= 0; j = edges[j].next) {
            auto [u, v, next] = edges[j];
            int x = find(parent, u), y = find(parent, v);
            if (x == y) continue;
            if (size[x] < size[y]) std::swap(x, y);
            parent[y] = x;
            size[x] += size[y];
            // Each stored index differs from the component root in that mark.
            if (da[x] < 0) da[x] = a[x] != a[y] ? y : da[y];
            if (db[x] < 0) db[x] = b[x] != b[y] ? y : db[y];
            if (da[x] >= 0 && db[x] >= 0) {
                int p = da[x], q = db[x];
                if (b[p] != b[x]) q = x;
                else if (a[q] != a[x]) p = x;
                return {s+1, 1+std::min(p,q), 1+std::max(p,q), v-u};
            }
        }
    }
    return {};
}

Result scan(const Column& left, const Column& center, const Column& right,
            int phase, bool boundary) {
    vector<int> clock, a, b, suffix, mask;
    int trailing = 0, marked = 0;
    std::map<std::pair<int, int>, int> ids;
    const int p = center.size();
    for (int t = 0; t < p;) {
        int start = t;
        while (t < p && !center[t]) ++t;
        if (t == p) break;
        int wake = t, overlap = 0, discharges = 0;
        while (t < p && center[t]) {
            overlap += left[t];
            discharges += !right[t];
            ++t;
        }
        auto key = std::make_pair(wake-start, t-wake);
        clock.push_back(ids.emplace(key, ids.size()).first->second);
        const int m = t-wake;
        const bool multiple = discharges > 1;
        a.push_back(!boundary || m >= 4 ? overlap : 0);
        b.push_back(!boundary || m >= 4 ? multiple : 0);
        if (!boundary) continue;

        // See support-boundary.md. Each short stretch leaves one check at
        // its following record. A final short stretch needs no alignment.
        if (m == 2 || m == 3) {
            if (overlap < m-1 || (!multiple && marked))
                throw std::logic_error("invalid short record");
            trailing = overlap == m-1 ? trailing+1 : 0;
            marked = multiple ? marked+1 : 0;
            suffix.push_back(0);
            mask.push_back(0);
        } else {
            suffix.push_back(trailing);
            mask.push_back(m == 1 || marked > 0);
            if (marked != trailing*mask.back())
                throw std::logic_error("invalid short suffix");
            trailing = marked = 0;
        }
    }
    if (marked != trailing)
        throw std::logic_error("invalid final suffix at packed return");
    if (!boundary) return measure(std::move(clock), a, b, phase);
    auto product = measure(clock, a, b, phase);
    auto check = measure(std::move(clock), suffix, mask, phase);
    return product.scale >= check.scale ? product : check;
}

void print(const Result& r) {
    std::cout << r.scale << ' ' << r.a << ' ' << r.b << ' ' << r.shift << '\n';
}

void packed(int n, int phase, bool sites, bool boundary) {
    if (n < 1 || n > 255) throw std::invalid_argument("width outside 1..255");
    vector<Column> columns(n+1);
    vector<int> x(n);
    x[0] = n;
    do {
        if (columns.front().size() == 3000000)
            throw std::runtime_error("measurement cap exceeded");
        for (int i = 0; i < n; ++i) columns[i].push_back(x[i] > 0);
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

    const int p = columns.front().size();
    columns.back().resize(p);
    Result worst;
    int site = 0;
    for (int i = 1; i < n; ++i) {
        auto r = scan(columns[i-1], columns[i], columns[i+1], phase, boundary);
        if (sites) {
            std::cout << n << ' ' << p << ' ' << i << ' ';
            print(r);
        }
        if (r.scale > worst.scale) {
            worst = r;
            site = i;
        }
    }
    if (!sites) {
        std::cout << n << ' ' << p << ' ' << site << ' ';
        print(worst);
    }
    std::cout.flush();
}

void words(int phase) {
    std::string c, a, b;
    while (std::cin >> c >> a >> b) {
        if (c.size() != a.size() || c.size() != b.size() || c.size() > 3000000)
            throw std::invalid_argument("expected three equal lengths up to 3000000");
        auto bytes = [](const std::string& s) {
            vector<int> ids;
            for (unsigned char ch : s) ids.push_back(ch);
            return ids;
        };
        print(measure(bytes(c), bytes(a), bytes(b), phase));
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        int arg = 1, phase = 1;
        if (arg+1 < argc && std::string(argv[arg]) == "--phase") {
            phase = std::stoi(argv[arg+1]);
            if (phase < 1) throw std::invalid_argument("expected a positive phase modulus");
            arg += 2;
        }
        bool boundary = arg < argc && std::string(argv[arg]) == "--boundary";
        if (boundary) ++arg;
        bool sites = arg < argc && std::string(argv[arg]) == "--sites";
        if (!boundary && argc == arg+1 && std::string(argv[arg]) == "--words") {
            words(phase);
        } else {
            if (argc <= arg+sites)
                throw std::invalid_argument(
                    "usage: support_product_census [--phase Q] [--boundary] [--sites] WIDTH...");
            for (int i = arg+sites; i < argc; ++i)
                packed(std::stoi(argv[i]), phase, sites, boundary);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
