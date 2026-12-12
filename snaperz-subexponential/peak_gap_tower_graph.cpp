// All compatible erodible active cycles from a singleton with bounded increments.
// Emit input, increment, block period, active rank, output phase and output.
// peak_gap_tower_graph.py analyzes this finite graph including the state clock.

#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace std;

constexpr int max_k = 11;
using Row = array<int, max_k+1>;

struct Layer {
    int width = 0;
    int count[max_k+2][max_k+2] = {};
    vector<int> next, mask, offset, length, order, pos;

    int size() const { return count[width][width]; }

    // count[t][u] counts t-cell completions with u particles remaining.
    Row unrank(int r) const {
        Row x = {};
        int u = width;
        for (int i = 0; i < width; ++i) {
            int t = width-i, v = min(t-1, u);
            while (r >= count[t-1][v]) r -= count[t-1][v--];
            x[i] = u-v;
            u = v;
        }
        assert(!u && !r);
        return x;
    }

    int rank(const Row &x) const {
        int u = width, r = 0;
        for (int i = 0; i < width; ++i) {
            int t = width-i, v = u-x[i];
            r += count[t][u] - count[t][v];
            u = v;
        }
        return r;
    }

    void build(int n) {
        width = n;
        count[0][0] = 1;
        for (int i = 1; i <= n; ++i) for (int j = 0; j <= i; ++j)
            count[i][j] = (j ? count[i][j-1] : 0) + count[i-1][j];

        next.resize(size());
        mask.resize(size());
        offset.resize(size(), -1);
        length.resize(size());
        pos.resize(size());
        order.reserve(size());
        for (int r = 0; r < size(); ++r) {
            Row x = unrank(r);
            assert(rank(x) == r);
            int level = 0;
            for (int i = 0; i < n; ++i) {
                level += x[i]-1;
                if (!level) mask[r] |= 1 << i;
            }
            for (int i = 0; i+1 < n; ++i) {
                if (x[i] == 1) {
                    x[i] += x[i+1];
                    x[i+1] = 0;
                } else if (x[i] >= 2) {
                    --x[i];
                    ++x[i+1];
                }
            }
            next[r] = rank(x);
        }

        // Concatenated permutation cycles for constant-time ordinary powers.
        for (int i = 0; i < size(); ++i) if (offset[i] < 0) {
            int start = order.size(), v = i;
            do {
                assert(offset[v] < 0);
                offset[v] = start;
                pos[v] = int(order.size())-start;
                order.push_back(v);
                v = next[v];
            } while (v != i);
            int end = order.size();
            for (int j = start; j < end; ++j) length[order[j]] = end-start;
        }
    }

    int power(int y, int ticks) const {
        return order[offset[y] + (pos[y]+ticks) % length[y]];
    }
};

int rotation(const string &x) {
    int n = x.size();
    string z = x+x;
    int i = 0, j = 1;
    while (i < n && j < n) {
        int k = 0;
        while (k < n && z[i+k] == z[j+k]) ++k;
        if (k == n) break;
        if (z[i+k] > z[j+k]) i = max(i+k+1, j+1);
        else j = max(j+k+1, i+1);
    }
    return min(i, j);
}

int primitive(const string &x) {
    int n = x.size();
    vector<int> pi(n);
    for (int i = 1; i < n; ++i) {
        int j = pi[i-1];
        while (j && x[i] != x[j]) j = pi[j-1];
        pi[i] = j + (x[i] == x[j]);
    }
    int d = n-pi[n-1];
    return n % d == 0 ? d : n;
}

struct Graph {
    vector<Layer> layer;
    set<string> known = {"1"};
    vector<string> queue = {"1"};

    explicit Graph(int k) : layer(k+2) {
        for (int i = 1; i <= k+1; ++i) layer[i].build(i);
    }

    void lift(const string &w, int k, int y, int q) {
        if (w.size()*q >= 10000000) throw runtime_error("output bound exceeded");
        auto &a = layer[k], &b = layer[k+1];
        int z = y, hits = 0;
        string out;
        for (int j = 0; j < q; ++j) for (char x : w) {
            assert(x == '1' || z < a.size());
            z = (x == '1' ? b : a).next[z];
            hits |= b.mask[z];
            out.push_back('0' + ((b.mask[z] >> (k-1)) & 1));
        }
        assert(z == y);
        if (hits != (1 << (k+1))-1) return;
        out.resize(primitive(out));
        int sh = rotation(out);
        rotate(out.begin(), out.begin()+sh, out.end());
        cout << w << ' ' << k << ' ' << q << ' ' << y << ' ' << sh << ' ' << out << '\n';
        if ((out+out+out).find("010") == string::npos && known.insert(out).second)
            queue.push_back(out);
    }

    void extend(const string &w, int k) {
        auto &a = layer[k], &b = layer[k+1];
        if (w == "1") {
            for (int i = 0; i < b.size(); ++i)
                if (!b.pos[i]) lift(w, k, i, b.length[i]);
            return;
        }

        assert(w.front() == '0' && w.back() == '1');
        vector<pair<int, int>> runs;
        for (int i = 0; i < int(w.size()); ) {
            int j = i;
            while (w[j] == '0') ++j;
            int r = j;
            while (r < int(w.size()) && w[r] == '1') ++r;
            runs.emplace_back(j-i, r-j);
            i = r;
        }

        // Prefixing a one to a width-k row preserves its lexicographic rank.
        vector<int> dest(a.size());
        for (int i = 0; i < a.size(); ++i) {
            int z = i;
            for (auto [r, t] : runs) {
                z = b.power(a.power(z, r), t);
                if (z >= a.size()) {
                    z = -1;
                    break;
                }
            }
            dest[i] = z;
        }

        // dest is a partial injection, so every component is a path or a cycle.
        vector<char> seen(a.size());
        for (int y = 0; y < a.size(); ++y) if (!seen[y]) {
            int q = 0, z = y;
            while (z >= 0 && !seen[z]) {
                ++q;
                seen[z] = 1;
                z = dest[z];
            }
            if (z == y) lift(w, k, y, q);
        }
    }

    void close(int k) {
        for (size_t i = 0; i < queue.size(); ++i) {
            string w = queue[i];
            for (int j = 1; j <= k; ++j) extend(w, j);
        }
    }
};

int main(int argc, char **argv) {
    int k = argc > 1 ? stoi(argv[1]) : max_k;
    if (k < 1 || k > max_k) throw invalid_argument("expected K in 1..11");
    Graph(k).close(k);
    if (!cout) throw runtime_error("output write failed");
}
