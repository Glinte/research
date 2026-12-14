// Least scale separating the two marks in the graph of aligned neighborhoods.
// This is a measurement on literal laps. See rank-alignment-census.md.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using std::vector;

// Exact names of all aligned and unaligned blocks of each power-of-two length.
class Blocks {
    int n;
    vector<vector<int>> names;

public:
    explicit Blocks(const vector<int>& word) : n(word.size()), names{word} {
        int classes = *std::max_element(word.begin(), word.end()) + 1;
        for (int h = 1; h <= n/2; h *= 2) {
            const auto& old = names.back();
            int len = n-2*h+1;
            vector<int> order(len), tmp(len), next(len), counts(classes);
            std::iota(order.begin(), order.end(), 0);
            for (int offset : {h, 0}) {
                std::fill(counts.begin(), counts.end(), 0);
                for (int i : order) ++counts[old[i+offset]];
                std::partial_sum(counts.begin(), counts.end(), counts.begin());
                for (int k = len; k-- > 0;) {
                    int i = order[k];
                    tmp[--counts[old[i+offset]]] = i;
                }
                order.swap(tmp);
            }
            classes = 1;
            for (int k = 1; k < len; ++k) {
                int i = order[k-1], j = order[k];
                classes += old[i] != old[j] || old[i+h] != old[j+h];
                next[j] = classes-1;
            }
            names.push_back(std::move(next));
        }
    }

    bool same(int i, int d, int level) const {
        int j = i+d-(1<<level);
        const auto& ids = names[level];
        return ids[i] == ids[i+d] && ids[j] == ids[j+d];
    }

    int left(int i, int d) const {
        for (int level = int(names.size()); level-- > 0;) {
            int k = i-(1<<level);
            if (k >= 0 && names[level][k] == names[level][k+d]) i = k;
        }
        return i;
    }

    int right(int i, int d) const {
        for (int level = int(names.size()); level-- > 0;) {
            int k = i+(1<<level);
            if (k <= n-d && names[level][i] == names[level][i+d]) i = k;
        }
        return i;
    }
};

struct Edge {
    int left, right, next;
};

struct Result {
    int scale = 1;
    int a = 0, b = 0, shift = 0;
};

int find(vector<int>& parent, int v) {
    while (parent[v] != v) {
        parent[v] = parent[parent[v]];
        v = parent[v];
    }
    return v;
}

Result measure(const vector<int>& word, const vector<int>& marks) {
    const int n = word.size();
    if (n < 4) return {};
    vector<int> kinds(*std::max_element(word.begin(), word.end())+1);
    for (int i = 0; i < n; ++i) kinds[word[i]] |= marks[i];
    if (std::find(kinds.begin(), kinds.end(), 3) == kinds.end()) return {};

    Blocks blocks(word);
    vector<int> pending(n+1), head(n, -1);
    vector<Edge> edges;
    // Scan shifts in increasing order. In each dyadic band only the
    // smallest shift from each lower endpoint needs to be retained.
    for (int level = 0; (1<<level) <= (n-1)/3; ++level) {
        pending[n] = n;
        for (int i = n; i-- > 0;)
            pending[i] = kinds[word[i]] == 3 ? i : pending[i+1];
        for (int d = 1<<level; d < (2<<level) && d <= (n-1)/3; ++d) {
            for (int seam = 0; seam <= n-2*d;) {
                if (!blocks.same(seam, d, level)) {
                    seam += d;
                    continue;
                }
                // Maximal interval [a,b) where word[i] == word[i+d].
                int a = blocks.left(seam, d);
                int b = blocks.right(seam+d, d);
                for (int i = find(pending, a+d); i < b-d; i = pending[i]) {
                    int scale = std::min(i-a, b-1-i)/d;
                    edges.push_back({i, i+d, head[scale]});
                    head[scale] = int(edges.size())-1;
                    pending[i] = find(pending, i+1);
                }
                seam = (b/d+1)*d;
            }
        }
    }

    // Add edges in decreasing order of their last admissible scale.
    vector<int> parent(n), size(n, 1), a(n), b(n);
    std::iota(parent.begin(), parent.end(), 0);
    for (int t = 0; t < n; ++t) {
        if (marks[t] == 1) a[t] = t+1;
        if (marks[t] == 2) b[t] = t+1;
    }
    for (int s = n; --s > 0;) {
        for (int j = head[s]; j >= 0; j = edges[j].next) {
            const auto& e = edges[j];
            int x = find(parent, e.left), y = find(parent, e.right);
            if (x == y) continue;
            if (size[x] < size[y]) std::swap(x,y);
            parent[y] = x;
            size[x] += size[y];
            a[x] = std::max(a[x], a[y]);
            b[x] = std::max(b[x], b[y]);
            if (a[x] && b[x]) return {s+1, a[x], b[x], e.right-e.left};
        }
    }
    return {};
}

// On each period-d interval trim c*d letters from both ends and ask if
// at least one mask has period q*d there for some q <= c.
Result repeat_scale(const vector<int>& word, const vector<int>& marks) {
    const int n = word.size();
    if (n < 4 || std::find(marks.begin(), marks.end(), 1) == marks.end() ||
                 std::find(marks.begin(), marks.end(), 2) == marks.end()) return {};
    vector<int> left(n), right(n);
    for (int i = 0; i < n; ++i) {
        left[i] = marks[i] == 1;
        right[i] = marks[i] == 2;
    }
    Blocks blocks(word), a(left), b(right);
    Result worst;
    for (int level = 0; (1<<level) <= (n-1)/3; ++level) {
        for (int d = 1<<level; d < (2<<level) && d <= (n-1)/3; ++d) {
            for (int seam = 0; seam <= n-2*d;) {
                if (!blocks.same(seam, d, level)) {
                    seam += d;
                    continue;
                }
                int start = blocks.left(seam, d);
                int end = blocks.right(seam+d, d)+d;
                while (3LL*worst.scale*d < end-start) {
                    int lo = start+worst.scale*d, hi = end-worst.scale*d;
                    bool ok = false;
                    for (int q = 1; q <= worst.scale; ++q) {
                        int p = q*d;
                        if (a.right(lo, p) >= hi-p || b.right(lo, p) >= hi-p) {
                            ok = true;
                            break;
                        }
                    }
                    if (ok) break;
                    worst = {worst.scale+1, start+1, end, d};
                }
                seam = ((end-d)/d+1)*d;
            }
        }
    }
    return worst;
}

void print(const Result& r) {
    std::cout << r.scale << ' ' << r.a << ' ' << r.b << ' ' << r.shift << std::endl;
}

void packed(int n, bool repeats) {
    if (n < 1 || n > 255) throw std::invalid_argument("width outside 1..255");
    vector<vector<uint8_t>> sites(n, vector<uint8_t>(1,0));
    vector<int> x(n,0);
    do {
        for (int i = 1; i < n; ++i) {
            int gap = x[i]-x[i-1];
            if (gap == 1) --x[i];
            else if (!gap && (i+1 == n || x[i] < x[i+1])) ++x[i];
        }
        if (!x.back()) break;
        if (sites[0].size() == 3000000)
            throw std::runtime_error("measurement cap exceeded");
        for (int i = 0; i < n; ++i) sites[i].push_back(x[i]);
    } while (true);

    int p = sites[0].size();
    Result worst;
    int rank = 0;
    vector<int> word(p-1), marks(p-1);
    for (int j = 1; j < n-2; j += n%2 ? 1 : 2) {
        const auto &left = sites[j], &y = sites[j+1], &right = sites[j+2];
        for (int t = 1; t < p; ++t) {
            word[t-1] = 3*y[t]+1+y[t-1]-y[t];
            marks[t-1] = 0;
            if (y[t] == y[t-1]) {
                if (left[t] == y[t]) marks[t-1] |= 1;
                if (right[t-1] > y[t-1]) marks[t-1] |= 2;
            }
            if (marks[t-1] == 3) throw std::logic_error("overlapping marks");
        }
        Result r = repeats ? repeat_scale(word, marks) : measure(word, marks);
        if (r.scale > worst.scale) {
            worst = r;
            rank = j+2;
        }
    }
    std::cout << n << ' ' << p << ' ' << rank << ' ';
    print(worst);
}

int main(int argc, char** argv) {
    bool repeats = argc > 1 && std::string(argv[1]) == "--repeats";
    int first = repeats ? 2 : 1;
    if (argc == first+1 && std::string(argv[first]) == "--words") {
        std::string word, flags;
        while (std::cin >> word >> flags) {
            if (flags.size() != word.size() || flags.find_first_not_of(".AB") != std::string::npos)
                throw std::invalid_argument("expected one flag from .AB per symbol");
            vector<int> symbols, marks;
            for (unsigned char c : word) symbols.push_back(c);
            for (char c : flags) marks.push_back(c == 'A' ? 1 : c == 'B' ? 2 : 0);
            print(repeats ? repeat_scale(symbols, marks) : measure(symbols, marks));
        }
    } else {
        for (int i = first; i < argc; ++i) packed(std::stoi(argv[i]), repeats);
    }
}
