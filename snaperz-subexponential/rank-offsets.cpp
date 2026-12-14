// Count the isolated occurrences and nearby offsets in rank-offsets.md.
// g++ -std=c++17 -O3 rank-offsets.cpp -o /tmp/offsets
#define RANK_AMBIGUITY_LIBRARY
#include "rank-ambiguity.cpp"

#include <cstdlib>
#include <limits>
#include <map>
#include <set>

namespace {
struct Windows {
    List id;
    int count = 2;

    void extend(int half) {
        std::unordered_map<Bits,int> names;
        for (int i = 0; i+half < int(id.size()); ++i) {
            Bits key = (Bits(id[i]) << 32) | id[i+half];
            id[i] = names.try_emplace(key, int(names.size())).first->second;
        }
        id.resize(id.size()-half);
        count = int(names.size());
    }
};

struct Marks {
    // All marked starts for name a form one linked list headed by head[a].
    List name, head, next, size, parent;

    Marks(const Windows& w, const Windows& core, int m) : name(w.id.size(),-1), head(w.count,-1),
            next(w.id.size(),-1), size(w.count), parent(w.count,-2) {
        const int pad = int(core.id.size()-w.id.size())/2;
        List last(core.count,-1);
        for (int i = 0; i < int(core.id.size()); ++i) {
            const int a = core.id[i], j = last[a];
            if (j >= 0 && i-j <= m/8) {
                if (j >= pad && j-pad < int(name.size())) name[j-pad] = -1;
            } else if (i >= pad && i-pad < int(name.size())) {
                name[i-pad] = w.id[i-pad];
            }
            last[a] = i;
        }
        for (int i = 0; i < int(name.size()); ++i) {
            const int a = name[i];
            if (a < 0) continue;
            next[i] = head[a];
            head[a] = i;
            ++size[a];
            int b = i ? name[i-1] : -1;
            if (parent[a] == -2) parent[a] = b;
            else if (parent[a] != b) parent[a] = -1;
        }
    }
};

struct Result {
    int peak = 1, site = -1, scale = 0, x = -1, y = -1;
    List offsets;
};

void scan(const Marks& left, const Marks& right, int m, int j, bool swap, Result& best) {
    // If both classes have parents, shifting every witness left
    // preserves all offsets. Inspect only classes missing a parent.
    const int w = m/32;
    std::vector<Bits> hits;
    for (int a = 0; a < int(left.head.size()); ++a) {
        if (left.parent[a] >= 0 || left.size[a] <= best.peak) continue;
        hits.clear();
        for (int x = left.head[a]; x >= 0; x = left.next[x]) {
            int stop = std::min(int(right.name.size())-1, x+w);
            for (int y = std::max(0,x-w); y <= stop; ++y) {
                int b = right.name[y];
                if (b < 0 || right.size[b] <= best.peak || (swap && right.parent[b] < 0))
                    continue;
                hits.push_back((Bits(b) << 32) | (w + (swap ? x-y : y-x)));
            }
        }
        if (int(hits.size()) <= best.peak) continue;
        std::sort(hits.begin(), hits.end());
        hits.erase(std::unique(hits.begin(), hits.end()), hits.end());
        for (int i = 0, end; i < int(hits.size()); i = end) {
            const int b = int(hits[i] >> 32);
            end = i+1;
            while (end < int(hits.size()) && int(hits[end] >> 32) == b) ++end;
            if (end-i <= best.peak) continue;
            best = {end-i,j,m,left.head[a],right.head[b],{}};
            if (swap) std::swap(best.x,best.y);
            for (int h = i; h < end; ++h)
                best.offsets.push_back(int(std::uint32_t(hits[h]))-w);
        }
    }
}

void offsets(const std::string& x, const std::string& y, int j, bool padded, Result& best) {
    if (x.size() != y.size() || x.size() >= std::numeric_limits<int>::max()/2)
        throw std::invalid_argument("invalid word lengths");
    int n = int(x.size());
    Windows a, b;
    for (int i = 0; i < n; ++i) {
        a.id.push_back(x[i]-'0');
        b.id.push_back(y[i]-'0');
    }
    for (int len = 2; len <= n; len *= 2) {
        int m = padded ? len/2 : len;
        if ((n-len)/(m/8+1)+1 <= best.peak) break;
        Windows ac, bc;
        if (padded) { ac = a; bc = b; }
        a.extend(len/2);
        b.extend(len/2);
        if (2*(m/32)+1 <= best.peak) continue;
        Marks p(a,padded ? ac : a,m), q(b,padded ? bc : b,m);
        scan(p,q,m,j,false,best);
        scan(q,p,m,j,true,best);
    }
}

// Independent literal enumeration for small words.
int literal(const std::string& x, const std::string& y, bool padded) {
    int n = int(x.size()), best = 1;
    for (int m = 32; m <= n; m *= 2) {
        auto groups = [&](const std::string& z) {
            std::map<std::string,List> all;
            for (int i = 0; i+m <= n; ++i) all[z.substr(i,m)].push_back(i);
            std::map<std::string,List> groups;
            int pad = padded ? m/2 : 0;
            for (auto& [word,v] : all) {
                for (int i : v) {
                    if (i < pad || i+m+pad > n) continue;
                    bool ok = true;
                    for (int h : v)
                        if (i != h && std::abs(i-h) <= m/8) ok = false;
                    if (ok) groups[z.substr(i-pad,m+2*pad)].push_back(i-pad);
                }
            }
            std::vector<List> marked;
            for (auto& entry : groups)
                if (int(entry.second.size()) > best) marked.push_back(entry.second);
            return marked;
        };
        auto a = groups(x), b = groups(y);
        for (auto& u : a) for (auto& v : b) {
            std::set<int> seen;
            for (int i : u) for (int h : v)
                if (std::abs(i-h) <= m/32) seen.insert(h-i);
            best = std::max(best,int(seen.size()));
        }
    }
    return best;
}

void self_check() {
    for (int p : {3,7,13,17,29,53,127}) {
        for (int q : {5,11,30,53,101}) {
            std::string a, b;
            for (int t = 0; t < 613; ++t) {
                a += t%p ? '0' : '1';
                b += (t+3)%q ? '0' : '1';
            }
            for (bool padded : {false,true}) {
                Result r;
                offsets(a,b,1,padded,r);
                if (r.peak != literal(a,b,padded)) throw std::logic_error("pulse trains");
            }
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    bool check = false, padded = true;
    std::cout << "width period H site m x y offsets\n";
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--plain") {
            padded = false;
            continue;
        }
        if (std::string(argv[i]) == "--check") {
            self_check();
            check = true;
            continue;
        }
        int n = std::stoi(argv[i]);
        auto ticks = lap(n);
        Result best;
        std::string x(ticks.size(),'0'), y = x;
        for (int j = 1; j < n; ++j) {
            for (int t = 0; t < int(ticks.size()); ++t)
                y[t] = char('0'+((ticks[t].mask >> j)&1));
            if (j > 1) {
                int old = best.peak;
                offsets(x,y,j-1,padded,best);
                if (check && best.peak != std::max(old,literal(x,y,padded)))
                    throw std::logic_error("incorrect offset count");
            }
            x.swap(y);
        }
        std::cout << n << ' ' << ticks.size() << ' ' << best.peak << ' '
                  << best.site << ' ' << best.scale << ' ' << best.x << ' ' << best.y;
        for (int d : best.offsets) std::cout << ' ' << d;
        std::cout << std::endl;
    }
}
