// g++ -std=c++17 -O3 rank-mask-ambiguity.cpp -o /tmp/mask-ambiguity
#define RANK_AMBIGUITY_LIBRARY
#include "rank-ambiguity.cpp"

struct WaitScore {
    int peak = 0, span = 0, cost = 0, site = -1, scale = 0;
};

void waits(const List& x, const List& y, int site, WaitScore& out, bool check) {
    auto u = mismatches(x), v = mismatches(y);
    auto ids = x;
    const int n = int(x.size());
    for (int k = 1; k < int(ids.size()); k *= 2) {
        ids = doubled(ids, k);
        const int stop = n-2*k+1;
        auto use = [&](int i) {
            return u[i+2*k] != u[i+2] && v[i+2*k] != v[i+2];
        };
        List values(stop), all(stop);
        bool unresolved = false;
        for (int i = 0; i < stop; ++i) {
            int id = ids[i], bit = 1 << y[i+k];
            if (use(i)) values[id] |= bit;
            all[id] |= bit;
            if (all[id] == 3) unresolved = true;
        }
        if (!unresolved) break;
        // A maximum is attained in an interval ending at a mark.
        List starts;
        int left = 0;
        for (int i = 0; i < stop; ++i) {
            bool marked = use(i) && values[ids[i]] == 3;
            if (check) {
                bool exact = false;
                for (int j = 0; j < stop; ++j) {
                    if (use(i) && use(j) && y[i+k] != y[j+k] &&
                        std::equal(x.begin()+i, x.begin()+i+2*k, x.begin()+j)) {
                        exact = true;
                        break;
                    }
                }
                if (exact != marked) throw std::logic_error("wrong P ambiguity");
            }
            if (!marked) continue;
            starts.push_back(i);
            while (starts[left] <= i-k) ++left;
            const int count = int(starts.size())-left, span = i-starts[left]+1;
            const int cost = count >= 31 ? span : std::min(span, 1 << count);
            out.peak = std::max(out.peak, count);
            out.span = std::max(out.span, span);
            if (cost > out.cost) {
                out.cost = cost;
                out.site = site;
                out.scale = k;
            }
        }
    }
}

void sample(int n, bool check) {
    auto ticks = lap(n);
    int p = int(ticks.size());
    auto at = [&](int j, int t) {
        return j > 0 && j < n && (ticks[(p+t)%p].mask & (Bits(1) << j));
    };
    Score q;
    WaitScore w;
    for (int j = 1; j < n; ++j) {
        List raw(p), ends(p), x(p), wait(p);
        for (int t = 0; t < p; ++t) {
            raw[t] = at(j,t);
            ends[t] = at(j+1,t-1) && !at(j+1,t) && !at(j+1,t+1);
            x[t] = raw[t]+2*ends[t];
            wait[t] = j > 1 && raw[t] && !at(j,t-1) && !at(j,t-2)
                      && !(at(j-2,t-2) && !at(j-2,t-1));
        }
        measure({raw, ends, {}}, j, q, check, true);
        waits(x, wait, j, w, check);
    }
    std::cout << n << ' ' << p << ' ' << q.peak << ' ' << w.peak << ' '
              << w.span << ' ' << w.cost << ' ' << w.site << ' ' << w.scale << std::endl;
}

int main(int argc, char** argv) {
    std::cout << "width period Qmax Pmax Pspan Pcost site k\n";
    bool check = false;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--check") check = true;
        else sample(std::stoi(argv[i]), check);
    }
}
