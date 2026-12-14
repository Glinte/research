// Largest repeating 0-gap test in rank-mask-powers.md. Cyclic intervals.
#include <charconv>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <string_view>

#include "local_history_measure.h"

using snaperz::complexity::List;
using snaperz::complexity::suffix_array;

// Longest common prefix of cyclic rotations via an interval minimum
// on adjacent LCPs in the suffix array of two copies.
class Rotations {
    int n, count;
    List rank, tree;

public:
    explicit Rotations(const List& word) : n(int(word.size())), count(2*n+1),
                                          rank(count), tree(2*count, n) {
        List text(count);
        for (int j = 0; j < n; ++j) text[j] = text[j+n] = word[j]+1;
        auto sa = suffix_array(text, 1+*std::max_element(text.begin(), text.end()));
        for (int r = 0; r < count; ++r) rank[sa[r]] = r;
        int k = 0;
        for (int i = 0; i < count-1; ++i) {
            int j = sa[rank[i]-1];
            while (text[i+k] == text[j+k]) ++k;
            tree[count+rank[i]] = k;
            if (k) --k;
        }
        for (int i = count-1; i; --i)
            tree[i] = std::min(tree[2*i], tree[2*i+1]);
    }

    int common(int a, int b) const {
        int l = rank[a%n], r = rank[b%n], best = n;
        if (l > r) std::swap(l,r);
        for (l += 1+count, r += 1+count; l < r; l /= 2, r /= 2) {
            if (l%2) best = std::min(best, tree[l++]);
            if (r%2) best = std::min(best, tree[--r]);
            if (!best) return 0;
        }
        return best;
    }
};

// Candidate starts for a length-n window in a maximal run longer than n.
struct Starts {
    std::map<int,int> ranges;

    void exclude(int a, int b) {
        if (a > b) return;
        auto it = ranges.upper_bound(a);
        if (it != ranges.begin()) --it;
        while (it != ranges.end() && it->first <= b) {
            auto [l,r] = *it;
            if (r < a) {
                ++it;
                continue;
            }
            it = ranges.erase(it);
            if (l < a) ranges[l] = a-1;
            if (r > b) ranges[b+1] = r;
        }
    }
};

struct Result {
    int score = 1, start = 0, length = 0, period = 0;
};

enum class Mode { Gaps, Inner, Paired };

static Result measure(const List& x, Mode mode) {
    int n = int(x.size());
    List c = x;
    for (int j = 0; j < n; ++j)
        if (mode == Mode::Gaps || !x[(j+1)%n]) c[j] = x[j] > 0;
    if (mode == Mode::Paired) {
        List one = c;
        int base = 1+*std::max_element(one.begin(), one.end());
        for (int j = 0; j < n; ++j) c[j] += base*one[(n-j)%n];
    }
    Rotations gaps(c), back_gaps(List(c.rbegin(), c.rend()));
    Rotations sizes(x), back_sizes(List(x.rbegin(), x.rend()));
    Result best;

    // Greedily end each subinterval as soon as all required mismatches
    // have occurred. X(-q) starts at q-1 in the plain reversed list.
    auto passes = [&](int p, int start, int end, int s) {
        for (int block = 0; block < s; ++block) {
            int next = start;
            for (int e = s; e > 0; --e) {
                int d = e*p;
                if (start+d >= end) return false;
                int a = sizes.common(start,start+d);
                int b = back_sizes.common((start+n-1)%n,start+d-1);
                next = std::max(next, start+d+1+std::max(a,b));
                if (next > end) return false;
            }
            start = next;
        }
        return true;
    };

    auto inspect = [&](int p, int start, int length, bool cyclic) {
        int k = std::min(n,length);
        if (k/p < (best.score+1LL)*(best.score+1)) return;
        if (mode == Mode::Paired) {
            int lo = best.score, hi = int(std::sqrt(k/p))+1;
            while (lo+1 < hi) {
                int s = (lo+hi)/2;
                if (passes(p,start,start+k,s)) lo = s;
                else hi = s;
            }
            if (lo > best.score) best = Result{lo,start,k,p};
            return;
        }
        int extra = length-k;
        Starts possible;
        if (extra) possible.ranges[0] = extra;
        for (int e = 1; e*1LL*e <= k/p; ++e) {
            int d = e*p;
            int first = start;
            if (!extra) {
                if (sizes.common(start, start+d) >= k-d) break;
            } else if (cyclic) {
                // A fixed mismatch at m survives unless the window starts
                // at m+1 through m+d (cyclic). These exclusions cost < n
                // over all e, so a witness always survives.
                int m = sizes.common(0,d);
                if (m == n) break;
                possible.exclude(m+1, std::min(n-1,m+d));
                if (m+d >= n) possible.exclude(0, m+d-n);
            } else {
                // All length-n candidate windows compare X with X shifted
                // by d at the common position start+extra.
                int u = (start+extra)%n, v = (u+d)%n;
                int left = back_sizes.common(n-u,n-v);
                int right = sizes.common(u,v);
                possible.exclude(extra-left, extra+right-(n-d));
            }
            if (extra) {
                if (possible.ranges.empty()) break;
                first = (start+possible.ranges.begin()->first)%n;
            }
            if (e > best.score) best = Result{e, first, k, p};
        }
    };

    for (int p = 1; p <= n/4 && n/p >= (best.score+1LL)*(best.score+1); ++p) {
        bool linear = mode == Mode::Paired;
        for (int t = 0; t < (linear ? n-p : n+p); t += p) {
            int u = t%n, v = (u+p)%n;
            int right = gaps.common(u,v);
            if (linear) right = std::min(right,n-p-t);
            if (right == n) {
                inspect(p,0,2*n-1,true);
                break;
            }
            // In a run of length >= 4p there is a multiple of p
            // in the first p positions, with at least 2p matches left.
            if (right < 2*p) continue;
            int left = back_gaps.common(n-u,n-v);
            if (linear) left = std::min(left,t);
            int start = (u+n-left)%n;
            inspect(p,start,left+right+p,false);
            t += (right/p)*p;
        }
    }
    return best;
}

static int integer(std::string_view x) {
    int value;
    auto end = x.data() + x.size();
    auto result = std::from_chars(x.data(), end, value);
    return result.ec == std::errc{} && result.ptr == end ? value : -1;
}

static void report(const List& x, int edge, Mode mode) {
    auto r = measure(x, mode);
    std::cout << edge << ' ' << x.size() << ' ' << r.score << ' '
              << r.start << ' ' << r.length << ' ' << r.period << '\n';
}

int main(int argc, char** argv) {
    constexpr int limit = (std::numeric_limits<int>::max()-4)/4;
    Mode mode = Mode::Gaps;
    if (argc > 1 && std::string_view(argv[1]) == "--keep-inner") mode = Mode::Inner;
    if (argc > 1 && std::string_view(argv[1]) == "--paired") mode = Mode::Paired;
    if (mode != Mode::Gaps) {
        --argc;
        ++argv;
    }
    if (argc == 2 && std::string_view(argv[1]) == "--words") {
        std::string word;
        while (std::cin >> word) {
            if (word.size() > size_t(limit)) return 2;
            List x;
            for (char c : word) {
                if (c < '0' || c > '9') return 2;
                x.push_back(c-'0');
            }
            report(x,0,mode);
        }
        return 0;
    }
    int n = argc >= 2 ? integer(argv[1]) : 0;
    int first = argc == 3 ? integer(argv[2]) : 1;
    int stop = argc == 3 ? first : std::max(n,1)-1;
    if (argc > 3 || n < 2 || n > 64 || first < 1 || first >= n) {
        std::cerr << "usage: rank-mask-powers [--keep-inner|--paired] n [cut]   (2 <= n <= 64)\n"
                     "       rank-mask-powers [--keep-inner|--paired] --words   (single-digit entries)\n";
        return 2;
    }
    std::vector<std::uint64_t> masks;
    List row(n);
    row[0] = n;
    do {
        if (masks.size() >= size_t(limit)) return 1;
        std::uint64_t s = 0;
        for (int j = 0; j < n; ++j)
            if (row[j]) s |= std::uint64_t(1) << j;
        masks.push_back(s & (s << 1));
        for (int j = n-2; j >= 0; --j) {
            if (!row[j]) continue;
            if (row[j+1]) {
                ++row[j];
                --row[j+1];
            } else {
                row[j+1] = row[j]-1;
                row[j] = 1;
            }
        }
    } while (row[0] != n);

    for (int j = first; j <= stop; ++j) {
        List x;
        int run = 0;
        for (auto mask : masks) {
            if ((mask >> j) & 1) ++run;
            else {
                x.push_back(run);
                run = 0;
            }
        }
        x[0] = run;  // the root is a zero, with the last run before it
        report(x,j,mode);
    }
}
