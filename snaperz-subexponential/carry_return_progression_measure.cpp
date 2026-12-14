// Literal arithmetic-progression reuse tests. See carry-return-nested.md.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace {
using U64 = std::uint64_t;
using List = std::vector<int>;

int number(std::string_view text, int low, int high) {
    int value;
    auto end = text.data()+text.size();
    auto result = std::from_chars(text.data(), end, value);
    if (result.ec != std::errc{} || result.ptr != end || value < low || value > high)
        throw std::invalid_argument("invalid argument");
    return value;
}

List history(std::string_view mode, int n, int site, int cap) {
    List word;
    if (mode == "A" || mode == "R") {
        if (site >= n-1-(mode == "R")) throw std::invalid_argument("invalid rank");
        List row(n-1);
        const List root = row;
        do {
            if (int(word.size()) == cap) throw std::runtime_error("period cap reached");
            for (int i = 0; i < n-2; ++i) {
                int& c = row[i];
                int& b = row[i+1];
                if (site == i && mode == "R") word.push_back((!c) != (!b));
                if (c == 1) { --c; ++b; }
                else if (c == 0 && b) { ++c; --b; }
            }
            if (row.back() <= 1) row.back() ^= 1;
            if (mode == "A") word.push_back(row[site]);
        } while (row != root);
    } else if (mode == "V" || mode == "P") {
        if (site >= 2*n-1-(mode == "P")) throw std::invalid_argument("invalid tape site");
        List row(2*n);
        std::fill(row.begin(), row.begin()+n, 1);
        const List root = row;
        do {
            if (int(word.size()) == cap) throw std::runtime_error("period cap reached");
            int bit = 0;
            if (mode == "P") for (int j = 0; j <= site+2; ++j) bit ^= row[j];
            for (int j = 0; j+2 < 2*n; ++j)
                if (row[j]) std::swap(row[j+1], row[j+2]);
            if (mode == "P") bit ^= row[site];
            else for (int j = 0; j <= site; ++j) bit ^= row[j];
            word.push_back(bit);
        } while (row != root);
    } else throw std::invalid_argument("use A, R, V or P");
    return word;
}

struct Occurrence {
    U64 key;
    int start, stride;
};

// Fingerprints are used only for bucketing candidate matches. Whenever
// the word is too long to pack, equal hashes are checked letter by letter.
U64 mix(U64 x) {
    x = (x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x = (x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}

class Measure {
    const List& text;
    const int n, k, q;
    std::vector<Occurrence> entries;
    std::vector<List> divisors;
    std::vector<unsigned char> covered;
    std::vector<U64> source;

    bool same(const Occurrence& a, const Occurrence& b) const {
        for (int j = 0; j < k; ++j)
            if (text[a.start+j*a.stride] != text[b.start+j*b.stride]) return false;
        return true;
    }

    void classify(std::size_t lo, std::size_t hi) {
        if (hi-lo < 2) return;
        // For each eligible common outer stride, mark whether two starting
        // residues differ. Also retain the earliest word in each lane order.
        std::array<int, 65> residue, min_residue, by_stride, earliest;
        std::fill_n(residue.begin(), q+1, -1);
        std::fill_n(min_residue.begin(), q+1, q);
        std::fill_n(by_stride.begin(), q+1, -1);
        std::fill_n(earliest.begin(), q+1, -1);
        int first_end = n, last_start = -1, last_plain = -1;
        auto record = [](int& r, int a) { r = r == -1 || r == a ? a : -2; };
        for (std::size_t i = lo; i < hi; ++i) {
            auto [key, x, s] = entries[i];
            first_end = std::min(first_end, x+(k-1)*s);
            last_start = std::max(last_start, x);
            if (s == 1) last_plain = std::max(last_plain, x);
            for (int d : divisors[s]) {
                record(residue[d], x%d);
                min_residue[d] = std::min(min_residue[d], x%d);
            }
            record(by_stride[s], x%s);
            int& e = earliest[s];
            if (e < 0 || x%s < e%s || (x%s == e%s && x < e)) e = x;
        }
        for (std::size_t i = lo; i < hi; ++i) {
            auto [key, x, s] = entries[i];
            const int end = x+(k-1)*s;
            bool past = first_end < x;
            bool separate = past || last_start > end;
            bool one = separate || by_stride[s] == -2;
            bool compatible = one;
            int e = earliest[s];
            bool earlier_plain = s == 1 && e+k <= x;
            bool earlier_one = past || e%s < x%s;
            bool earlier = earlier_one;
            for (int d : divisors[s]) {
                compatible |= residue[d] == -2;
                earlier |= min_residue[d] < x%d;
            }
            bool plain = s == 1 && (earlier_plain || last_plain > end);
            int flags = 1 + 2*compatible + 4*one + 8*past + 16*plain
                          + 32*earlier_plain + 64*earlier_one + 128*earlier;
            for (int j = x; j <= end; j += s) covered[j] |= flags;
            if (e%s < x%s || x-e >= k*s) source[x] |= U64(1) << (s-1);
        }
    }

    void batch(bool exact) {
        std::sort(entries.begin(), entries.end(), [](const auto& a, const auto& b) {
            return a.key < b.key;
        });
        std::size_t lo = 0;
        while (lo < entries.size()) {
            std::size_t hi = lo+1;
            while (hi < entries.size() && entries[lo].key == entries[hi].key) ++hi;
            bool collision = false;
            if (!exact) {
                for (std::size_t i = lo+1; i < hi && !collision; ++i)
                    collision = !same(entries[lo], entries[i]);
            }
            if (!collision) classify(lo, hi);
            else {
                std::sort(entries.begin()+lo, entries.begin()+hi, [&](const auto& a, const auto& b) {
                    for (int j = 0; j < k; ++j) {
                        int x = text[a.start+j*a.stride], y = text[b.start+j*b.stride];
                        if (x != y) return x < y;
                    }
                    return false;
                });
                for (std::size_t i = lo; i < hi;) {
                    std::size_t j = i+1;
                    while (j < hi && same(entries[i], entries[j])) ++j;
                    classify(i, j);
                    i = j;
                }
            }
            lo = hi;
        }
    }

public:
    Measure(const List& word, int length, int bound)
        : text(word), n(int(text.size())), k(length), q(bound), divisors(q+1), covered(n), source(n) {
        for (int s = 1; s <= q; ++s)
            for (int d = 2; d <= s; ++d) if (s%d == 0) divisors[s].push_back(d);
    }

    void run(bool prior) {
        bool exact = k <= 64 && *std::max_element(text.begin(), text.end()) <= 1;
        U64 base = exact ? 2 : 0x9e3779b185ebca87ULL, power = 1;
        for (int j = 0; j < std::min(n, k); ++j) power *= base;
        // Keep only one bucket of keys in memory at a time.
        U64 batches = 1;
        while (U64(n)*q > 1500000*batches) batches *= 2;
        entries.reserve(U64(n)*q/batches+1);
        for (U64 bucket = 0; bucket < batches; ++bucket) {
            entries.clear();
            for (int s = 1; s <= q && std::int64_t(k-1)*s < n; ++s) {
                for (int a = 0; a < s; ++a) {
                    U64 hash = 0;
                    for (int j = a; j < n; j += s) {
                        hash = base*hash+text[j];
                        int start = j-(k-1)*s;
                        if (start < a) continue;
                        if (start >= s) hash -= power*text[start-s];
                        if ((mix(hash)&(batches-1)) == bucket)
                            entries.push_back({hash, start, s});
                    }
                }
            }
            batch(exact);
        }
        std::cout << n << ' ' << k << ' ' << q;
        for (int flag = prior ? 32 : 1; flag <= (prior ? 128 : 16); flag *= 2) {
            int uncovered = 0;
            for (int f : covered) uncovered += !(f&flag);
            std::cout << ' ' << uncovered;
        }
        if (prior) {
            std::cout << '\n';
            return;
        }
        // At fixed stride, all candidate source intervals precede the target
        // in lane order. Greedy equal-length packing is optimal per lane.
        int best = 0, stride = 1;
        for (int s = 1; s <= q; ++s) {
            List next(s);
            int copied = 0;
            for (int i = 0; i < n; ++i) {
                if ((source[i] >> (s-1)) & 1) {
                    if (i < next[i%s]) continue;
                    next[i%s] = i+k*s;
                    copied += k;
                }
            }
            if (copied > best) { best = copied; stride = s; }
        }
        std::cout << ' ' << stride << ' ' << best << '\n';
    }
};

// All windows in chosen lanes stay available, including windows crossing
// earlier copy seams. A trial rolls back its own words after scoring.
class BlockPlan {
    const List& text;
    const int n, k, q;
    const bool exact;
    const U64 base;
    U64 power = 1;
    using Index = std::unordered_multimap<U64, std::pair<int, int>>;
    Index index;
    std::vector<Index::iterator> pending;

    bool same(int x, int s, int y, int t) const {
        if (exact) return true;
        for (int j = 0; j < k; ++j)
            if (text[x+j*s] != text[y+j*t]) return false;
        return true;
    }

    int build(int begin, int end, int s, bool trial) {
        if (std::int64_t(k-1)*s >= end-begin) return 0;
        int copies = 0;
        for (int a = 0; a < s; ++a) {
            int lo = begin+(a-begin%s+s)%s, next = lo;
            U64 hash = 0;
            for (int j = lo; j < end; j += s) {
                hash = base*hash+text[j];
                int x = j-(k-1)*s;
                if (x < lo) continue;
                if (x >= lo+s) hash -= power*text[x-s];
                auto [it, last] = index.equal_range(hash);
                while (it != last && !same(x, s, it->second.first, it->second.second)) ++it;
                if (it == last) {
                    auto entry = index.emplace(hash, std::make_pair(x, s));
                    if (trial) pending.push_back(entry);
                } else {
                    int y = it->second.first;
                    if (x >= next && (y < begin || y%s < a || x-y >= k*s)) {
                        ++copies;
                        next = x+k*s;
                    }
                }
            }
        }
        for (auto it : pending) index.erase(it);
        pending.clear();
        return copies;
    }

public:
    BlockPlan(const List& word, int length, int bound)
        : text(word), n(int(text.size())), k(length), q(bound),
          exact(k <= 64 && *std::max_element(text.begin(), text.end()) <= 1),
          base(exact ? 2 : 0x9e3779b185ebca87ULL) {
        for (int j = 0; j < std::min(n, k); ++j) power *= base;
        // At most one entry per position in all selected and trial lanes
        // combined, so rollback iterators stay valid across insertions.
        index.reserve(n);
    }

    void run(int width) {
        int copies = 0, changed = 0;
        std::int64_t extra = 0;
        for (int begin = 0; begin < n;) {
            int end = begin+std::min(n-begin, width);
            int best = 1, score = 0;
            for (int s = 1; s <= q; ++s) {
                int gain = (k-1)*build(begin, end, s, true) - (s > 1 ? s : 0);
                if (gain > score) { best = s; score = gain; }
            }
            copies += build(begin, end, best, false);
            if (best > 1) { ++changed; extra += best; }
            begin = end;
        }
        std::cout << n << ' ' << k << ' ' << q << ' ' << width << ' '
                  << k*copies << ' ' << changed << ' ' << extra << '\n';
    }
};
} // namespace

int main(int argc, char** argv) {
    try {
        bool prior = argc >= 2 && std::string_view(argv[1]) == "--prior";
        int width = 0;
        if (prior) { --argc; ++argv; }
        else if (argc >= 3 && std::string_view(argv[1]) == "--blocks") {
            width = number(argv[2], 1, std::numeric_limits<int>::max());
            argc -= 2;
            argv += 2;
        }
        List text;
        int arg;
        constexpr int max_size = std::numeric_limits<int>::max()-128;
        if (argc == 5 && std::string_view(argv[1]) == "--word") {
            for (char c : std::string_view(argv[2])) {
                if (c < '0' || c > '9') throw std::invalid_argument("use digits");
                text.push_back(c-'0');
            }
            if (text.empty()) throw std::invalid_argument("empty word");
            arg = 3;
        } else if (argc == 6 || argc == 7) {
            int n = number(argv[2], 2, max_size/2);
            int i = number(argv[3], 0, 2*n-2);
            int cap = argc == 7 ? number(argv[6], 1, max_size) : 2000000;
            text = history(argv[1], n, i, cap);
            arg = 4;
        } else throw std::invalid_argument("usage: progressions [--prior | --blocks width] A/R/V/P n i k q [cap] | --word digits k q");
        int k = number(argv[arg], 2, max_size), q = number(argv[arg+1], 1, 64);
        if (width) BlockPlan(text, k, q).run(width);
        else Measure(text, k, q).run(prior);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
