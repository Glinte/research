// Verify the three packed values of P in rank-gap-forks.md.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

namespace {
using Label = std::array<int, 5>; // a, cut, b, site, scale
using Hash = std::uint64_t;
constexpr int site = 24, length = 300, blocks = 5;
constexpr Hash base = 12345678910111213ULL;

void require(bool ok) {
    if (!ok) throw std::runtime_error("certificate failed");
}

struct Terminal {
    int start, end, parent, guard;
    int parent_start = -1;
};

struct Case {
    int n;
    Label top, leaf;
    std::vector<Terminal> terms;
};

struct Packed {
    std::array<int, 50> x{};

    // Emit cuts with a meeting in the output.
    template<class Contact>
    void step(int n, Contact contact) {
        for (int j = 1; j < n; ++j) {
            if (x[j] > x[j-1]+1) continue;
            if (x[j] > x[j-1]) --x[j];
            else if (j+1 == n || x[j+1] > x[j]) ++x[j];
            contact(j);
        }
    }

    Hash support(int n) const {
        Hash bits = 0;
        for (int i = 0; i < n; ++i) bits |= Hash(1) << (x[i]+1);
        return bits;
    }
};

int symbol(Hash bits) {
    // At site j, shift bits right j places before calling.
    return ((bits >> 1)&3) + 4*((bits & (bits >> 1))&1);
}

using Order = std::pair<int, int>; // ending output, site (all words have equal length)
using Targets = std::map<Hash, Order>;

int geometric_bound(Case test, Targets& targets) {
    const int n = test.n;
    const auto top = test.top, leaf = test.leaf;
    const int c = leaf[1], d = top[1];
    require(leaf[0] == 0 && top[0] == 0 && leaf[2] == d && d == c+1);
    require(2*(top[2]-c+top[4]-leaf[4]) < leaf[4]);
    std::vector<int> last(n+1);
    std::vector<std::map<Label,int>> pending(n);
    std::map<std::pair<Label,Label>,int> counts;
    int best = 1, time = 0;
    std::size_t index = 0;
    Hash hash = 0;
    int first = 0;
    bool changed = false;
    Packed lap;
    do {
        ++time;
        std::array<std::pair<int,int>,50> closed;
        int size = 0;
        lap.step(n, [&](int j) {
            if (time-last[j] >= 128) closed[size++] = {j,last[j]};
            else require(pending[j].empty());
            last[j] = time;
        });
        // Read the five blocks only between two complete covers.
        auto& term = test.terms[std::min(index, test.terms.size()-1)];
        const int offset = time-term.guard;
        if (offset == 0)
            require(*std::min_element(last.begin()+1, last.begin()+c) > term.start);
        if (offset > 0 && offset <= blocks*length) {
            require(lap.x[c] > site);
            const int v = symbol(lap.support(n) >> site);
            if ((offset-1)%length == 0) {
                hash = 0;
                first = v;
                changed = false;
            }
            hash = hash*base+v;
            changed |= v != first;
            if (offset%length == 0)
                require(changed && targets.emplace(hash, Order{time,site}).second);
        }
        if (time == term.end-1)
            require(*std::min_element(last.begin()+1, last.begin()+c)
                    > term.guard+blocks*length);

        for (int i = 0; i < size; ++i) {
            auto [cut, prev] = closed[i];
            int a = cut-1, b = cut+1;
            while (last[a] > prev) --a;
            while (last[b] > prev) ++b;
            int scale = 0;
            for (int v = time-prev; v > 1; v /= 2) ++scale;
            Label label{a,cut,b,lap.x[cut-1],scale};
            // Count each terminal label at most once per top.
            for (auto& [suffix,multiplicity] : pending[cut])
                if (multiplicity >= 2 && suffix[0] == a &&
                    2*(b-suffix[1]+scale-suffix[4]) < suffix[4])
                    best = std::max(best, ++counts[{label,suffix}]);
            pending[cut].clear();
            // This same event can be a terminal for future tops.
            for (int j = b; j < n && 2*(j+2-cut) < scale; ++j)
                if (last[j] <= prev) ++pending[j][label];

            // The top cut d is the only exterior of the terminal.
            if (cut == c && time == term.end) {
                require(prev == term.start && label == leaf && term.parent > time);
                term.parent_start = last[d];
                ++index;
            }
            if (cut == d && label == top)
                for (auto& t : test.terms)
                    if (t.parent == time && t.parent_start == prev) t.parent = 0;
        }
    } while (lap.x[n-1]);
    require(index == test.terms.size());
    for (auto& t : test.terms) require(t.parent == 0);
    std::cout << n << ' ' << time << ' ' << counts.size() << ' ' << best << std::endl;
    return best;
}

// Equality of words implies equality of hashes. Any earlier hit,
// even a collision, invalidates the certificate.
void freshness(int n, Targets targets) {
    std::array<bool,65536> filter{};
    for (auto [h,where] : targets) filter[h & 65535] = true;
    std::array<Hash,50> hash{};
    std::array<Hash,length> ring{};
    Hash power = 1;
    for (int i = 0; i < length; ++i) power *= base;
    Packed lap;
    for (int t = 1; !targets.empty(); ++t) {
        lap.step(n, [](int){});
        Hash x = lap.support(n), old = ring[t%length];
        ring[t%length] = x;
        for (int j = 0; j < n; ++j, x >>= 1, old >>= 1) {
            Hash h = hash[j] = hash[j]*base+symbol(x)-power*symbol(old);
            if (t < length || !filter[h & 65535]) continue;
            auto p = targets.find(h);
            if (p == targets.end()) continue;
            require(p->second == Order(t,j));
            targets.erase(p);
        }
        require(lap.x[n-1] || targets.empty());
    }
}

void verify(Case test) {
    std::map<int,int> copies;
    int previous = 0;
    for (auto t : test.terms) {
        require(previous < t.start && t.start < t.guard &&
                t.guard+length*blocks < t.end-1 && t.end < t.parent);
        ++copies[t.parent];
        previous = t.end;
    }
    for (auto [time,k] : copies) require(k == 2);
    Targets targets;
    int upper = geometric_bound(test, targets);
    require(upper == int(copies.size()) && upper < blocks);
    require(targets.size() == blocks*test.terms.size());
    freshness(test.n, targets);
    std::cout << "verified P = " << upper << std::endl;
}
} // namespace

int main() {
    std::cout << "n period geometric_profiles upper_bound\n";
    verify({43, {0,41,42,39,14}, {0,40,41,37,11}, {
        {458167,460670,478334,458372}, {469357,472199,478334,469616},
        {1760118,1762960,1786345,1760349}, {1771647,1774150,1786345,1772089}}});
    verify({45, {0,44,45,43,15}, {0,43,44,40,12}, {
        {153410,159774,165874,153744}, {160321,165094,165874,160382},
        {564797,569570,603356,565522}, {570117,576481,603356,570546}}});
    verify({49, {0,48,49,45,14}, {0,47,48,41,11}, {
        {39054436,39057513,39083563,39054819}, {39068351,39070882,39083563,39068413},
        {43461137,43464217,43486328,43461506}, {43466630,43468930,43486328,43466661},
        {51226909,51229209,51237032,51227303}, {51231622,51234702,51237032,51231987},
        {55624957,55627488,55644777,55625073}, {55638326,55641403,55644777,55638679}}});
}
