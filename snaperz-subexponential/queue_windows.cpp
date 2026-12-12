// Enumerate the driven singleton queue's cycle tree until the unique
// nonempty queue in a period-64 cycle has absorbed all its neighbors.
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>

constexpr int limit = 64;
using Tape = std::array<int, limit+1>;

struct Node {
    int t = 0, d = 1, transient_bound = 0;
    Tape x = {1}, len = {1};
    std::vector<int> choices;
};

struct Pass {
    Tape x{}, len{};
    int bit = 0, width = 0;
};

static std::int64_t gates = 0;

static Pass run(const Node& s, int a) {
    Pass p;
    int pos = 0;
    for (int j = 0; j < s.d; ++j) {
        const int end = pos+s.len[j];
        if (pos == end)
            continue;  // Empty queue passes its input through instantly.
        int c = a ? 1 : s.x[pos++];
        int start = p.width;
        gates += end-pos;
        while (pos < end) {
            int b = s.x[pos++];
            if (c == 0) {
                p.x[p.width++] = 0;
                c = b;
            } else if (c == 1) {
                p.x[p.width++] = b+1;
                c = 0;
            } else {
                p.x[p.width++] = c-1;
                c = b+1;
            }
        }
        assert(c == 0 || c == 1);
        if (!c)
            p.x[p.width++] = 0;
        a = c;
        p.len[j] = p.width-start;
    }
    assert(pos == s.d);
    p.bit = a;
    return p;
}

static Node close(const Node& s, const Pass& p, bool split) {
    assert(p.width == s.d);
    Node t = s;
    ++t.t;
    t.x = p.x;
    t.len = p.len;
    if (split)
        t.choices.push_back(p.bit);
    else
        t.transient_bound += s.d;
    return t;
}

static Node twice(const Node& s, const Pass& p, const Pass& q) {
    assert(p.width == s.d-1 && q.width == s.d+1 && 2*s.d <= limit);
    Node t = s;
    ++t.t;
    t.d *= 2;
    for (int i = 0; i < t.d; ++i) {
        t.x[i] = i < p.width ? p.x[i] : q.x[i-p.width];
        t.len[i] = i < s.d ? p.len[i] : q.len[i-s.d];
    }
    return t;
}

static void report(const Node& s, const char* event) {
    std::printf("{\"t\":%d,\"d\":%d,\"event\":\"%s\",\"bound\":%d,\"path\":\"",
                s.t, s.d, event, s.transient_bound);
    for (int a : s.choices)
        std::printf("%d", a);
    std::printf("\",\"word\":[");
    for (int i = 0; i < s.d; ++i)
        std::printf("%s%d", i ? "," : "", s.x[i]);
    std::puts("]},");
}

int main() {
    std::vector<Node> pending(1);
    std::array<int, limit+1> count{}, max_depth{};
    std::puts("{\"events\":[");
    while (!pending.empty()) {
        Node s = pending.back();
        pending.pop_back();
        bool merged = false;
        while (true) {
            ++count[s.d];
            if (s.t > max_depth[s.d])
                max_depth[s.d] = s.t;
            if (!merged && s.len[s.d-1] == s.d) {
                report(s, "merged");
                if (s.d == limit)
                    break;
                merged = true;
            }
            const auto p = run(s, 0), q = run(s, 1);
            if (p.bit == q.bit) {
                s = close(s, p.bit ? q : p, false);
            } else if (p.bit == 0) {
                report(s, "split");
                pending.push_back(close(s, q, true));
                s = close(s, p, true);
            } else {
                report(s, "double");
                s = twice(s, p, q);
                merged = false;
            }
        }
    }
    std::printf("{\"gates\":%lld}],\"complete\":[", static_cast<long long>(gates));
    for (int i = 1; i < limit; i *= 2)
        std::printf("%s[%d,%d,%d]", i == 1 ? "" : ",", i, count[i], max_depth[i]);
    std::puts("]}");
}
