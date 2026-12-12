// Verify a periodic family of erasure endpoints with a single finite sweep.
// Arguments: first width, candidate period, number of sweeps.
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <string_view>
#include <vector>

static bool parse(std::string_view s, int &n) {
    auto result = std::from_chars(s.data(), s.data() + s.size(), n);
    return result.ec == std::errc{} && result.ptr == s.data() + s.size()
           && n >= 0;
}

int main(int argc, char **argv) {
    int k, d, t;
    if (argc != 4 || !parse(argv[1], k) || !parse(argv[2], d)
        || !parse(argv[3], t) || d < 1 || d > 1000000 || k > 1000000-d)
        return 2;

    // cmp and inside also test the candidate start k-1 when k>0.
    int cmp = k ? k-1 : 0, left = k, inside = k+d-1, right = k+d;
    std::vector<int> x(right, 1);
    std::int64_t gates = 0, lost = 0, merged = d == 1 ? 0 : -1;
    for (std::int64_t s = 1; s <= t; ++s) {
        gates += right-1;
        int a = x[0];
        for (int i = 0; i < right-1; ++i) {
            const int b = x[i+1];
            if (a == 0) {
                x[i] = 0;
                a = b;
            } else if (a == 1) {
                x[i] = b+1;
                a = 0;
            } else {
                x[i] = a-1;
                a = b+1;
            }
        }
        x[right-1] = a;
        for (int *p : {&cmp, &left, &inside, &right})
            if (*p && x[*p-1] > 0) --*p;
        if (right-left != d) {
            std::printf("{\"failed_at\":%lld}\n", static_cast<long long>(s));
            return 0;
        }
        if (k && !lost && inside-cmp != d) lost = s;
        if (merged < 0 && left == inside) merged = s;
    }

    std::printf("{\"start\":%d,\"period\":%d,\"steps\":%d,\"gates\":%lld,"
                "\"merge\":%lld,\"prior_mismatch\":%lld,"
                "\"prior\":%d,\"left\":%d,\"inside\":%d,\"right\":%d,\"state\":[",
                k, d, t, static_cast<long long>(gates),
                static_cast<long long>(merged), static_cast<long long>(lost),
                cmp, left, inside, right);
    for (int i = 0; i < right; ++i)
        std::printf("%s%d", i ? "," : "", x[i]);
    std::puts("]}");
}
