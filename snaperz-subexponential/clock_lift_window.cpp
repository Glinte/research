// Evaluate one age exclusion on a single all-one eroder.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <vector>

using Clock = std::int64_t;

static Clock number(const char* x) {
    char* end = nullptr;
    auto value = std::strtoll(x, &end, 10);
    if (!*x || *end || value < 0 ||
        value >= std::numeric_limits<Clock>::max())
        return -1;
    return value;
}

int main(int argc, char** argv) {
    const auto b = argc == 3 ? number(argv[1]) : -1;
    const auto h = argc == 3 ? number(argv[2]) : -1;
    if (b < 1 || h < 0 || b >= std::numeric_limits<int>::max() ||
        h > std::numeric_limits<Clock>::max() / b) {
        std::fprintf(stderr, "expected positive width and nonnegative horizon\n");
        return 2;
    }
    int m = int(b);
    std::vector<int> x(m, 1);
    std::vector<Clock> birth(m+1, 0);
    Clock gates = 0;
    for (Clock t = 1; t <= h; ++t) {
        int c = x[0], height = 0;
        gates += m-1;
        birth[0] = t;
        for (int i = 1; i <= m; ++i) {
            int a = c;
            if (i < m) {
                int r = x[i];
                if (!a) {
                    c = r;
                } else if (a == 1) {
                    a = r+1;
                    c = 0;
                } else {
                    --a;
                    c = r+1;
                }
            }
            x[i-1] = a;
            height += a-1;
            // Keep a balanced cut's previous origin on a zero cell.
            // Noncontacts do not need a value until the next overwrite.
            if (!height && a)
                birth[i] = birth[i-1];
        }
        m -= x[m-1];
        if (!m || birth[m]) {
            std::printf("{\"loss\":%lld}\n", static_cast<long long>(t));
            return 0;
        }
    }

    int oldest = 0, height = 0;
    Clock gap = h+1;
    for (int i = 1; i <= m; ++i) {
        height += x[i-1]-1;
        if (height) continue;
        if (birth[i]) gap = birth[i];
        else if (!oldest) oldest = i;
    }
    std::printf("{\"remaining\":%d,\"oldest\":%d,\"gap\":%lld,\"gates\":%lld}\n",
                m, oldest, static_cast<long long>(gap), static_cast<long long>(gates));
}
