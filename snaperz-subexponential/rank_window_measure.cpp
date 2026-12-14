// Distinct maximal components in sliding windows of packed outputs.
// The root at time zero meets every cut, including on wrapped windows.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

using Time = std::uint64_t;

// Two consecutive, nonwrapping blocks on the global time grid.
// Store the output at each cut's first contact in a single block.
struct Block {
    std::vector<Time> time;
    std::vector<std::string> row;
    explicit Block(int n) : time(n + 1), row(n + 1) {}
};

struct Records {
    Time epoch = 0;
    std::unordered_set<std::string> rows;

    size_t add(Time start, const std::string& row) {
        if (epoch != start) {
            rows.clear();
            epoch = start;
        }
        rows.insert(row);
        return rows.size();
    }
};

struct Band {
    int upper;
    size_t count = 0;
    int left = 0, right = 0;
    Time start = 0, tick = 0;
};

void majority(int n, Time k) {
    std::vector<Band> bands;
    for (int w = n; w > 1; w /= 2)
        bands.push_back({w});
    std::vector<Records> intervals((n+1)*(n+1));
    std::vector<Time> last(n+1);
    std::vector<int> x(n+1), free;
    x[n] = n;
    Block before(n), now(n);
    std::string gaps(n-1, '\0');
    Time t = 0, pairs = 0;
    do {
        ++t;
        for (int i = 1; i < n; ++i) {
            const int gap = x[i] - x[i-1];
            x[i] += int(gap == 0 && x[i+1] > x[i]) - int(gap == 1);
            gaps[i-1] = static_cast<char>(x[i] - x[i-1]);
            if (gap < 2)
                last[i] = t;
        }
        for (int i = 1; i < n; ++i) {
            if (last[i] == t && !now.time[i]) {
                now.time[i] = t;
                now.row[i] = gaps;
            }
        }
        if (t % k) continue;
        if (t > k) {
            ++pairs;
            free.clear();
            for (int i = 0; i <= n; ++i)
                if (!before.time[i] && !now.time[i]) free.push_back(i);
            for (size_t j = 1; j < free.size(); ++j) {
                int a = free[j-1], b = free[j], width = b-a;
                if (width < 2) continue;
                auto& band = *std::find_if(bands.begin(), bands.end(),
                    [=](const Band& z) { return width > z.upper/2; });
                Time completion = 0;
                std::string key;
                for (int i = a+1; i < b; ++i) {
                    auto& block = before.time[i] ? before : now;
                    if (block.time[i] > completion) {
                        completion = block.time[i];
                        key = block.row[i].substr(a, width-1);
                    }
                }
                // Every enclosing free rectangle in this band has this
                // same majority component and this same first completion.
                for (int l = int(j)-1; l >= 0 && b-free[l] <= band.upper; --l) {
                    int c = free[l];
                    for (size_t r = j; r < free.size() && free[r]-c <= band.upper; ++r) {
                        int h = free[r];
                        Time start = 1 + std::max(last[c], last[h]);
                        size_t size = intervals[c*(n+1)+h].add(start, key);
                        if (size > band.count)
                            band = {band.upper, size, c, h, start, t};
                    }
                }
            }
        }
        std::swap(before, now);
        std::fill(now.time.begin(), now.time.end(), 0);
    } while (x[n-1]);
    std::cout << "period " << t << " block " << k << " pairs " << pairs << '\n'
              << "lower upper peak left right start tick\n";
    for (auto z : bands)
        std::cout << z.upper/2+1 << ' ' << z.upper << ' ' << z.count << ' '
                  << z.left << ' ' << z.right << ' ' << z.start << ' ' << z.tick << '\n';
}

Time measure(int n, Time length) {
    std::unordered_map<std::string, unsigned> names;
    std::vector<Time> last(n);
    std::vector<int> x(n + 1);
    x[n] = n;
    std::string gaps(n-1, '\0');
    Time t = 0, whole = 0;
    do {
        ++t;
        int first = 0;
        for (int i = 1; i <= n; ++i) {
            if (i < n) {
                const int gap = x[i] - x[i-1];
                x[i] += int(gap == 0 && x[i+1] > x[i]) - int(gap == 1);
                gaps[i-1] = static_cast<char>(x[i] - x[i-1]);
                if (gap < 2)
                    last[i] = t;
                if (t - last[i] < length)
                    continue;
            }

            // The interval of ranks [first, i) is one component.
            if (i - first == n)
                ++whole;  // All full rows on one lap are distinct.
            else if (i - first >= 2)
                names[gaps.substr(first, i - first - 1)] |= first ? 2u : 1u;
            first = i;
        }
    } while (x[n-1]);

    Time prefix = whole, later = 0;
    for (const auto& pair : names) {
        prefix += bool(pair.second & 1);
        later += bool(pair.second & 2);
    }
    std::cout << t << ' ' << length << ' ' << whole + names.size() << ' '
              << prefix << ' ' << later << ' ' << whole << '\n';
    return t;
}

int main(int argc, char** argv) {
    try {
        bool grid = argc == 4 && std::string(argv[2]) == "--majority";
        if (!grid && argc != 2 && argc != 3)
            throw std::invalid_argument("usage: measure width [length | --majority block]");
        const int n = std::stoi(argv[1]);
        const Time length = argc > 2 ? std::stoull(argv[argc-1]) : 1;
        if (n < 2 || n > 256 || !length || (argc > 2 && argv[argc-1][0] == '-'))
            throw std::invalid_argument("use width in [2,256] and positive length");
        if (grid) {
            majority(n, length);
            return 0;
        }
        std::cout << "period length distinct prefix later whole\n";
        for (Time k = length; ; k *= 2) {
            const Time p = measure(n, k);
            if (argc == 3 || k >= p)
                break;
            if (k > UINT64_MAX/2)
                throw std::overflow_error("next length exceeds 64 bits");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
