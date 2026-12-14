// Distinct maximal components in sliding windows of packed outputs.
// The root at time zero meets every cut, including on wrapped windows.
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Time = std::uint64_t;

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
        if (argc != 2 && argc != 3)
            throw std::invalid_argument("usage: measure width [length]");
        const int n = std::stoi(argv[1]);
        const Time length = argc == 3 ? std::stoull(argv[2]) : 1;
        if (n < 2 || n > 256 || !length || (argc == 3 && argv[2][0] == '-'))
            throw std::invalid_argument("use width in [2,256] and positive length");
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
