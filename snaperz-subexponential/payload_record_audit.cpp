// Direct physical pulses. The payload is the last unit of the last nonempty cell.
#include <charconv>
#include <cstdint>
#include <iostream>
#include <limits>
#include <string_view>
#include <vector>

using Clock = std::uint64_t;
using Row = std::vector<unsigned>;

static unsigned pulse(Row& a, unsigned last) {
    unsigned x = a[0];
    for (unsigned i = 0; i < last; ++i) {
        // The payload is still to the right of i. Carry the updated right
        // cell into the next gate, including when a singleton pulls it all.
        unsigned y = a[i+1];
        unsigned next = x == 1 ? 0 : y + (x >= 2);
        a[i] = x + y - next;
        x = next;
    }
    a[last] = x;
    if (!x) return last-1;  // the previous gate pulled the payload
    while (x >= 2 && last+1 < a.size()) {
        unsigned pushed = x >= 3 ? 2 : 1;
        a[last] = x-pushed;
        a[++last] = x = pushed;
    }
    return last;
}

template<class T>
static bool number(std::string_view s, T& value) {
    auto end = s.data()+s.size();
    auto r = std::from_chars(s.data(), end, value);
    return r.ec == std::errc{} && r.ptr == end;
}

static void report(Clock t, const Row& a, unsigned last) {
    std::cout << "{\"pulses\":" << t << ",\"last\":" << last << ",\"cells\":[";
    for (unsigned i = 0; i < a.size(); ++i)
        std::cout << (i ? "," : "") << a[i];
    std::cout << "]}" << std::endl;
}

int main(int argc, char** argv) {
    unsigned n;
    Clock limit, sample = 0;
    if ((argc != 3 && argc != 4) || !number(argv[1], n) || !n ||
        n == std::numeric_limits<unsigned>::max() || !number(argv[2], limit) ||
        (argc == 4 && (!number(argv[3], sample) || sample > limit))) {
        std::cerr << "usage: payload_record_audit length max_pulses [sample_pulse]\n";
        return 2;
    }
    Row a(n+1, 1);
    unsigned last = n;
    Clock t = 0;
    while (last && t < limit) {
        last = pulse(a, last);
        ++t;
        if (t == sample && last && t < limit) report(t, a, last);
    }
    report(t, a, last);
    return last ? 1 : 0;
}
