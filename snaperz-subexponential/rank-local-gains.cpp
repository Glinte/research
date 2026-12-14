// Verify the synchronization and measure Z in rank-local-gains.md.
#define RANK_AMBIGUITY_LIBRARY
#include "rank-ambiguity.cpp"

void require(bool ok) {
    if (!ok) throw std::logic_error("inconsistent local transfer data");
}

// Run positions coincide with those of read(), including a cyclic first gap.
void restrict_to_starts(const std::vector<Tick>& ticks, int j, Runs& w) {
    int r = w.names.size(), p = ticks.size();
    List gain(r), q(r), d(r), y(r), z(r), t(r), lhs(r), x(r);
    const Bits a = Bits(1) << (j-1), b = a << 1, c = b << 1;
    int start = p;
    while (!(ticks[start-1].mask & b)) --start;
    int record = 0, first = p, final_gain = -p, last = -p, length = 0;
    for (int i = start-p; i < start; ++i) {
        Bits mask = ticks[i < 0 ? i+p : i].mask;
        if (!(mask & b)) {
            if (mask & a) last = i;
            if (mask & c) {
                first = std::min(first,i);
                final_gain = i;
            }
            continue;
        }
        ++length;
        if (mask & c) continue;
        int h = i-length+1;
        // J comes from (A,B). On gains we can also read it from (B,C).
        bool unit = h-last == 2;
        gain[record] = first < h;
        q[record] = length > 1 && !unit;
        d[record] = gain[record] && length > 1 && h-first+1 != 2;
        if (gain[record]) require(unit == (h-first+1 == 2));
        // The two backward recurrences of rank-local-pairs.md have
        // access to the outgoing bit at an interval's right boundary.
        int distance = last == -p ? 0 : h-last-1;
        int incoming = w.eta[record ? record-1 : r-1];
        int outgoing = w.eta[record];
        int from_d = gain[record] ? final_gain-first+3-distance-outgoing
                                  : int(length > 1 && distance != 1);
        int from_v = w.reflected[record]+(gain[record] ? 0 : outgoing-int(length == 1));
        require(from_d == incoming && from_v == incoming);
        ++record;
        first = p;
        last = -p;
        length = 0;
    }
    require(record == r);
    for (int i = 0; i < r; ++i) {
        int prev = i ? i-1 : r-1;
        require(gain[i] == gain[r-1-i]);
        y[i] = gain[i]*w.reflected[i];
        z[i] = (1-gain[prev])*y[i];
        t[i] = w.reflected[r-1-i];
        x[i] = q[i]-d[i];
        require(x[i] == (1-gain[i])*w.eta[prev]);
    }
    for (int i = 0; i < r; ++i) {
        int next = (i+1)%r;
        lhs[i] = w.reflected[i]-y[i]+y[next];
        require(lhs[i] == t[i]-d[i]+d[next]+q[i]-q[next]);
        require(t[i] == lhs[i]-x[i]+x[next]);
        require(w.eta[i] == x[next]+z[next]+gain[i]*gain[next]*t[i]);
    }
    w.reflected.swap(z);
}

int main(int argc, char** argv) {
    bool check = false, filter = true;
    std::cout << "width period peak site k start last_k\n";
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--check") {
            check = true;
            continue;
        }
        if (std::string(argv[i]) == "--all") {
            filter = false;
            continue;
        }
        int n = std::stoi(argv[i]);
        auto ticks = lap(n);
        Score s;
        for (int j = 1; j < n-1; ++j) {
            Runs w = read(ticks,j);
            restrict_to_starts(ticks,j,w);
            measure(w,j,s,check,filter);
        }
        std::cout << n << ' ' << ticks.size() << ' ' << s.peak << ' ' << s.site
                  << ' ' << s.scale << ' ' << s.first << ' ' << s.largest << std::endl;
    }
}
