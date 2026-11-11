// Bounded all-one prefix experiment. No orbit table or inferred period.
// The literal mode shares the gate kernel but does not use prefix coupling.
#include <climits>
#include <iostream>
#include <string>
#include <vector>

struct Group { int first, last, width; };
struct Event { int first, last; long long time; };

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    long long input_width, cap;
    try {
        std::size_t pos;
        input_width = std::stoll(argv[1], &pos);
        if (pos != std::string(argv[1]).size()) return 2;
        cap = std::stoll(argv[2], &pos);
        if (pos != std::string(argv[2]).size()) return 2;
    } catch (...) { return 2; }
    const std::string mode = argv[3];
    if (input_width < 1 || input_width > 1000000 || cap < 0
        || cap > LLONG_MAX / (input_width + 1)
        || (mode != "coupled" && mode != "literal")) return 2;
    const bool coupled = mode == "coupled";
    const int n = static_cast<int>(input_width);
    std::vector<int> state(n, 1);
    std::vector<Group> groups, next;
    std::vector<Event> events;
    if (coupled) for (int i = 1; i <= n; ++i) groups.push_back({i, i, i});
    int width = n;
    long long ticks = 0, gates = 0, marker_updates = 0;
    while (ticks < cap && width) {
        for (int i = 0; i + 1 < width; ++i) {
            if (state[i] == 1) {
                state[i] = state[i + 1] + 1;
                state[i + 1] = 0;
            } else if (state[i] >= 2) {
                --state[i];
                ++state[i + 1];
            }
        }
        ++ticks;
        gates += width - 1;
        if (coupled) {
            next.clear();
            marker_updates += groups.size();
            for (auto group : groups) {
                group.width -= state[group.width - 1] > 0;
                if (!group.width) {
                    events.push_back({group.first, group.last, ticks});
                } else if (!next.empty() && next.back().width == group.width) {
                    next.back().last = group.last;
                } else {
                    next.push_back(group);
                }
            }
            groups.swap(next);
        }
        if (state[width - 1] == 1) --width;
    }
    std::cout << "{\"input_width\":" << n << ",\"cap\":" << cap
              << ",\"mode\":\"" << mode << "\",\"status\":\""
              << (width ? "step_cap" : "empty") << "\",\"ticks\":" << ticks
              << ",\"gates\":" << gates << ",\"marker_updates\":" << marker_updates
              << ",\"erased\":[";
    for (std::size_t i = 0; i < events.size(); ++i) {
        if (i) std::cout << ',';
        const auto event = events[i];
        std::cout << "{\"first_width\":" << event.first << ",\"last_width\":"
                  << event.last << ",\"time\":" << event.time << '}';
    }
    std::cout << "],\"remaining_groups\":[";
    for (std::size_t i = 0; i < groups.size(); ++i) {
        if (i) std::cout << ',';
        const auto group = groups[i];
        std::cout << "{\"first_width\":" << group.first << ",\"last_width\":"
                  << group.last << ",\"remaining_width\":" << group.width
                  << ",\"erasure_time_lower_bound\":" << ticks + group.width << '}';
    }
    std::cout << "],\"state\":[";
    for (int i = 0; i < width; ++i) {
        if (i) std::cout << ',';
        std::cout << state[i];
    }
    std::cout << "]}\n";
}
