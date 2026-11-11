// Literal physical sweeps for the head-observation audit. No fast-forwarding.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using State = std::vector<int>;
using Count = std::uint64_t;

State root(int width) {
    if (width < 1) throw std::invalid_argument("positive width required");
    State state(width, 0);
    state[0] = width;
    return state;
}

void sweep(State& state, State* branches = nullptr) {
    for (std::size_t i = 0; i + 1 < state.size(); ++i) {
        int a = state[i];
        if (branches) (*branches)[i] = a == 0 ? 0 : a == 1 ? 1 : 2;
        if (a == 1) {
            state[i] = state[i + 1] + 1;
            state[i + 1] = 0;
        } else if (a >= 2) {
            --state[i];
            ++state[i + 1];
        }
    }
}

void array(const State& state) {
    std::cout << '[';
    for (std::size_t i = 0; i < state.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << state[i];
    }
    std::cout << ']';
}

State template_word() {
    State state = root(17), heights;
    int previous = 1;
    Count time = 0;
    do {
        if (previous == 1) heights.push_back(state[0]);
        previous = state[0];
        sweep(state);
        ++time;
    } while (state[0] != 17 && time < 1000);
    if (time != 467 || heights.size() != 112)
        throw std::runtime_error("reference template lap mismatch");
    heights.erase(heights.begin());
    return heights;
}

void export_lap(int width, Count limit, const State& pattern) {
    if (width < 17 || !limit) throw std::invalid_argument("width >=17 and positive limit required");
    State state = root(width), residual;
    int previous = 1;
    Count time = 0, resets = 0;
    bool matches = true, complete = false;
    do {
        if (previous == 1) {
            auto phase = resets % 112;
            if (!phase) residual.push_back(state[0] - 16);
            else matches = matches && state[0] == pattern[phase - 1];
            ++resets;
        }
        previous = state[0];
        sweep(state);
        ++time;
        complete = state[0] == width;
    } while (!complete && time < limit);
    std::cout << "{\"width\":" << width << ",\"status\":\""
              << (complete ? "complete" : "capped") << "\",\"literal_sweeps\":" << time
              << ",\"period\":" << (complete ? std::to_string(time) : "null")
              << ",\"reset_events\":" << resets << ",\"template_matches\":"
              << (matches ? "true" : "false") << ",\"residual\":";
    array(residual);
    std::cout << "}\n";
}

// Export the complete state at each certified 16-zero section visit.
// Normalize the suffix exactly as in decode_canonical, in the forward
// direction. Labels for a further induced section are formed in Python.
void export_states(int width, Count limit) {
    if (width < 18 || !limit) throw std::invalid_argument("width >=18 and positive limit required");
    State state = root(width);
    Count time = 0, visits = 0;
    bool complete = false;
    do {
        if (state[0] >= 17 && std::all_of(state.begin() + 1, state.begin() + 17,
                                       [](int value) { return value == 0; })) {
            State tail(state.begin() + 17, state.end());
            for (int i = 0; i < 15; ++i) sweep(tail);
            State normalized{state[0] - 16};
            normalized.insert(normalized.end(), tail.begin(), tail.end());
            std::cout << "{\"kind\":\"visit\",\"width\":" << width
                      << ",\"time\":" << time << ",\"state\":";
            array(normalized);
            std::cout << "}\n";
            ++visits;
        }
        sweep(state);
        ++time;
        complete = state[0] == width;
    } while (!complete && time < limit);
    std::cout << "{\"kind\":\"lap\",\"width\":" << width
              << ",\"status\":\"" << (complete ? "complete" : "capped")
              << "\",\"literal_sweeps\":" << time
              << ",\"period\":" << (complete ? std::to_string(time) : "null")
              << ",\"visits\":" << visits
              << ",\"normalizing_tail_sweeps\":" << 15 * visits << "}\n";
}

void check_pair(int width, Count first, Count second, Count horizon) {
    State state = root(width), a, b;
    auto end = std::max(first, second);
    for (Count t = 0;; ++t) {
        if (t == first) a = state;
        if (t == second) b = state;
        if (t == end) break;
        sweep(state);
    }
    std::cout << "{\"width\":" << width << ",\"first_state\":";
    array(a);
    std::cout << ",\"second_state\":";
    array(b);
    State ba(width - 1), bb(width - 1);
    Count common = 0;
    std::int64_t branch_difference = -1;
    while (a[0] == b[0] && common < horizon) {
        sweep(a, &ba);
        sweep(b, &bb);
        if (branch_difference < 0 && ba != bb)
            branch_difference = static_cast<std::int64_t>(common);
        ++common;
    }
    std::cout << ",\"reachability_sweeps\":" << end
              << ",\"pair_sweep_evaluations\":" << 2 * common
              << ",\"matching_head_samples\":" << common
              << ",\"separated\":" << (a[0] != b[0] ? "true" : "false")
              << ",\"first_branch_difference_sweep\":" << branch_difference
              << ",\"next_physical_heads\": [" << a[0] << ',' << b[0] << "]}\n";
}

void check_prefix(int clock) {
    if (clock != 939 && clock != 941) throw std::invalid_argument("unknown prefix certificate");
    int width = clock - 918, middle = clock - 469;
    State first(width, 0), second(width, 0), sections{0};
    first[0] = width - 1;
    first[18] = 1;
    second[0] = 19;
    second[18] = 2;
    if (clock == 941) second[19] = second[20] = 1;
    State state = first;
    std::vector<State> trace;
    for (int time = 1; time <= clock; ++time) {
        trace.push_back(state);
        sweep(state);
        if (state.back() != 0) throw std::runtime_error("active prefix boundary");
        if (time == middle && state != second) throw std::runtime_error("wrong section state");
        if ((state == first) != (time == clock)) throw std::runtime_error("wrong primitive period");
        if (state[0] >= 17 && std::all_of(state.begin() + 1, state.begin() + 17,
                                        [](int value) { return value == 0; }))
            sections.push_back(time);
    }
    if (sections != State{0, middle, clock}) throw std::runtime_error("wrong first returns");
    std::cout << "{\"clock\":" << clock << ",\"section_times\":";
    array(sections);
    std::cout << ",\"cycle\":[";
    for (std::size_t i = 0; i < trace.size(); ++i) {
        if (i) std::cout << ',';
        array(trace[i]);
    }
    std::cout << "]}\n";
}

int main(int argc, char** argv) {
    try {
        if (argc == 3 && std::string(argv[1]) == "prefix") {
            check_prefix(std::stoi(argv[2]));
        } else if (argc == 6 && std::string(argv[1]) == "pair") {
            check_pair(std::stoi(argv[2]), std::stoull(argv[3]),
                       std::stoull(argv[4]), std::stoull(argv[5]));
        } else if (argc >= 4 && std::string(argv[1]) == "laps") {
            auto pattern = template_word();
            Count limit = std::stoull(argv[2]);
            for (int i = 3; i < argc; ++i) export_lap(std::stoi(argv[i]), limit, pattern);
        } else if (argc >= 4 && std::string(argv[1]) == "states") {
            Count limit = std::stoull(argv[2]);
            for (int i = 3; i < argc; ++i) export_states(std::stoi(argv[i]), limit);
        } else {
            throw std::invalid_argument("usage: laps|states LIMIT WIDTH... | pair WIDTH TIME1 TIME2 HORIZON | prefix CLOCK");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
