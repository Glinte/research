from itertools import product

import pytest

from execution_word import ExecutionGrammar, compose, event_summary, identity
from event_audit import balanced_root_word, gate
from snaperz import states


def scalar_word(n, state, events):
    state = tuple(state)
    for i, branch in events:
        state, event = gate(state, i)
        if event[1] != branch or any(x < 0 or x > n for x in state):
            return None
    return state


@pytest.mark.parametrize("n", (2, 3))
def test_all_short_words_on_entire_bounded_domain(n):
    alphabet = list(product(range(n - 1), ("zero", "forward", "reset")))
    for events in product(alphabet, repeat=3):
        grammar = ExecutionGrammar(n)
        node = grammar.word(events)
        summary = grammar.summary(node)
        for state in product(range(n + 1), repeat=n):
            expected = scalar_word(n, state, events)
            assert summary.accepts(state) == (expected is not None)
            if expected is not None:
                assert summary.apply(state) == expected


@pytest.mark.parametrize("n", range(2, 7))
def test_catalan_prefixes_and_schedule(n):
    for state in states(n):
        x = state
        events, trace = [], [x]
        for _ in range(3):
            for i in range(n - 1):
                x, event = gate(x, i)
                events.append(event[:2])
                trace.append(x)
        grammar = ExecutionGrammar(n)
        node = grammar.word(events)
        summary = grammar.summary(node)
        assert summary.scheduled and summary.first_gate == 0
        assert summary.apply(state) == x
        for t, expected in enumerate(trace):
            assert grammar.prefix(node, t).apply(state) == expected


def test_guards_are_pulled_back_through_translations_and_swaps():
    forward = event_summary(3, 0, "forward")
    reset = event_summary(3, 1, "reset")
    assert not compose(forward, reset).accepts((2, 1, 0))
    assert compose(reset, forward).accepts((2, 1, 0))
    swapped = compose(event_summary(3, 0, "reset"), reset)
    assert not swapped.accepts((1, 2, 0))


def test_reordered_legal_return_is_rejected_by_schedule():
    n = 5
    x = (n,) + (0,) * (n - 1)
    events = []
    for i in balanced_root_word(n):
        x, event = gate(x, i)
        events.append(event[:2])
    grammar = ExecutionGrammar(n)
    summary = grammar.summary(grammar.word(events))
    root = (n,) + (0,) * (n - 1)
    assert summary.apply(root) == root
    assert not summary.scheduled


def test_astronomical_word_and_deep_prefix_without_expansion():
    grammar = ExecutionGrammar(2)
    node = grammar.power(grammar.event(0, "zero"), 2**2048)
    summary = grammar.summary(node)
    assert summary.length == 2**2048
    assert len(grammar.rules) == 2050
    assert grammar.prefix(node, 2**2047 + 17).apply((0, 2)) == (0, 2)
    assert grammar.power(node, 0) == grammar.empty


def test_json_roundtrip_and_duplicate_rules():
    data = {"version": 1, "length": 2, "root": 3,
            "rules": [["event", 0, "zero"], ["event", 0, "zero"],
                      ["concat", 0, 1], ["concat", 2, 0]]}
    grammar, node = ExecutionGrammar.from_dict(data)
    rebuilt, other = ExecutionGrammar.from_dict(grammar.to_dict(node))
    assert rebuilt.summary(other) == grammar.summary(node)
    assert grammar.summary(node).length == 3


@pytest.mark.parametrize("rule", [["concat", 0, 0], ["concat", -1, 0],
                                  ["event", True, "zero"], ["event", 3, "zero"],
                                  ["event", 0, "unknown"], []])
def test_invalid_rules(rule):
    with pytest.raises(ValueError):
        ExecutionGrammar.from_dict({"version": 1, "length": 3,
                                    "rules": [rule], "root": 0})


def test_invalid_inputs():
    with pytest.raises(ValueError):
        identity(True)
    grammar = ExecutionGrammar(1)
    assert grammar.summary(grammar.empty).apply((1,)) == (1,)
    with pytest.raises(ValueError):
        grammar.event(0, "reset")
    with pytest.raises(ValueError):
        grammar.prefix(grammar.empty, 1)
    with pytest.raises(ValueError):
        grammar.summary(grammar.empty).apply((True,))
    with pytest.raises(ValueError):
        compose(identity(2), identity(3))
