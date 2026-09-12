import pytest

from event_audit import balanced_root_word, gate
from execution_certificate import ReturnObserver, verify_return
from execution_word import ExecutionGrammar
from snaperz import reference_count, states


def scalar_return(n):
    """Reference construction used only in tests."""
    grammar = ExecutionGrammar(n)
    if n == 1:
        return grammar, grammar.empty
    root = (n,) + (0,) * (n - 1)
    x, events = root, []
    while True:
        for i in range(n - 1):
            x, event = gate(x, i)
            events.append(event[:2])
        if x == root:
            return grammar, grammar.word(events)


@pytest.mark.parametrize("n", range(2, 7))
def test_observer_on_catalan_states_and_arbitrary_gate_orders(n):
    for state in states(n):
        x = state
        events, marked = [], []
        order = tuple(range(n - 1)) + tuple(reversed(range(n - 1)))
        for i in order * 3:
            x, event = gate(x, i)
            events.append(event[:2])
            if event == (0, "reset", n - 1):
                marked.append(len(events))
                assert x == (n,) + (0,) * (n - 1)
        grammar = ExecutionGrammar(n)
        node = grammar.word(events)
        observer = ReturnObserver(grammar)
        assert observer.count(node, state) == len(marked)
        if marked:
            assert observer.first_marker(node, state) == marked[0]
        else:
            with pytest.raises(ValueError, match="no marked return"):
                observer.first_marker(node, state)


@pytest.mark.parametrize("n", range(1, 15))
def test_exact_counts_and_multiple_returns(n):
    grammar, node = scalar_return(n)
    expected = reference_count(n)
    for exponent in (1, 2, 17, 2**256 + 1):
        repeated = grammar.power(node, exponent)
        result = verify_return(grammar, repeated)
        assert {key: result[key] for key in expected} == expected
        if n > 1:
            assert result["root_returns"] == exponent
            assert result["supplied_sweeps"] == expected["period"] * exponent


def test_verifier_does_not_call_scalar_dynamics(monkeypatch):
    grammar, node = scalar_return(10)
    expected = reference_count(10)

    def forbidden(*args, **kwargs):
        raise AssertionError("scalar dynamics must not be called by the verifier")

    monkeypatch.setattr("snaperz.sweep", forbidden)
    monkeypatch.setattr("snaperz.states", forbidden)
    monkeypatch.setattr("snaperz.reference_count", forbidden)
    monkeypatch.setattr("event_audit.gate", forbidden)
    result = verify_return(grammar, grammar.power(node, 2**512))
    assert {key: result[key] for key in expected} == expected


def test_rejects_legal_but_wrong_schedule_return():
    n = 4
    x = (n,) + (0,) * (n - 1)
    events = []
    for i in balanced_root_word(n):
        x, event = gate(x, i)
        events.append(event[:2])
    grammar = ExecutionGrammar(n)
    with pytest.raises(ValueError, match="canonical sweeps"):
        verify_return(grammar, grammar.word(events))


def test_invalid_return_and_guards():
    grammar = ExecutionGrammar(2)
    with pytest.raises(ValueError, match="positive complete"):
        verify_return(grammar, grammar.empty)
    with pytest.raises(ValueError, match="does not return"):
        verify_return(grammar, grammar.event(0, "forward"))
    with pytest.raises(ValueError, match="guard"):
        verify_return(grammar, grammar.event(0, "reset"))
    grammar = ExecutionGrammar(3)
    with pytest.raises(ValueError, match="canonical sweeps"):
        verify_return(grammar, grammar.event(0, "forward"))


def test_period_hint_is_not_trusted():
    grammar, node = scalar_return(8)
    data = grammar.to_dict(node)
    data["period"] = 123456789
    loaded, root = ExecutionGrammar.from_dict(data)
    assert verify_return(loaded, root)["period"] == reference_count(8)["period"]
