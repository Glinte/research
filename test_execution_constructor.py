import pytest

from execution_certificate import verify_return
from execution_constructor import WordConstructor
from execution_word import ExecutionGrammar
from snaperz import reference_count


@pytest.mark.parametrize("n", range(1, 19))
def test_construction_from_length(n):
    expected = reference_count(n)
    constructor = WordConstructor(n)
    result = constructor.run()
    assert result["status"] == "verified"
    assert {key: result[key] for key in expected} == expected
    grammar, node = ExecutionGrammar.from_dict(constructor.certificate)
    assert verify_return(grammar, node)["period"] == expected["period"]
    assert result["constructed_rules"] >= result["grammar_rules"]


def test_guarded_reuse_on_distinct_states(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("no imported reference dynamics in the constructor")

    monkeypatch.setattr("snaperz.sweep", forbidden)
    monkeypatch.setattr("snaperz.states", forbidden)
    monkeypatch.setattr("snaperz.reference_count", forbidden)
    monkeypatch.setattr("event_audit.gate", forbidden)
    result = WordConstructor(12).run()
    assert result["status"] == "verified"
    assert result["period"] == 34
    assert result["different_state_hits"] > 0
    # This compiler still performs its own literal sweeps on cache misses.
    assert result["literal_gate_steps"] == result["literal_sweeps"] * 11


@pytest.mark.parametrize("limits,status", [
    ({"max_rules": 1}, "rule_limit"),
    ({"max_build_calls": 1}, "build_limit"),
    ({"max_guard_checks": 1}, "guard_limit"),
    ({"max_table_entries": 1}, "table_limit"),
    ({"timeout": 1e-12}, "time_limit"),
])
def test_resource_limits_do_not_claim_a_result(limits, status):
    constructor = WordConstructor(12, **limits)
    result = constructor.run()
    assert result["status"] == status
    assert constructor.certificate is None


def test_prefix_rule_construction_and_compaction():
    grammar = ExecutionGrammar(2)
    first = grammar.event(0, "forward")
    second = grammar.event(0, "reset")
    cycle = grammar.concat(first, second)
    node = grammar.power(cycle, 2**200)
    prefix = grammar.prefix_node(node, 2)
    compact, other = grammar.compact(prefix)
    assert len(compact) == 4
    assert verify_return(compact, other)["period"] == 2
    for length in (0, 1, 2, 3, 2**201 - 1):
        cut = grammar.prefix_node(node, length)
        assert grammar.summary(cut) == grammar.prefix(node, length)


@pytest.mark.parametrize("limits", [{"max_rules": 0}, {"max_build_calls": True},
                                    {"timeout": -1}])
def test_invalid_limits(limits):
    with pytest.raises(ValueError):
        WordConstructor(4, **limits)


@pytest.mark.parametrize("n", [*range(1, 19), 20])
def test_indexed_lookup_preserves_construction_and_certificates(n):
    linear = WordConstructor(n, lookup="linear")
    indexed = WordConstructor(n, lookup="indexed")
    first, second = linear.run(), indexed.run()
    assert first["status"] == second["status"] == "verified"
    assert linear.certificate == indexed.certificate
    for key in ("period", "epsilon", "pulses", "literal_sweeps", "build_calls",
                "cache_hits", "hits_by_level", "different_hits_by_level",
                "constructed_rules", "different_reused_sweeps"):
        assert first[key] == second[key]
    assert second["guard_checks"] == second["cache_hits"]
    assert second["guard_checks"] <= first["guard_checks"]
    if n >= 3:
        assert second["max_different_reuse_sweeps"] < 2 * n - 3
    assert second["index_coordinate_probes"] <= n * second["index_queries"]


@pytest.mark.parametrize("limits,status", [
    ({"max_rules": 1}, "rule_limit"),
    ({"max_guard_checks": 1}, "guard_limit"),
    ({"max_table_entries": 1}, "table_limit"),
    ({"max_build_calls": 1}, "build_limit"),
])
def test_indexed_constructor_obeys_limits(limits, status):
    constructor = WordConstructor(12, lookup="indexed", **limits)
    result = constructor.run()
    assert result["status"] == status
    assert constructor.certificate is None
