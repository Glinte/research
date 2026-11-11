import pytest
from unittest.mock import patch
from dd.autoref import BDD

from aggregate import AggregateCounter, exact_cardinality
from snaperz import reference_count, states, sweep


@pytest.mark.parametrize("n", range(1, 8))
@pytest.mark.parametrize("order", ["coordinate", "reverse", "bitplane"])
def test_aggregate_counter(n, order):
    counter = AggregateCounter(n, order)
    assert counter.count() == reference_count(n)
    root = counter.root
    orbit = {root}
    x = sweep(root)
    while x != root:
        orbit.add(x)
        x = sweep(x)
    represented = {x for x in states(n) if counter.evaluate(counter.hits[-1], x)}
    assert represented == orbit
    substitution = dict(zip(counter.flat_names, counter.powers[0]))
    assert counter.bdd.let(substitution, counter.hits[-1]) == counter.hits[-1]
    assert counter.terminal_one_states == sum(x[-1] for x in orbit)


def test_static_readout_never_queries_a_powered_midpoint():
    counter = AggregateCounter(6)
    with patch.object(counter, 'jump', side_effect=AssertionError('midpoint access forbidden')):
        assert counter.count() == reference_count(6)


def test_integer_count_with_complemented_edges_and_skipped_variables():
    bdd = BDD()
    bdd.declare(*(f"x{i}" for i in range(80)))
    f = bdd.var("x5") | bdd.var("x70")
    assert exact_cardinality(bdd, f, 80) == 3 * 2**78
    assert exact_cardinality(bdd, ~f, 80) == 2**78
    assert exact_cardinality(bdd, bdd.true, 80) == 2**80
    assert exact_cardinality(bdd, bdd.false, 80) == 0
