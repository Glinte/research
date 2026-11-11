"""Bounded static-inventory census; no faster orbit constructor is claimed."""

from collections import Counter
import hashlib
import json
from math import comb
from pathlib import Path

from scalar_counter import _advance
from snaperz import states
from spatial_inventory import (canonical_census, inventory, inventory_counts,
                               packed_inventory, realize)


WIDTHS = (8, 12, 16, 17, 21, 24, 28, 31, 35, 40, 50, 69)


def separate_inventory(state):
    positions = [i for i, value in enumerate(state) if value]
    counts = Counter((state[i], j-i)
                     for i, j in zip(positions, positions[1:]+[len(state)]))
    return tuple((a, length, count)
                 for (a, length), count in sorted(counts.items()))


def complete_domain_controls(counts):
    records = []
    for n in range(11):
        catalog = set(states(n))
        keys = Counter()
        for x in catalog:
            key = inventory(x)
            assert key == separate_inventory(x)
            keys[key] += 1
        assert len(keys) == counts[n]
        assert len({packed_inventory(key) for key in keys}) == len(keys)
        for key in keys:
            witness = realize(key)
            assert witness in catalog and inventory(witness) == key
        records.append(dict(width=n, catalan_states=len(catalog),
                            inventory_classes=len(keys),
                            largest_full_domain_fibre=max(keys.values())))
    return records


def independent_root_control(record):
    n = record['width']
    state = [n]+[0]*(n-1)
    visits = 0
    witness = record['last_new_maximum']
    for phase in range(record['period']):
        if phase == witness['phase']:
            assert tuple(state) == tuple(witness['state'])
            assert separate_inventory(state) == tuple(witness['inventory'])
        visits += state[-1]
        _advance(state)
        assert (state[0] == n) == (phase+1 == record['period'])
    assert visits == record['terminal_visits']
    return dict(sweeps=record['period'], gates=record['period']*(n-1),
                terminal_visits=visits, first_root_return_checked=True,
                maximum_witness_phase_checked=True)


def audit():
    here = Path(__file__).resolve().parent
    universe = inventory_counts(max(WIDTHS))
    controls = complete_domain_controls(universe['counts'])
    records = []
    for width in WIDTHS:
        record = canonical_census(width, 2_000_000)
        assert record['complete'], width
        record['all_catalan_inventories'] = universe['counts'][width]
        record['independent_validation'] = independent_root_control(record)
        records.append(record)
    capped = canonical_census(35, 100)
    assert not capped['complete'] and not capped['maximum_is_certified']

    # These are all-domain arrangement families, not canonical certificates.
    rearrangements = []
    for k in (1, 2, 4, 8, 16, 32):
        key = ((2, 2, k), (3, 3, k))
        assert inventory(realize(key)) == key
        rearrangements.append(dict(width=5*k, inventory=key,
                                   distinct_catalan_arrangements=comb(2*k, k),
                                   canonical_membership_claimed=False))

    sources = ('spatial_inventory.py', 'spatial_inventory_audit.py',
               'test_spatial_inventory.py', 'snaperz.py', 'scalar_counter.py')
    return dict(
        inventory_universe=universe, complete_domain_controls=controls,
        canonical_censuses=records, capped_control=capped,
        balanced_rearrangement_controls=rearrangements,
        fresh_work=dict(
            census_sweeps=sum(r['work']['sweeps'] for r in records)+100,
            census_gates=sum(r['work']['gates'] for r in records)+3400,
            independent_sweeps=sum(r['independent_validation']['sweeps'] for r in records),
            independent_gates=sum(r['independent_validation']['gates'] for r in records),
            catalogue_states=sum(r['catalan_states'] for r in controls),
            inventory_realizations=sum(r['inventory_classes'] for r in controls),
            coefficient_additions=universe['coefficient_additions']),
        preliminary_exploration=dict(
            same_twelve_canonical_orbits_traversed_once_before_this_audit=True,
            sweeps=sum(r['period'] for r in records),
            gates=sum(r['period']*(r['width']-1) for r in records),
            sampled_spatial_copy_parsing_used_for_discovery_only=True,
            discovery_feature_operations_not_in_fresh_work=True),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                       for name in sources},
        limitations=[
            'The census constructs the full canonical orbit one sweep at a time.',
            'I_n counts all inventories, not inventories visited by the root.',
            'Small observed fibres do not prove any bound at untested widths.',
            'No probability distribution on inventories is assumed.',
            'Packed-key bytes exclude dictionary, integer, and other allocation overhead.',
            'No exact long-block transformation or subexponential canonical algorithm follows.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
