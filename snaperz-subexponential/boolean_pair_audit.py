"""Reproduce finite Boolean certificates and audit their all-width lift."""

import argparse
import hashlib
import json
from pathlib import Path

from boolean_pair_obstruction import (
    finite_erodible_certificate, finite_erodible_parity_certificate,
    lift_changes, verify_base, verify_lift,
)
from scalar_counter import _advance


def streamed_control(width, cap=1000000):
    removed, added = map(set, lift_changes(width))
    root = (width,)+(0,)*(width-1)
    current = list(root)
    seen_removed, seen_added, terminal = set(), set(), 0
    for period in range(1, cap+1):
        state = tuple(current)
        if state in removed:
            seen_removed.add(state)
        if state in added:
            seen_added.add(state)
        terminal += current[-1]
        _advance(current)
        if tuple(current) == root:
            break
    else:
        raise TimeoutError('complete-cycle audit reached its sweep cap')
    if seen_removed != removed or seen_added:
        raise ValueError('canonical membership assumptions failed')
    false_terminal = terminal-sum(x[-1] for x in removed)+sum(x[-1] for x in added)
    return {'width': width, 'true_period': period, 'false_count': period-178,
            'true_terminal_count': terminal, 'false_terminal_count': false_terminal,
            'true_epsilon': terminal % 2, 'false_epsilon': false_terminal % 2,
            'removed_canonical_states': len(seen_removed),
            'added_canonical_states': len(seen_added),
            'literal_root_sweeps': period, 'literal_root_gates': period*(width-1),
            'stored_root_cycle': False}


def audit():
    sources = ['boolean_pair_obstruction.py', 'boolean_pair_audit.py',
               'pair_marginal_obstruction.py', 'snaperz.py',
               'eroding_prefix.py', 'sixteen_section.py', 'scalar_counter.py']
    directory = Path(__file__).resolve().parent
    return {
        'finite_erodible_certificate': finite_erodible_certificate(),
        'finite_erodible_parity_certificate': finite_erodible_parity_certificate(),
        'base_certificate': verify_base(),
        'lift_replays': [verify_lift(n) for n in
                        (16, 17, 18, 32, 33, 34, 48, 49, 50, 64, 65, 66,
                         128, 129, 130, 1024, 1025, 1026)],
        'complete_root_controls': [streamed_control(n) for n in (32, 50)],
        'scope': [
            'infinite family: Boolean sets on the full Catalan domain',
            'infinite family includes nonerodible added states',
            'erodible Boolean counterexample proved only at width fourteen',
            'Boolean occupations restricted to the canonical orbit remain open',
            'no period-growth assumption or optimizer output used in proof',
        ],
        'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                          for name in sources},
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2)+'\n')
