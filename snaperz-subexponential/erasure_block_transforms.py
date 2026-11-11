"""Finite certificates for two all-width periodic erasure transformations.

Construction pays for every supplied time step. These are fixed-time
identities, not an uncharged power compiler or a general erasure counter.
"""

from dataclasses import dataclass

from binary_sweep_transducer import (TRANSITIONS, cascade_feed, decode_composition,
                                    encode_catalan, is_dyck)
from scalar_counter import _advance
from snaperz import sweep


BLOCKS = (
    (1, 2, 0),
    (4, 0, 0, 2, 0, 0),
    (5, 0, 0, 1, 0, 1, 1, 0, 1, 2, 1, 0),
    (8, 0, 0, 1, 1, 1, 0, 0, 2, 0, 0, 0, 0, 2, 1, 4, 0, 0, 0, 0, 2, 2, 0, 0),
)
PAIR_CLOCKS = (6, 16, 59)
TAIL_TIME = 9907
TAIL_PREFIX = (9, 0, 0, 1, 1, 1, 0, 0, 2, 0, 0, 0, 0, 1, 2, 0,
               1, 3, 0, 1, 2, 0, 1, 1, 0, 1, 2, 1, 0, 2, 0, 0, 2, 2, 0, 0)
TAIL_BLOCK = (1, 3, 0, 1, 1, 0, 3, 0, 1, 1, 5, 0, 1, 1, 0, 0, 0, 2, 0, 0, 2, 2, 0, 0)


def catalan(block):
    block = tuple(block)
    surplus = 0
    for value in block:
        if type(value) is not int or value < 0:
            raise ValueError('nonnegative integer coordinates required')
        surplus += value - 1
        if surplus < 0:
            raise ValueError('Catalan prefix condition failed')
    if not block or surplus:
        raise ValueError('nonempty Catalan block required')
    return block


def charge(work, name, amount=1):
    work[name] = work.get(name, 0) + amount


class TransformLimit(Exception):
    """Construction cap exhausted; no identity or impossibility follows."""


class PairBoundary(Exception):
    """The sufficient condition for independent doubled blocks fails."""

    def __init__(self, elapsed, pair, single):
        super().__init__(f'the doubled block emits at step {elapsed}')
        self.elapsed, self.pair, self.single = elapsed, tuple(pair), tuple(single)


@dataclass(frozen=True)
class PairCertificate:
    block: tuple
    clock: int
    next_block: tuple


def certify_pair(block, max_sweeps=100000, work=None):
    """Certify G^h(D^(2q+r))=E^q, all q>=0 and r in {0,1}."""
    block = catalan(block)
    if type(max_sweeps) is not int or max_sweeps < 0:
        raise ValueError('nonnegative integer sweep cap required')
    if work is None:
        work = {}
    single, pair = list(block), list(block * 2)
    for elapsed in range(1, max_sweeps + 1):
        for name, current in (('single', single), ('pair', pair)):
            charge(work, name + '_sweeps')
            charge(work, name + '_gates', len(current) - 1)
            _advance(current)
        if single[-1]:
            single.pop()
        if pair[-1]:
            raise PairBoundary(elapsed, pair, single)
        if not single:
            return PairCertificate(block, elapsed, tuple(pair))
    raise TransformLimit('pair construction reached its sweep cap')


def verify_pair(certificate, max_sweeps=100000, work=None):
    """Independent tuple-gate replay, including the first-empty clock."""
    block = catalan(certificate.block)
    if type(certificate.clock) is not int or not 1 <= certificate.clock <= max_sweeps:
        raise ValueError('certificate time outside verification cap')
    if work is None:
        work = {}
    single, pair = block, block * 2
    for elapsed in range(1, certificate.clock + 1):
        if not single:
            raise ValueError('the claimed erasure time is not the first')
        charge(work, 'sweeps', 2)
        charge(work, 'gates', len(single) + len(pair) - 2)
        single, pair = sweep(single), sweep(pair)
        if single[-1]:
            single = single[:-1]
        if pair[-1]:
            raise ValueError('the doubled block emits before the claimed checkpoint')
    if single or pair != certificate.next_block:
        raise ValueError('incorrect single clock or doubled endpoint')
    return True


@dataclass(frozen=True)
class TailCertificate:
    block: tuple
    time: int
    emissions: tuple
    loop_configuration: tuple
    prefix: tuple
    tail: tuple


def tail_data(block, time, emissions, before, after):
    """The sufficient conditions for a unary loop from copy two to three."""
    if (before != after or '0' in emissions[0]
            or not is_dyck(emissions[0] + emissions[1])
            or not is_dyck(emissions[2]) or not emissions[2]):
        raise ValueError('the two-copy prefix/one-copy tail conditions fail')
    prefix = decode_composition(emissions[0] + emissions[1])[:-1]
    tail = decode_composition(emissions[2])[:-1]
    return TailCertificate(block, time, tuple(emissions), before, prefix, tail)


def certify_tail(block, time, max_work=10000000, work=None):
    """Certify G^time(D^q)=X||Y^(q-2) for every q>=2, and empty for q=1.

    A three-letter unary walk is checked, including the ENTIRE cascade
    configuration. Coinciding occupancy endpoints alone would not suffice.
    """
    block = catalan(block)
    if type(time) is not int or time < 0:
        raise ValueError('nonnegative integer time required')
    if type(max_work) is not int or max_work < 0:
        raise ValueError('nonnegative integer work cap required')
    if time > max_work:
        raise TransformLimit('cascade configuration exceeds work cap')
    if work is None:
        work = {}
    used = 0

    def spend(name):
        nonlocal used
        if used == max_work:
            raise TransformLimit('tail construction reached its work cap')
        used += 1
        charge(work, name)

    configuration, emissions, at_two = ('N',) * time, [], None
    for copy in range(1, 4):
        word, result = encode_catalan(block), []
        for state in configuration:
            spend('layer_dispatches')
            output = []
            for bit in word:
                spend('binary_transitions')
                emitted, state = TRANSITIONS[state][bit]
                output.append(emitted)
            result.append(state)
            word = ''.join(output)
        configuration = tuple(result)
        emissions.append(word)
        if copy == 2:
            at_two = configuration
    return tail_data(block, time, emissions, at_two, configuration)


def verify_tail(certificate, max_time=100000, work=None):
    block = catalan(certificate.block)
    time = certificate.time
    if type(time) is not int or not 0 <= time <= max_time:
        raise ValueError('certificate time outside verification cap')
    if work is None:
        work = {}
    configuration, emissions, at_two = ('N',) * time, [], None
    for copy in range(1, 4):
        configuration, output = cascade_feed(configuration, encode_catalan(block))
        emissions.append(output)
        if copy == 2:
            at_two = configuration
    charge(work, 'layer_dispatches', 3 * time)
    # All layers began at N and have nonnegative cumulative output lag.
    charge(work, 'binary_transition_upper_bound', 6 * time * len(block))
    actual = tail_data(block, time, emissions, at_two, configuration)
    if actual != certificate:
        raise ValueError('incorrect emission, configuration, or decoded endpoint')
    return True
