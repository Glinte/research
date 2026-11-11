"""A canonical invariant restriction and an explicitly orbit-built root codec.

The two-piece root action is small; constructing its rank/unrank data is
still a return-orbit traversal. This module charges that construction and
does not claim subexponential counting.
"""

from bisect import bisect_right

from arithmetic_return_family import exchange, tail_power, work_ledger
from boundary_word_induction import boundary_decode, boundary_encode, Unsupported
from snaperz import catalan_number, sweep
from tower_interval_obstruction import tower_decode


def column_height(parent):
    mode, base = boundary_decode(parent)
    return base[0]+3 if mode == 0 else 2


def column_base(parent, work=None):
    mode, base = boundary_decode(parent)
    if mode == 0:
        return boundary_encode(parent, 0)
    # D(C(w),1) = C(E(C(w))) = C(B(P(w))).
    return boundary_encode(boundary_encode(tail_power(base, 1, work), 0), 1)


def encode(parent, phase, work=None):
    middle = column_base(parent, work)
    if not 0 <= phase <= middle[0]:
        raise ValueError("phase is outside the selected outer column")
    suffix = (0,)+middle[1:]
    if work is not None:
        work["injection_sweeps"] += phase
        work["gate_evaluations"] += phase*max(0, len(suffix)-1)
    for _ in range(phase):
        suffix = sweep((suffix[0]+1,)+suffix[1:])
    return (middle[0]+1-phase,)+suffix


def decode(state):
    if len(state) < 4:
        raise ValueError("the three-coordinate restriction starts at width four")
    middle, phase = tower_decode(state)
    parent, inner_phase = tower_decode(middle)
    mode, _ = boundary_decode(parent)
    if inner_phase != mode:
        raise Unsupported("state is outside the canonical invariant tower union")
    return parent, phase


def parent_step(parent, work=None):
    """T(B(w))=C(E(P^2(w))), T(C(w))=B(P^3(w))."""
    mode, base = boundary_decode(parent)
    if work is not None:
        work["family_steps"] += 1
    if mode == 0:
        return boundary_encode(exchange(tail_power(base, 2, work), work), 1)
    return boundary_encode(tail_power(base, 3, work), 0)


def invariant_size(width):
    if width < 4:
        raise ValueError("width at least four required")
    return catalan_number(width-2)+4*catalan_number(width-3)


class RootCodec:
    """Rank/unrank on one root orbit, backed by the enumerated parent cycle."""
    def __init__(self, width, parents, offsets, work):
        self.width, self.parents, self.offsets = width, parents, offsets
        self.index = {state: i for i, state in enumerate(parents)}
        self.period = offsets[-1]
        self.work = work

    def rank(self, state):
        parent, phase = decode(state)
        if parent not in self.index:
            raise ValueError("state is in the invariant union but outside the root cycle")
        return self.offsets[self.index[parent]]+phase

    def unrank(self, rank, work=None):
        if not 0 <= rank < self.period:
            raise ValueError("rank outside the root orbit")
        index = bisect_right(self.offsets, rank)-1
        return encode(self.parents[index], rank-self.offsets[index], work)

    def count(self):
        access = work_ledger()
        midpoint = self.unrank(self.period//2, access) if self.period % 2 == 0 else None
        epsilon = int(midpoint is not None and midpoint[-1] > 0)
        return {"status": "complete", "width": self.width, "period": self.period,
                "epsilon": epsilon, "pulses": (1+epsilon)*self.period-self.width+1,
                "midpoint": midpoint, "rank_domain_states": self.period,
                "stored_parent_states": len(self.parents), "action_isometry_pieces": 2,
                "construction_work": dict(self.work), "midpoint_work": access,
                "construction_is_orbit_enumeration": True}


def build_root_codec(width, max_parent_states=100000):
    if width < 4 or max_parent_states < 1:
        raise ValueError("width at least four and a positive construction budget required")
    root = parent = (width-2,)+(0,)*(width-3)
    parents, offsets, work = [], [0], work_ledger()
    for _ in range(max_parent_states):
        parents.append(parent)
        offsets.append(offsets[-1]+column_height(parent))
        parent = parent_step(parent, work)
        if parent == root:
            return RootCodec(width, parents, offsets, work)
    return {"status": "parent_state_budget", "width": width,
            "stored_parent_states": len(parents), "elapsed_sweeps": offsets[-1],
            "construction_work": work, "construction_is_orbit_enumeration": True}
