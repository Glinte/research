"""Actual Catalan completions encoding independent future ECO decisions.

At retained mass m and deleted mass k, r=min(k,m-2) arbitrary bits are
read out by r ordinary physical sweeps. The initial retained state and
physical head are identical for every bit word. A packed implementation
shows that the information bound is not a general time lower bound.
"""

from dataclasses import dataclass


def hidden_bits(retained, removed):
    if (type(retained) is not int or type(removed) is not int or
            retained < 3 or removed < 1):
        raise ValueError("integer retained>=3 and removed>=1 required")
    return min(removed, retained - 2)


def composition(bits):
    """A one starts a new part; a zero extends the current part."""
    result = [1]
    for bit in bits:
        if type(bit) is not int or bit not in (0, 1):
            raise ValueError("bits must be integer zeros or ones")
        if bit:
            result.append(1)
        else:
            result[-1] += 1
    return tuple(result)


def separators(parts):
    if not parts or any(type(part) is not int or part < 1 for part in parts):
        raise ValueError("positive integer composition required")
    bits = []
    for index, part in enumerate(parts):
        if index:
            bits.append(1)
        bits.extend([0] * (part - 1))
    return tuple(bits)


@dataclass(frozen=True)
class PackedFibre:
    retained: int
    removed: int
    code: int

    def __post_init__(self):
        length = hidden_bits(self.retained, self.removed)
        if type(self.code) is not int or not 0 <= self.code < 1 << length:
            raise ValueError("code outside the fixed-width bit alphabet")

    @classmethod
    def from_bits(cls, retained, removed, bits):
        bits = tuple(bits)
        composition(bits)  # validate without interpreting truthy non-bits
        if len(bits) != hidden_bits(retained, removed):
            raise ValueError("incorrect number of fibre bits")
        return cls(retained, removed, sum(bit << i for i, bit in enumerate(bits)))

    @property
    def length(self):
        return hidden_bits(self.retained, self.removed)

    @property
    def width(self):
        return self.retained + self.removed

    def control(self, time):
        """The actual next projected choice: zero=P, one=A."""
        if type(time) is not int or not 0 <= time < self.length:
            raise ValueError("control query outside the readout window")
        return (self.code >> time) & 1

    def _time(self, time):
        if type(time) is not int or not 0 <= time <= self.length:
            raise ValueError("time outside the readout window")

    def projected_at(self, time):
        """Exact mass projection, evaluated without any physical sweep."""
        self._time(time)
        parts = composition(self.control(i) for i in range(time))
        return ((self.retained - 1 - time,) + parts +
                (0,) * (self.retained - len(parts) - 1))

    def physical_at(self, time):
        """Exact full state during the positive-head readout regime."""
        self._time(time)
        parts = composition(self.control(i) for i in range(self.length))
        positive = parts + (1,) * (self.removed - self.length)
        return ((self.retained - 1 - time,) + positive + (1,) * time +
                (0,) * (self.width - len(positive) - time - 1))


def profile_bound(retained, removed):
    """Information requirements for a uniform exact profile on this family.

    The randomized bound is a deliberately weaker integer consequence of
    log2(K)>=r*(1-H_2(1/3)). The certificate 3^39<2^62 proves H_2(1/3)<12/13.
    """
    r = hidden_bits(retained, removed)
    assert 3**39 < 2**62
    return {"retained": retained, "removed": removed, "physical_width": retained + removed,
            "readout_steps": r, "distinct_exact_profiles": 1 << r,
            "exact_profile_bits_at_least": r,
            "one_third_error_fixed_length_bits_at_least": r // 13 + 1,
            "scope": "uniform prediction of future projected choices or endpoints, not count-only queries"}
