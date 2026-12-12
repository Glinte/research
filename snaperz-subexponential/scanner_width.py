"""Fit the stopped-basin scanner to a prescribed sufficiently large width."""

from dataclasses import dataclass

from frontier_circuit import Circuit
from frontier_six import clock, compile_six
from period_spectrum import counter


PAIR = 193757631
HOLD = 57015
SLACK = 3800000000000


@dataclass(frozen=True)
class Fit:
    circuit: Circuit
    extra_pairs: int
    extra_holds: int

    def clock(self):
        return clock(self.circuit, self.extra_pairs, self.extra_holds)

    def compile(self):
        return compile_six(self.circuit, self.extra_pairs, self.extra_holds)


def fit(circuit, width):
    """Keep the original action on every input. Small slack may also fit."""
    if type(width) is not int or width < 1:
        raise ValueError("positive width required")
    base = clock(circuit).width
    pairs_of_nots = (2*(width-base)) % 3
    if pairs_of_nots:
        circuit = Circuit(circuit.wires, ((0,),)*(2*pairs_of_nots)+circuit.gates)
        base = clock(circuit).width
    # The only common factor of PAIR and HOLD is three.
    gap = width-base
    extra_pairs = (gap//3 * pow(PAIR//3, -1, HOLD//3)) % (HOLD//3)
    extra_holds, r = divmod(gap-extra_pairs*PAIR, HOLD)
    if r:
        raise ArithmeticError("inconsistent scanner residues")
    if extra_holds < 0:
        raise ValueError("insufficient space for this padding construction")
    return Fit(circuit, extra_pairs, extra_holds)


def spectrum_at(width):
    """Return b and a fitted stopped-basin program for multipliers 1 through 2**b."""
    if type(width) is not int or width < 1:
        raise ValueError("positive width required")
    bits = (width-SLACK+418899251208)//995344813118
    if bits < 2:
        raise ValueError("width below the uniform bound")
    return bits, fit(counter(bits), width)
