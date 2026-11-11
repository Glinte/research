"""Charged small-prefix cycle catalogue for deletion-time separation jumps."""

from math import comb

from deletion_code_counter import erase_with_bit
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


class PrefixCycles:
    def __init__(self, max_width):
        self.max_width = max_width
        cap = 2 + sum(comb(2*n, n)//(n+1) for n in range(1, max_width+1))
        classifier = ErasureClassifier(max_states=cap)
        erodible, code_by_state = [], {(): ()}
        for n in range(1, max_width+1):
            for state in states(n):
                core, depth = classifier.classify(state)
                if not core:
                    erodible.append((depth, state))
        code_sweeps = code_gates = code_coordinates = 0
        for _, state in sorted(erodible):
            after, bit = erase_with_bit(state)
            code_sweeps += 1
            code_gates += len(state)-1
            code = ((1,) if bit else ()) + tuple(t+1 for t in code_by_state[after])
            assert len(code) == len(state)
            code_by_state[state] = code
            code_coordinates += len(code)
        self.cycles, self.records = [], {}
        seen, cycle_sweeps, cycle_gates = set(), 0, 0
        for _, state in erodible:
            if state in seen:
                continue
            orbit, bits, current = [], [], state
            while current not in seen:
                seen.add(current)
                orbit.append(current)
                current = sweep(current)
                cycle_sweeps += 1
                cycle_gates += len(state)-1
                bits.append(current[-1])
            assert current == state
            codes = [code_by_state[x] for x in orbit]
            number = len(self.cycles)
            self.cycles.append({"width": len(state), "period": len(orbit),
                                "max_erasure_time": max(c[-1] for c in codes),
                                "terminal_bits": tuple(bits)})
            for phase, code in enumerate(codes):
                assert code not in self.records
                self.records[code] = number, phase
        self.work = {"maximum_prefix_width": max_width,
                     "classifier": classifier.statistics(),
                     "code_extraction_sweeps": code_sweeps,
                     "code_extraction_gates": code_gates,
                     "code_coordinates_written": code_coordinates,
                     "cycle_sweeps": cycle_sweeps, "cycle_gates": cycle_gates,
                     "catalogue_states": len(self.records), "catalogue_cycles": len(self.cycles)}

    def best_jump(self, code):
        """Return a proved whole-period jump, or None; no assumed membership."""
        best = None
        for width in range(1, min(self.max_width, len(code)-1)+1):
            record = self.records.get(code[:width])
            if record is None:
                continue
            number, phase = record
            cycle = self.cycles[number]
            period, horizon = cycle["period"], cycle["max_erasure_time"]
            elapsed = max(0, (code[width]-horizon-1)//period)*period
            if elapsed and (best is None or elapsed > best["elapsed"]):
                best = {"width": width, "elapsed": elapsed,
                        "cycle": number, "phase": phase, "period": period,
                        "horizon": horizon, "terminal_bits": cycle["terminal_bits"]}
        return best
