"""Deterministic canonical-lap certificates with local modular decision programs.

Construction is separate. The reference builder pays for a complete literal lap.
Only single-residue congruences and ordinary time cut points are supported.
"""

from dataclasses import dataclass
from math import lcm

from coordinate_lap_certificates import explicit_cycle
from flow_grammar_obstruction import sweep_with_trace
from modular_pulse_filters import Pulse, PulsePartition, partition_pulses
from snaperz import catalan_number


class ProgramBudget(Exception):
    pass


class InvalidCertificate(Exception):
    def __init__(self, reason, **details):
        self.result = {"status": "rejected", "reason": reason, **details}


@dataclass(frozen=True)
class TimeNode:
    kind: str
    arguments: tuple


class TimeProgram:
    def __init__(self, max_nodes=1000000):
        self.nodes, self.intern, self.max_nodes = [], {}, max_nodes

    def _add(self, kind, arguments):
        key = (kind, tuple(arguments))
        if key not in self.intern:
            if len(self.nodes) >= self.max_nodes:
                raise ProgramBudget("program_node_budget")
            self.intern[key] = len(self.nodes)
            self.nodes.append(TimeNode(*key))
        return self.intern[key]

    def value(self, value):
        if type(value) is not int or value < 0:
            raise ValueError("nonnegative integer leaf required")
        return self._add("value", (value,))

    def cut(self, threshold, before, after):
        if type(threshold) is not int:
            raise ValueError("integer time cut required")
        return before if before == after else self._add("cut", (threshold, before, after))

    def pulse(self, modulus, residue, when_true, when_false):
        pulse = Pulse(modulus, residue)
        if when_true == when_false or modulus == 1:
            return when_true
        return self._add("pulse", (pulse.modulus, pulse.residue, when_true, when_false))

    def at(self, root, time):
        while True:
            node = self.nodes[root]
            if node.kind == "value":
                return node.arguments[0]
            if node.kind == "cut":
                threshold, yes, no = node.arguments
                root = yes if time < threshold else no
            else:
                modulus, residue, yes, no = node.arguments
                root = yes if time % modulus == residue else no


@dataclass(frozen=True)
class ModularLap:
    width: int
    horizon: int
    program: TimeProgram
    coordinates: tuple
    pre_gate: tuple
    construction: dict


class Work:
    def __init__(self, limit):
        self.limit, self.total, self.counts = limit, 0, {}

    def ensure(self, amount):
        if self.total+amount > self.limit:
            raise ProgramBudget("verification_work_budget")

    def charge(self, kind, amount=1):
        self.ensure(amount)
        self.total += amount
        self.counts[kind] = self.counts.get(kind, 0)+amount


class LocalChecker:
    def __init__(self, nodes, work, max_patterns, max_partitions):
        self.nodes, self.work = nodes, work
        self.max_patterns, self.max_partitions = max_patterns, max_partitions
        self.cut_cache, self.partitions = {}, {}
        self.max_local_pulses = 0
        self.max_global_interval_pulses = 0

    def at(self, root, time):
        while True:
            self.work.charge("direct_program_nodes")
            node = self.nodes[root]
            if node.kind == "value":
                return node.arguments[0]
            if node.kind == "cut":
                threshold, yes, no = node.arguments
                root = yes if time < threshold else no
            else:
                modulus, residue, yes, no = node.arguments
                root = yes if time % modulus == residue else no

    def cuts(self, root):
        if root not in self.cut_cache:
            pending, seen, cuts = [root], set(), set()
            while pending:
                index = pending.pop()
                if index in seen:
                    continue
                seen.add(index)
                self.work.charge("cut_discovery_nodes")
                node = self.nodes[index]
                if node.kind == "cut":
                    cuts.add(node.arguments[0])
                if node.kind != "value":
                    pending.extend(node.arguments[-2:])
            self.cut_cache[root] = tuple(sorted(cuts))
        return self.cut_cache[root]

    def active_pulses(self, root, shift, start):
        pending, seen, pulses = [root], set(), set()
        while pending:
            index = pending.pop()
            if index in seen:
                continue
            seen.add(index)
            self.work.charge("interval_simplification_nodes")
            node = self.nodes[index]
            if node.kind == "cut":
                threshold, yes, no = node.arguments
                pending.append(yes if start+shift < threshold else no)
            elif node.kind == "pulse":
                modulus, residue, yes, no = node.arguments
                pulses.add(Pulse(modulus, residue-shift))
                pending.extend((yes, no))
        return pulses

    def mask_value(self, root, shift, start, bits):
        while True:
            self.work.charge("mask_program_nodes")
            node = self.nodes[root]
            if node.kind == "value":
                return node.arguments[0]
            if node.kind == "cut":
                threshold, yes, no = node.arguments
                root = yes if start+shift < threshold else no
            else:
                modulus, residue, yes, no = node.arguments
                root = yes if bits[Pulse(modulus, residue-shift)] else no

    def require_distinct_times(self, coordinates, horizon):
        """Periodicity on a cut-free interval must not repeat any full state."""
        endpoints = {0, horizon}
        for root in coordinates:
            endpoints.update(cut for cut in self.cuts(root) if 0 < cut < horizon)
        endpoints = sorted(endpoints)
        for left, right in zip(endpoints, endpoints[1:]):
            self.work.charge("primitive_clock_intervals")
            pulses = set()
            for root in coordinates:
                pulses.update(self.active_pulses(root, 0, left))
            self.max_global_interval_pulses = max(self.max_global_interval_pulses, len(pulses))
            period = 1
            for modulus in sorted({pulse.modulus for pulse in pulses}):
                if period >= right-left:
                    break
                self.work.charge("primitive_clock_lcm_merges")
                period = lcm(period, modulus)
            if period < right-left:
                raise InvalidCertificate("repeated_state_inside_clock_interval", interval=(left, right),
                                         local_clock_period=period, witness_times=(left, left+period))

    def partition(self, pulses, start, stop):
        pulses = tuple(sorted(pulses, key=lambda pulse: (pulse.modulus, pulse.residue)))
        self.max_local_pulses = max(self.max_local_pulses, len(pulses))
        key = (pulses, start, stop)
        if key not in self.partitions:
            if len(self.partitions) >= self.max_partitions:
                raise ProgramBudget("partition_cache_budget")
            if len(pulses) >= self.max_patterns.bit_length() or (1 << len(pulses)) > self.max_patterns:
                raise ProgramBudget("local_truth_pattern_budget")
            size = 1 << len(pulses)
            self.work.ensure(2*size-1+len(pulses)*size//2)
            partition = partition_pulses(pulses, start, stop, self.max_patterns)
            assert isinstance(partition, PulsePartition)
            for kind, amount in partition.work.items():
                self.work.charge("CRT_time_positions_enumerated" if kind == "time_positions_enumerated" else kind,
                                 amount)
            self.partitions[key] = partition
        return self.partitions[key]

    def scan(self, name, references, start, stop, predicate, counting=False):
        """Each reference is (root, ordinary time shift 0 or 1)."""
        endpoints = {start, stop}
        for root, shift in references:
            endpoints.update(cut-shift for cut in self.cuts(root) if start < cut-shift < stop)
        endpoints = sorted(endpoints)
        answer = 0
        for left, right in zip(endpoints, endpoints[1:]):
            self.work.charge("obligation_intervals")
            self.work.charge("singleton_obligation_intervals", int(right-left == 1))
            pulses = set()
            for root, shift in references:
                pulses.update(self.active_pulses(root, shift, left))
            partition = self.partition(pulses, left, right)
            for mask, count in enumerate(partition.counts):
                if not count:
                    continue
                self.work.charge("predicate_evaluations")
                bits = {pulse: bool(mask & (1 << i)) for i, pulse in enumerate(partition.pulses)}
                values = tuple(self.mask_value(root, shift, left, bits) for root, shift in references)
                passes = bool(predicate(*values))
                if counting:
                    answer += count*passes
                elif not passes:
                    details = {"obligation": name, "interval": (left, right),
                               "values": values, "violating_mask_occurrences": count,
                               "local_pulses": len(partition.pulses)}
                    # Diagnosis may be capped after the predicate has already been disproved.
                    missing = len(partition.pulses)-mask.bit_count()
                    bound = (right-left).bit_length()*((1 << missing)+2)+1
                    try:
                        self.work.ensure(bound)
                        previous = dict(partition.work)
                        time = partition.first_time(mask)
                        for kind, amount in partition.work.items():
                            difference = amount-previous.get(kind, 0)
                            if difference:
                                self.work.charge(kind, difference)
                        details["witness_time"] = time
                    except ProgramBudget as error:
                        details["witness_status"] = "inconclusive: "+str(error)
                    raise InvalidCertificate("violated_local_equation", **details)
        return answer


def gate(u, b):
    return (u, b) if u == 0 else (1+b, 0) if u == 1 else (u-1, b+1)


def verify_modular_lap(certificate, max_nodes=1000000, max_patterns=65536,
                       max_partitions=100000, max_work=20000000, max_width=10000,
                       primitive_clock_check=True):
    if any(type(v) is not int or v < 1 for v in (max_nodes, max_patterns, max_partitions, max_work, max_width)):
        raise ValueError("positive integer verification budgets required")
    n, T = certificate.width, certificate.horizon
    if type(n) is not int or n < 1 or type(T) is not int or T < 1:
        return {"status": "rejected", "reason": "invalid_dimensions"}
    if n > max_width or len(certificate.program.nodes) > max_nodes:
        return {"status": "inconclusive", "reason": "certificate_size_budget"}
    if T > catalan_number(n):
        return {"status": "rejected", "reason": "horizon_exceeds_Catalan_bound"}
    nodes = tuple(certificate.program.nodes)
    coordinates, pre = tuple(certificate.coordinates), tuple(certificate.pre_gate)
    metadata = {"width": n, "horizon": T, "allocated_program_nodes": len(nodes)}
    work = Work(max_work)
    checker = LocalChecker(nodes, work, max_patterns, max_partitions)
    try:
        if len(coordinates) != n or len(pre) != n-1:
            raise InvalidCertificate("wrong_stream_schema")
        for index, node in enumerate(nodes):
            work.charge("validated_nodes")
            args = node.arguments
            expected = {"value": 1, "cut": 3, "pulse": 4}.get(node.kind)
            if expected is None or len(args) != expected or any(type(v) is not int for v in args):
                raise InvalidCertificate("invalid_node", node=index)
            if node.kind == "value":
                if not 0 <= args[0] <= n:
                    raise InvalidCertificate("leaf_outside_occupancy_range", node=index)
            else:
                if any(not 0 <= child < index for child in args[-2:]):
                    raise InvalidCertificate("invalid_DAG_edge", node=index)
                if node.kind == "pulse" and (args[0] < 1 or not 0 <= args[1] < args[0]):
                    raise InvalidCertificate("invalid_modular_test", node=index)
        if any(type(root) is not int or not 0 <= root < len(nodes) for root in coordinates+pre):
            raise InvalidCertificate("invalid_stream_root")
        initial = tuple(checker.at(root, 0) for root in coordinates)
        if initial != (n,)+(0,)*(n-1):
            raise InvalidCertificate("wrong_initial_state")
        if primitive_clock_check:
            checker.require_distinct_times(coordinates, T)
        visits = checker.scan("root_count", ((coordinates[0], 0),), 0, T, lambda value: value == n, True)
        if visits != 1:
            raise InvalidCertificate("nonunique_root_head", head_n_visits=visits)
        if n > 1:
            checker.scan("initial_gate_input", ((pre[0], 0), (coordinates[0], 0)), 0, T-1,
                         lambda u, x: u == x)
            for i in range(n-1):
                inputs = ((pre[i], 0), (coordinates[i+1], 0))
                checker.scan(f"left_output:{i}", inputs+((coordinates[i], 1),), 0, T-1,
                             lambda u, b, following: gate(u, b)[0] == following)
                target = (pre[i+1], 0) if i < n-2 else (coordinates[-1], 1)
                checker.scan(f"right_output:{i}", inputs+(target,), 0, T-1,
                             lambda u, b, following: gate(u, b)[1] == following)
        last = tuple(checker.at(root, T-1) for root in coordinates)
        actual_output, actual_pre, _ = sweep_with_trace(last)
        supplied_pre = tuple(checker.at(root, T-1) for root in pre)
        work.charge("closing_gate_operations", n-1)
        if supplied_pre != actual_pre:
            raise InvalidCertificate("wrong_closing_gate_inputs", witness_time=T-1)
        if actual_output != initial:
            raise InvalidCertificate("wrong_closing_sweep", witness_time=T-1)
        # Range facts follow from the proved trajectory; enforce them independently at readout.
        checker.scan("positive_head", ((coordinates[0], 0),), 0, T, lambda value: value >= 1)
        checker.scan("terminal_bit", ((coordinates[-1], 0),), 0, T, lambda value: value <= 1)
        terminal_visits = checker.scan("section_count", ((coordinates[-1], 0),), 0, T,
                                       lambda value: value == 1, True)
        epsilon = terminal_visits % 2 if n > 1 else 0
        result = {"status": "accepted_exactly", "period": T, "section_visits": terminal_visits,
                  "epsilon": epsilon, "pulses": (1+epsilon)*T-n+1}
    except InvalidCertificate as error:
        result = error.result
    except ProgramBudget as error:
        result = {"status": "inconclusive", "reason": str(error)}
    return {**result, **metadata, "maximum_local_pulses": checker.max_local_pulses,
            "maximum_global_interval_pulses": checker.max_global_interval_pulses,
            "cached_partitions": len(checker.partitions), "work": work.counts}


def interval_word(program, values, offset=0):
    if not values:
        raise ValueError("nonempty explicit word required")
    def build(left, right):
        if right-left == 1:
            return program.value(values[left])
        middle = (left+right)//2
        return program.cut(offset+middle, build(left, middle), build(middle, right))
    return build(0, len(values))


def periodic_word(program, values, offset=0):
    """Literal pulse-list baseline; its local dependency may be large."""
    if not values:
        raise ValueError("nonempty explicit period required")
    from collections import Counter
    default = Counter(values).most_common(1)[0][0]
    root = program.value(default)
    for residue, value in enumerate(values):
        if value != default:
            root = program.pulse(len(values), residue+offset, program.value(value), root)
    return root


def reference_modular_lap(n, max_sweeps=1000000):
    if type(n) is not int or n < 1:
        raise ValueError("positive integer width required")
    rows = explicit_cycle((n,)+(0,)*(n-1), max_sweeps)
    traces = [sweep_with_trace(row)[1] for row in rows]
    program = TimeProgram()
    coordinates = tuple(interval_word(program, [row[i] for row in rows]) for i in range(n))
    pre = tuple(interval_word(program, [trace[i] for trace in traces]) for i in range(n-1))
    return ModularLap(n, len(rows), program, coordinates, pre,
                      {"reference_sweeps": len(rows), "reference_gates": len(rows)*(n-1),
                       "annotation_gates": len(rows)*(n-1), "compiled_values": len(rows)*(2*n-1)})


def sparse_defect_modular_lap(n):
    """A small false certificate of Catalan-sized length, with only two bad edges."""
    if type(n) is not int or n < 4 or n % 4:
        raise ValueError("width must be a positive multiple of four")
    prefix = [(n-t,)+(1,)*t+(0,)*(n-t-1) for t in range(n)]
    foreign = explicit_cycle((1, 2, 1, 0)*(n//4), max_sweeps=3)
    prefix_pre = [sweep_with_trace(row)[1] for row in prefix]
    foreign_pre = [sweep_with_trace(row)[1] for row in foreign]
    program = TimeProgram()

    def combine(first, other, size):
        return tuple(program.cut(n, interval_word(program, [row[i] for row in first]),
                                 periodic_word(program, [row[i] for row in other], offset=n))
                     for i in range(size))

    coordinates = combine(prefix, foreign, n)
    pre = combine(prefix_pre, foreign_pre, n-1)
    repetitions = (catalan_number(n)-n)//3
    return ModularLap(n, n+3*repetitions, program, coordinates, pre,
                      {"prefix_rows_from_formula": n, "foreign_cycle_sweeps": 3,
                       "foreign_cycle_gates": 3*(n-1), "annotation_gates": (n+3)*(n-1),
                       "compiled_values": (n+3)*(2*n-1), "canonical_lap_enumerated": False})
