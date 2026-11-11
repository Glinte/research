"""Uniform, clock-preserving induction of boundary-compatible operator words.

B(y)=(head(y)+1,0,tail(y)), C(y)=(1,y). Each primitive carries its
natural clock: A^q/P^q cost q; E costs its input head; E^-1 costs minus
the recovered head. These signed clocks are physical only when a seed
has a separately certified first-return interpretation.
"""

from dataclasses import dataclass

from arithmetic_return_family import (CANONICAL_FAMILIES, decode_canonical,
                                      exchange, work_ledger)
from snaperz import catalan_number, states, sweep


@dataclass(frozen=True)
class Op:
    name: str
    exponent: int = 1

    def __post_init__(self):
        if self.name not in ("A", "P", "E") or type(self.exponent) is not int:
            raise ValueError("integer power of A, P, or E required")
        if self.name == "E" and self.exponent not in (-1, 1):
            raise ValueError("an exchange instruction has exponent +1 or -1")


class Unsupported(Exception):
    """An unproved boundary-preservation obligation, not an impossibility claim."""


class TableLimit(Exception):
    """The explicitly requested residual table exceeds its state budget."""


def simplify(word):
    """Free cancellations preserve the natural clock, not just the endpoint."""
    output = []
    for instruction in word:
        if not instruction.exponent:
            continue
        if output and output[-1].name == instruction.name:
            previous = output[-1]
            if instruction.name != "E" or previous.exponent == -instruction.exponent:
                output.pop()
                power = previous.exponent + instruction.exponent
                if power:
                    output.append(Op(instruction.name, power))
                continue
        output.append(instruction)
    return tuple(output)


def boundary_encode(state, mode):
    state = tuple(state)
    if mode == 0:
        return (state[0]+1, 0) + state[1:]
    if mode == 1:
        return (1,) + state
    raise ValueError("binary boundary mode required")


def boundary_decode(state):
    if len(state) < 2:
        raise ValueError("at least two coordinates required")
    if state[0] == 1:
        return 1, tuple(state[1:])
    if state[0] >= 2 and state[1] == 0:
        return 0, (state[0]-1,) + tuple(state[2:])
    raise Unsupported("the state is outside both boundary copies")


def compile_word(word, mode=0):
    """Compile one entire word on the indicated copy, for every lower state.

    No example states, orbit tables, or endpoint labels are used here.
    Ordinary powers are admitted only when the full primitive is certified
    to stay on the two copies. Larger powers may still have identities;
    this compiler does not assume one.
    """
    if mode not in (0, 1):
        raise ValueError("binary boundary mode required")
    output = []
    for index, instruction in enumerate(simplify(word)):
        name, power = instruction.name, instruction.exponent
        if name == "P":
            output.append(Op("P" if mode == 0 else "A", power))
        elif name == "E":
            if power == 1:
                output.extend((Op("P"), Op("E")) if mode == 0 else (Op("P"),))
            else:
                output.extend((Op("P", -1),) if mode == 0 else (Op("E", -1), Op("P", -1)))
            mode = 1-mode
        elif (power == 1 and mode == 1) or (power == -1 and mode == 0):
            output.append(Op("P", power))
            mode = 1-mode
        else:
            raise Unsupported(f"A^{power} at instruction {index} starts in mode {mode}")
    return simplify(output), mode


def induce_word(word):
    """First return to B at whole-word boundaries: one or two word steps."""
    first, mode = compile_word(word, 0)
    if mode == 0:
        return {"word": first, "first": first, "source_steps": 1}
    second, mode = compile_word(word, 1)
    assert mode == 0
    return {"word": simplify(first+second), "first": first, "source_steps": 2}


def lift_word(word):
    """A uniform root-preserving weighted embedding into P/E words.

    On B(y), L(W) has exactly W's endpoint and natural clock in dimension
    one smaller. Powers are retained as binary integers, not expanded.
    """
    result = []
    for instruction in word:
        name, power = instruction.name, instruction.exponent
        if name == "A":
            result.extend((Op("P"), Op("E", -1), Op("P", power), Op("E"), Op("P", -1)))
        elif name == "P":
            result.append(instruction)
        elif power == 1:
            result.extend((Op("P", -1), Op("E"), Op("E"), Op("P", -1)))
        else:
            result.extend((Op("P"), Op("E", -1), Op("E", -1), Op("P")))
    return simplify(result)


class Tables:
    """Explicit small residual-domain tables; all construction is charged."""
    def __init__(self, dimension, max_states=100000):
        if type(dimension) is not int or dimension < 1 or max_states < 1:
            raise ValueError("positive dimension and table budget required")
        size = catalan_number(dimension)
        if size > max_states:
            raise TableLimit(f"C_{dimension} has {size} states; budget is {max_states}")
        self.dimension = dimension
        self.states = list(states(dimension))
        self.index = {state: i for i, state in enumerate(self.states)}
        self.identity = (tuple(range(len(self.states))), (0,)*len(self.states))
        self.atoms, self.words = {}, {}
        self.stats = {"states_constructed": len(self.states), "gate_evaluations": 0,
                      "table_entry_operations": 0, "maximum_clock_bits": 0}

    def compose(self, first, second):
        target = tuple(second[0][i] for i in first[0])
        weight = tuple(a + second[1][i] for a, i in zip(first[1], first[0]))
        self.stats["table_entry_operations"] += len(target)
        self.stats["maximum_clock_bits"] = max(self.stats["maximum_clock_bits"],
                                               max((abs(v).bit_length() for v in weight), default=0))
        return target, weight

    def invert(self, table):
        target, weight = [0]*len(self.states), [0]*len(self.states)
        for source, destination in enumerate(table[0]):
            target[destination], weight[destination] = source, -table[1][source]
        self.stats["table_entry_operations"] += len(target)
        return tuple(target), tuple(weight)

    def power(self, table, exponent):
        if exponent < 0:
            table, exponent = self.invert(table), -exponent
        output = self.identity
        while exponent:
            if exponent & 1:
                output = self.compose(output, table)
            exponent //= 2
            if exponent:
                table = self.compose(table, table)
        return output

    def atom(self, name):
        if name not in self.atoms:
            target, weight = [], []
            work = work_ledger()
            for state in self.states:
                if name == "A":
                    after, duration = sweep(state), 1
                    self.stats["gate_evaluations"] += max(0, self.dimension-1)
                elif name == "P":
                    after, duration = (state[0],)+sweep(state[1:]), 1
                    self.stats["gate_evaluations"] += max(0, self.dimension-2)
                else:
                    after, duration = exchange(state, work), state[0]
                target.append(self.index[after])
                weight.append(duration)
            self.stats["gate_evaluations"] += work["gate_evaluations"]
            self.stats["maximum_clock_bits"] = max(self.stats["maximum_clock_bits"],
                                                   max(abs(v).bit_length() for v in weight))
            self.atoms[name] = tuple(target), tuple(weight)
        return self.atoms[name]

    def table(self, word):
        word = simplify(word)
        if word not in self.words:
            table = self.identity
            for op in word:
                table = self.compose(table, self.power(self.atom(op.name), op.exponent))
            self.words[word] = table
        return self.words[word]

    def execute(self, word, state):
        target, weights = self.table(word)
        i = self.index[tuple(state)]
        return self.states[target[i]], weights[i]


class Evaluator:
    def __init__(self, base_width=4, max_states=100000):
        if type(base_width) is not int or base_width < 1 or max_states < 1:
            raise ValueError("positive residual table width required")
        self.base_width, self.tables, self.compilations = base_width, {}, {}
        self.max_states = max_states
        self.stats = {"compile_input_instructions": 0, "compiled_instructions": 0,
                      "state_evaluations": 0, "decoded_coordinates": 0}

    def base(self, dimension):
        if dimension not in self.tables:
            self.tables[dimension] = Tables(dimension, self.max_states)
        return self.tables[dimension]

    def compile(self, word, mode):
        key = tuple(word), mode
        if key not in self.compilations:
            self.stats["compile_input_instructions"] += len(word)
            result = compile_word(word, mode)
            self.stats["compiled_instructions"] += len(result[0])
            self.compilations[key] = result
        return self.compilations[key]

    def execute(self, word, state):
        self.stats["state_evaluations"] += 1
        if len(state) <= self.base_width:
            return self.base(len(state)).execute(word, state)
        mode, smaller = boundary_decode(state)
        lower, following_mode = self.compile(word, mode)
        output, duration = self.execute(lower, smaller)
        self.stats["decoded_coordinates"] += len(state)
        return boundary_encode(output, following_mode), duration


def locate_midpoint(evaluator, layers, cycle, total):
    if any(weight <= 0 for _, weight in cycle):
        raise ValueError("monotone physical access requires positive return weights")
    remaining = total//2
    for state, duration in cycle:
        if remaining < duration:
            break
        remaining -= duration
    for layer in reversed(layers):
        if layer["source_steps"] == 2:
            following, first_weight = evaluator.execute(layer["first"], state)
            if not 0 < first_weight < duration:
                raise ValueError("nonpositive source-step clock")
            if remaining >= first_weight:
                remaining -= first_weight
                duration -= first_weight
                state = boundary_encode(following, 1)
                continue
            duration = first_weight
        state = boundary_encode(state, 0)
    return {"source_state": state, "remaining_time": remaining}


def count_word(word, dimension, base_width=4, midpoint=False, max_states=100000):
    """Count a supplied word's primitive root cycle and natural clock.

    Midpoint access is at positive source-word edges, with a residual time
    inside the selected edge. Only a certified physical seed may interpret
    that residual as original sweep time.
    """
    if dimension < 1:
        raise ValueError("positive dimension required")
    evaluator = Evaluator(base_width, max_states)
    current_word, residual_dimension, layers = simplify(word), dimension, []
    while residual_dimension > base_width:
        try:
            first, mode = evaluator.compile(current_word, 0)
            lower, factor = first, 1
            if mode:
                second, end = evaluator.compile(current_word, 1)
                assert end == 0
                lower, factor = simplify(first+second), 2
        except Unsupported as error:
            return {"status": "unsupported_boundary_word", "remaining_dimension": residual_dimension,
                    "reason": str(error), "word": current_word, "layers": layers,
                    "compiler_statistics": evaluator.stats}
        layers.append({"source_dimension": residual_dimension, "first": first,
                       "source_steps": factor, "word": lower})
        current_word, residual_dimension = lower, residual_dimension-1
    try:
        tables = evaluator.base(residual_dimension)
    except TableLimit as error:
        return {"status": "state_budget", "remaining_dimension": residual_dimension,
                "reason": str(error), "layers": layers,
                "compiler_statistics": evaluator.stats}
    root = (residual_dimension,) + (0,)*(residual_dimension-1)
    state, total, cycle = root, 0, []
    while True:
        following, duration = tables.execute(current_word, state)
        cycle.append((state, duration))
        total += duration
        state = following
        if state == root:
            break
        assert len(cycle) < len(tables.states)
    iterations = len(cycle)
    for layer in layers:
        iterations *= layer["source_steps"]
    located, midpoint_failure = None, None
    midpoint_status = "not_requested" if not midpoint else "no_positive_even_clock"
    if midpoint and total > 0 and total % 2 == 0:
        try:
            located = locate_midpoint(evaluator, layers, cycle, total)
            midpoint_status = "exact"
        except Unsupported as error:
            midpoint_status, midpoint_failure = "unsupported_boundary_access", str(error)
    return {"status": "exact_word_cycle", "source_iterations": iterations,
            "weighted_period": total, "residual_dimension": residual_dimension,
            "base_cycle_steps": len(cycle), "midpoint_edge": located, "layers": layers,
            "midpoint_status": midpoint_status, "midpoint_failure": midpoint_failure,
            "compiler_statistics": evaluator.stats,
            "table_statistics": {n: engine.stats for n, engine in evaluator.tables.items()}}


def canonical_count(width, removed=1, base_width=4, max_states=100000):
    """Complete physical interface when this particular induction finishes."""
    if width < 1 or removed < 1 or removed >= width:
        raise ValueError("a positive certified removal smaller than the physical width is required")
    if removed == 1:
        d, q = 1, 0
    elif removed in CANONICAL_FAMILIES:
        family = CANONICAL_FAMILIES[removed]
        d, q = family.d, family.q
    else:
        raise ValueError("uncertified physical seed")
    word = simplify((Op("E"), Op("A", q), Op("P", d)))
    result = count_word(word, width-removed, base_width, midpoint=True, max_states=max_states)
    result.update(width=width, removed=removed)
    if result["status"] != "exact_word_cycle":
        return result
    period, physical, work = result["weighted_period"], None, work_ledger()
    if period % 2 == 0 and result["midpoint_edge"] is None:
        result.update(status="canonical_midpoint_unsupported", period=period)
        return result
    if result["midpoint_edge"] is not None:
        edge = result["midpoint_edge"]
        state, remaining = edge["source_state"], edge["remaining_time"]
        assert 0 <= remaining < state[0]+d+q
        physical = boundary_encode(state, 0) if removed == 1 else decode_canonical(state, removed, work)
        for _ in range(remaining):
            physical = sweep(physical)
        work["midpoint_physical_sweeps"] = remaining
        work["gate_evaluations"] += remaining*(width-1)
    epsilon = int(physical is not None and physical[-1] > 0)
    result.update(status="exact_canonical_count", period=period, epsilon=epsilon,
                  pulses=(1+epsilon)*period-width+1, physical_midpoint=physical,
                  physical_access_work=work)
    return result
