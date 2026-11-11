"""One-sided randomized checks of separate SLP coordinate/auxiliary histories.

No coordinate zip or word materialization occurs in the verifier. Certificates
must be fixed before its fresh random choices. Caller-supplied RNGs are intended
for reproducible audits; a public fixed seed has no adversarial error guarantee.
"""

from dataclasses import dataclass
from math import isqrt
from random import SystemRandom

from annotated_circuit_obstruction import WordGrammar
from snaperz import catalan_number, sweep


class VerificationBudget(Exception):
    pass


class Work:
    def __init__(self, limit):
        self.limit, self.total, self.counts = limit, 0, {}

    def charge(self, kind):
        if self.total >= self.limit:
            raise VerificationBudget("algebra_operation_budget")
        self.total += 1
        self.counts[kind] = self.counts.get(kind, 0)+1


def _trim(a):
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def _remainder(a, b, q, work):
    work.charge("polynomial_remainders")
    a = list(a)
    inv = pow(b[-1], -1, q)
    while len(a) >= len(b):
        shift, factor = len(a)-len(b), a[-1]*inv % q
        for j, value in enumerate(b):
            a[shift+j] = (a[shift+j]-factor*value) % q
        while a and not a[-1]:
            a.pop()
    return tuple(a)


def _multiply_mod(a, b, modulus, q, work):
    work.charge("polynomial_multiplications")
    if not a or not b:
        return ()
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] = (out[i+j]+x*y) % q
    return _remainder(_trim(out), modulus, q, work)


def _power_mod(a, exponent, modulus, q, work):
    result = (1,)
    while exponent:
        if exponent & 1:
            result = _multiply_mod(result, a, modulus, q, work)
        exponent //= 2
        if exponent:
            a = _multiply_mod(a, a, modulus, q, work)
    return result


def _subtract(a, b, q):
    return _trim([((a[i] if i < len(a) else 0)-(b[i] if i < len(b) else 0)) % q
                  for i in range(max(len(a), len(b)))])


def _prime_divisors(n):
    result, divisor = [], 2
    while divisor*divisor <= n:
        if n % divisor == 0:
            result.append(divisor)
            while n % divisor == 0:
                n //= divisor
        divisor += 1
    if n > 1:
        result.append(n)
    return result


def irreducible(modulus, q, work):
    """Exact Rabin criterion; q is an already verified prime."""
    degree = len(modulus)-1
    if degree < 1 or modulus[-1] != 1:
        return False
    if degree == 1:
        return True
    if not modulus[0]:
        return False
    checks = {degree//p for p in _prime_divisors(degree)}
    x = frobenius = (0, 1)
    for k in range(1, degree+1):
        frobenius = _power_mod(frobenius, q, modulus, q, work)
        if k in checks:
            a, b = modulus, _subtract(frobenius, x, q)
            while b:
                a, b = b, _remainder(a, b, q, work)
            if len(a) != 1:
                return False
    return frobenius == x


class FiniteField:
    """Polynomial-basis arithmetic; the factory checks characteristic/modulus."""

    def __init__(self, q, modulus, work):
        self.q, self.modulus, self.work = q, tuple(modulus), work
        self.degree = len(modulus)-1
        self.order = q**self.degree
        self.zero = (0,)*self.degree
        self.one = self.scalar(1)

    def scalar(self, value):
        return (value % self.q,)+(0,)*(self.degree-1)

    def element(self, index):
        out = []
        for _ in range(self.degree):
            index, digit = divmod(index, self.q)
            out.append(digit)
        return tuple(out)

    def add(self, a, b):
        return tuple((x+y) % self.q for x, y in zip(a, b))

    def scale(self, a, coefficient):
        return tuple(x*coefficient % self.q for x in a)

    def mul(self, a, b):
        self.work.charge("field_multiplications")
        m, q = self.degree, self.q
        out = [0]*(2*m-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i+j] = (out[i+j]+x*y) % q
        for i in range(2*m-2, m-1, -1):
            factor = out[i]
            for j in range(m):
                out[i-m+j] = (out[i-m+j]-factor*self.modulus[j]) % q
        return tuple(out[:m])

    def power(self, a, exponent):
        out = self.one
        while exponent:
            if exponent & 1:
                out = self.mul(out, a)
            exponent //= 2
            if exponent:
                a = self.mul(a, a)
        return out

    def geometric(self, z, length):
        """Return (z**length, 1+...+z**(length-1)), also for z=1."""
        power, total = self.one, self.zero
        block_power, block_sum = z, self.one
        while length:
            if length & 1:
                total = self.add(total, self.mul(power, block_sum))
                power = self.mul(power, block_power)
            length //= 2
            if length:
                block_sum = self.add(block_sum, self.mul(block_power, block_sum))
                block_power = self.mul(block_power, block_power)
        return power, total


def make_field(coefficient_bound, horizon, security_bits, rng, work, max_trials):
    q = max(2, coefficient_bound+1)
    while any(q % d == 0 for d in range(2, isqrt(q)+1)):
        q += 1
    degree, order = 1, q
    required = (horizon-1)*(1 << security_bits)
    while order-1 < required:
        degree += 1
        order *= q
    trials = 0
    if degree == 1:
        modulus = (0, 1)
    else:
        while True:
            if trials >= max_trials:
                raise VerificationBudget("irreducible_search_budget")
            trials += 1
            modulus = (rng.randrange(1, q),)+tuple(rng.randrange(q) for _ in range(degree-1))+(1,)
            if irreducible(modulus, q, work):
                break
    return FiniteField(q, modulus, work), trials


@dataclass(frozen=True)
class Relation:
    name: str
    constant: int
    # Each term is (stream name, integer coefficient, cyclically shifted?).
    terms: tuple


@dataclass(frozen=True)
class LapCertificate:
    width: int
    horizon: int
    grammar: WordGrammar
    streams: dict
    construction: dict


def gate_slacks(n, u, f, b, z, r, p):
    return {"branch_lower": u-2*p, "zero_occupancy": n*(1-z)-u,
            "reset_upper": n-(n-1)*r-u, "reset_lower": u-r,
            "zero_flux_upper": 1-z-f, "zero_flux_lower": f+n*(1-z),
            "push_flux": f+n-(n+1)*p,
            "reset_flux_minus": (n+1)*(1-r)-f-b,
            "reset_flux_plus": (n+1)*(1-r)+f+b}


def certificate_schema(n):
    bounds = {f"x:{i}": (0, n) for i in range(n)}
    bounds["x:0"] = (1, n)
    bounds[f"x:{n-1}"] = (0, 1) if n > 1 else (1, 1)
    relations = []

    def add(name, constant, *terms):
        relations.append(Relation(name, constant, tuple(
            (stream, coefficient, shifted) for stream, coefficient, shifted in terms)))

    for i in range(n-1):
        key = lambda name: f"{name}:{i}"
        bounds.update({key("u"): (0, n), key("F"): (0, n+1),
                       **{key(bit): (0, 1) for bit in ("z", "r", "p")}})
        # A slack equals constant + sum(coefficient * stream).
        recipes = (
            ("branch_lower", n, 0, (("u", 1), ("p", -2))),
            ("zero_occupancy", n, n, (("z", -n), ("u", -1))),
            ("reset_upper", n, n, (("r", -(n-1)), ("u", -1))),
            ("reset_lower", n, 0, (("u", 1), ("r", -1))),
            ("zero_flux_upper", n+1, n+1, (("z", -1), ("F", -1))),
            ("zero_flux_lower", n+1, 0, (("F", 1), ("z", -n))),
            ("push_flux", n+1, 0, (("F", 1), ("p", -(n+1)))),
            ("reset_flux_minus", 2*n+2, 2*n+1, (("r", -(n+1)), ("F", -1), ("b", -1))),
            ("reset_flux_plus", 2*n+2, 1, (("r", -(n+1)), ("F", 1), ("b", 1))),
        )
        add(key("branch_sum"), -1, *((key(bit), 1, False) for bit in ("z", "r", "p")))
        for name, upper, constant, terms in recipes:
            bounds[key(name)] = (0, upper)
            add(key(name), constant, (key(name), -1, False),
                *((f"x:{i+1}" if role == "b" else key(role), coefficient, False)
                  for role, coefficient in terms))
        if i:
            add(key("incoming"), n, (key("u"), 1, False), (f"x:{i}", -1, False),
                (f"F:{i-1}", -1, False))
        else:
            add(key("incoming"), 0, (key("u"), 1, False), ("x:0", -1, False))
        add(key("advance"), -n, (f"x:{i}", 1, True), (key("u"), -1, False),
            (key("F"), 1, False))
    terms = [(f"x:{n-1}", 1, True), (f"x:{n-1}", -1, False)]
    if n > 1:
        terms.append((f"F:{n-2}", -1, False))
    add("terminal_advance", n if n > 1 else 0, *terms)
    return bounds, tuple(relations)


def relation_coefficient_bound(bounds, relations):
    maximum = 0
    for relation in relations:
        lo = hi = relation.constant
        for name, coefficient, _ in relation.terms:
            a, b = bounds[name]
            lo += min(coefficient*a, coefficient*b)
            hi += max(coefficient*a, coefficient*b)
        maximum = max(maximum, abs(lo), abs(hi))
    return maximum


def _word_slice(nodes, summary, values, field, power, root, start, stop):
    """Normalized substring fingerprint from O(DAG depth) complete subwords."""
    result, offset = field.zero, 0
    pending = [(root, start, stop)] if start < stop else []
    while pending:
        index, lo, hi = pending.pop()
        if lo == 0 and hi == summary[index][0]:
            result = field.add(result, field.mul(power(offset), values[index]))
            offset += hi
            continue
        node = nodes[index]
        split = summary[node.left][0]
        if hi > split:
            pending.append((node.right, max(lo-split, 0), hi-split))
        if lo < split:
            pending.append((node.left, lo, min(hi, split)))
    return result


def _symbol_at(nodes, summary, index, position):
    while nodes[index].symbol is None:
        node = nodes[index]
        split = summary[node.left][0]
        if position < split:
            index = node.left
        else:
            position -= split
            index = node.right
    return nodes[index].symbol


def _locate_violation(relation, length, roots, nodes, summary, values, field, power):
    """A nonzero fingerprint permits bisection to an exact integer defect."""
    def interval(start, stop):
        _, constant_word = field.geometric(power(1), stop-start)
        result = field.scale(constant_word, relation.constant)
        for name, coefficient, shift in relation.terms:
            root = roots[name]
            if shift:
                value = _word_slice(nodes, summary, values, field, power,
                                    root, start+1, min(stop+1, length))
                if stop == length:
                    value = field.add(value, field.scale(power(stop-start-1), summary[root][3]))
            else:
                value = _word_slice(nodes, summary, values, field, power, root, start, stop)
            result = field.add(result, field.scale(value, coefficient))
        return result

    lo, hi = 0, length
    while hi-lo > 1:
        midpoint = (lo+hi)//2
        if interval(lo, midpoint) != field.zero:
            hi = midpoint
        else:
            lo = midpoint
    residual, operands = relation.constant, []
    for name, coefficient, shift in relation.terms:
        position = (lo+int(shift)) % length
        value = _symbol_at(nodes, summary, roots[name], position)
        residual += coefficient*value
        operands.append({"stream": name, "time": position, "coefficient": coefficient, "value": value})
    assert residual != 0, "nonzero fingerprint must locate a genuine integer violation"
    return {"time": lo, "integer_residual": residual, "constant": relation.constant, "operands": operands}


def verify_lap(certificate, security_bits=64, rng=None, max_nodes=1000000,
               max_width=10000, max_algebra_operations=5000000, max_field_trials=10000,
               localize_rejection=True):
    """Accepted counts have one-sided error; all budget outcomes are inconclusive."""
    for value in (security_bits, max_nodes, max_width, max_algebra_operations, max_field_trials):
        if type(value) is not int or value < 1:
            raise ValueError("positive integer error exponent and budgets required")
    if security_bits > 4096:
        return {"status": "inconclusive", "reason": "security_parameter_budget"}
    n, length = certificate.width, certificate.horizon
    if type(n) is not int or n < 1 or type(length) is not int or length < 1:
        return {"status": "rejected", "reason": "invalid_dimensions"}
    if n > max_width or len(certificate.grammar.nodes) > max_nodes:
        return {"status": "inconclusive", "reason": "certificate_size_budget"}
    if length > catalan_number(n):
        return {"status": "rejected", "reason": "horizon_exceeds_Catalan_bound"}
    # Freeze the supplied data before randomness; construction metadata is not trusted.
    nodes, roots = tuple(certificate.grammar.nodes), dict(certificate.streams)
    bounds, relations = certificate_schema(n)
    if roots.keys() != bounds.keys():
        return {"status": "rejected", "reason": "wrong_stream_schema"}
    summary = []
    for index, node in enumerate(nodes):
        if node.symbol is not None:
            if (type(node.symbol) is not int or not 0 <= node.symbol <= 2*n+2
                    or node.left is not None or node.right is not None):
                return {"status": "rejected", "reason": "invalid_terminal", "node": index}
            value = (1, node.symbol, node.symbol, node.symbol,
                     int(node.symbol == n), int(node.symbol == 1))
        else:
            if any(type(child) is not int or not 0 <= child < index
                   for child in (node.left, node.right)):
                return {"status": "rejected", "reason": "invalid_DAG_edge", "node": index}
            left, right = summary[node.left], summary[node.right]
            value = (left[0]+right[0], min(left[1], right[1]), max(left[2], right[2]),
                     left[3], left[4]+right[4], left[5]+right[5])
        if type(node.length) is not int or node.length != value[0] or value[0] > length:
            return {"status": "rejected", "reason": "invalid_node_length", "node": index}
        summary.append(value)
    for name, root in roots.items():
        if type(root) is not int or not 0 <= root < len(nodes):
            return {"status": "rejected", "reason": "invalid_stream_root", "stream": name}
        size, lo, hi, *_ = summary[root]
        a, b = bounds[name]
        if size != length or lo < a or hi > b:
            return {"status": "rejected", "reason": "stream_length_or_alphabet", "stream": name}
    if any(summary[roots[f"x:{i}"]][3] != (n if i == 0 else 0) for i in range(n)):
        return {"status": "rejected", "reason": "wrong_initial_state"}
    if summary[roots["x:0"]][4] != 1:
        return {"status": "rejected", "reason": "nonunique_root_head"}
    work = Work(max_algebra_operations)
    metadata = {"width": n, "horizon": length, "allocated_grammar_nodes": len(nodes),
                "streams": len(roots), "identities": len(relations),
                "security_bits": security_bits,
                "randomness_source": "system" if rng is None else "caller_supplied"}
    rng = SystemRandom() if rng is None else rng
    try:
        bound = relation_coefficient_bound(bounds, relations)
        field, trials = make_field(bound, length, security_bits, rng, work, max_field_trials)
        metadata["field"] = {"characteristic": field.q, "degree": field.degree,
                             "order": field.order, "modulus": field.modulus,
                             "irreducible_trials": trials, "coefficient_bound": bound}
        z = field.element(rng.randrange(1, field.order))
        powers = {0: field.one, 1: z}

        def power(exponent):
            pending, prefix = [], exponent
            while prefix not in powers:
                pending.append(prefix)
                prefix //= 2
            for prefix in reversed(pending):
                value = field.mul(powers[prefix//2], powers[prefix//2])
                powers[prefix] = field.mul(value, z) if prefix & 1 else value
            return powers[exponent]

        values = []
        for node in nodes:
            if node.symbol is not None:
                values.append(field.scalar(node.symbol))
            else:
                values.append(field.add(values[node.left], field.mul(
                    power(summary[node.left][0]), values[node.right])))
        _, constant_word = field.geometric(z, length)
        inverse = field.power(z, field.order-2)
        shifted = {}
        for i in range(n):
            name = f"x:{i}"
            first = summary[roots[name]][3]
            shifted[name] = field.add(field.mul(field.add(values[roots[name]], field.scalar(-first)),
                                                 inverse), field.scale(power(length-1), first))
        checked = 0
        for relation in relations:
            value = field.scale(constant_word, relation.constant)
            for name, coefficient, shift in relation.terms:
                fingerprint = shifted[name] if shift else values[roots[name]]
                value = field.add(value, field.scale(fingerprint, coefficient))
            checked += 1
            if value != field.zero:
                result = {"status": "rejected", "reason": "violated_identity", "identity": relation.name,
                          "checked_identities": checked, **metadata, "work": work.counts}
                if localize_rejection:
                    try:
                        result["witness"] = _locate_violation(
                            relation, length, roots, nodes, summary, values, field, power)
                    except VerificationBudget as error:
                        # A proved mismatch stays rejected if only diagnosis runs out of budget.
                        result["witness_status"] = "inconclusive: "+str(error)
                return result
        visits = summary[roots[f"x:{n-1}"]][5]
        epsilon = visits % 2 if n > 1 else 0
        return {"status": "accepted_probabilistically", "period": length,
                "section_visits": visits, "epsilon": epsilon, "pulses": (1+epsilon)*length-n+1,
                "false_acceptance_bound_if_fresh_uniform": {
                    "numerator": length-1, "denominator": field.order-1},
                "checked_identities": checked, **metadata, "work": work.counts}
    except VerificationBudget as error:
        return {"status": "inconclusive", "reason": str(error), **metadata, "work": work.counts}


def grammar_word(grammar, symbols):
    """Paid explicit builder. Balanced pairing; no optimal-compression claim."""
    layer = [grammar.terminal(symbol) for symbol in symbols]
    while len(layer) > 1:
        layer = [grammar.join(layer[i], layer[i+1] if i+1 < len(layer) else None)
                 for i in range(0, len(layer), 2)]
    return layer[0] if layer else None


def block_streams(grammar, states):
    """Build local gate histories from paid rows, without claiming closing edges."""
    if not states:
        raise ValueError("nonempty state block required")
    n = len(states[0])
    bounds, _ = certificate_schema(n)
    streams = {name: [] for name in bounds}
    for state in states:
        if (len(state) != n or any(type(x) is not int or x < 0 for x in state)
                or sum(state) != n):
            raise ValueError("Catalan rows required")
        prefix = 0
        for j, value in enumerate(state, 1):
            prefix += value
            if prefix < j:
                raise ValueError("Catalan rows required")
        a = list(state)
        for i, value in enumerate(state):
            streams[f"x:{i}"].append(value)
        for i in range(n-1):
            u, b = a[i], a[i+1]
            z, r, p = int(u == 0), int(u == 1), int(u >= 2)
            f = 0 if z else -b if r else 1
            row = {"u": u, "F": f+n, "z": z, "r": r, "p": p,
                   **gate_slacks(n, u, f, b, z, r, p)}
            for name, value in row.items():
                streams[f"{name}:{i}"].append(value)
            a[i], a[i+1] = u-f, b+f
    return {name: grammar_word(grammar, values) for name, values in streams.items()}


def explicit_cycle(initial, max_sweeps=1000000):
    initial = tuple(initial)
    state, rows = initial, []
    while len(rows) < max_sweeps:
        rows.append(state)
        state = sweep(state)
        if state == initial:
            return rows
    raise VerificationBudget("explicit_reference_sweep_budget")


def reference_certificate(n, max_sweeps=1000000):
    if type(n) is not int or n < 1:
        raise ValueError("positive integer width required")
    rows = explicit_cycle((n,)+(0,)*(n-1), max_sweeps)
    grammar = WordGrammar()
    streams = block_streams(grammar, rows)
    return LapCertificate(n, len(rows), grammar, streams,
                          {"reference_sweeps": len(rows), "reference_gates": len(rows)*(n-1),
                           "certificate_gates": len(rows)*(n-1),
                           "scanned_signal_values": len(rows)*len(streams)})


def sparse_defect_certificate(n):
    """Polynomial-size false lap with two bad transitions; n is a multiple of four.

    Only the known n-row expansion prefix and a three-cycle are used. Unlike
    reference_certificate, this generator never enumerates the canonical lap.
    This control is not erodible row by row and may fail aggregate filters.
    """
    if type(n) is not int or n < 4 or n % 4:
        raise ValueError("width must be a positive multiple of four")
    prefix = [(n-t,)+(1,)*t+(0,)*(n-t-1) for t in range(n)]
    foreign = explicit_cycle((1, 2, 1, 0)*(n//4), max_sweeps=3)
    repetitions = (catalan_number(n)-n)//3
    grammar = WordGrammar()
    first, second = block_streams(grammar, prefix), block_streams(grammar, foreign)
    roots = {name: grammar.join(root, grammar.power(second[name], repetitions))
             for name, root in first.items()}
    return LapCertificate(n, n+3*repetitions, grammar, roots,
                          {"prefix_rows_from_formula": n, "foreign_cycle_sweeps": 3,
                           "foreign_cycle_gates": 3*(n-1), "certificate_gates": (n+3)*(n-1),
                           "scanned_signal_values": (n+3)*len(roots),
                           "repetitions": repetitions, "canonical_lap_enumerated": False})
