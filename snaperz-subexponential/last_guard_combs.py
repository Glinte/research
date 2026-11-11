"""Exact growing-width cycles for the sweep with only its final guard.

This modified permutation is not the ordinary Snaperz sweep A_n. The
certified family consists of the orbits of (n-sum(b), b, 0, 0), b binary.
"""


def catalan(state):
    x = tuple(state)
    if not x or any(type(a) is not int or a < 0 for a in x):
        raise ValueError("a nonempty Catalan state is required")
    surplus = 0
    for a in x:
        surplus += a - 1
        if surplus < 0:
            raise ValueError("negative Catalan prefix surplus")
    if surplus:
        raise ValueError("mass must equal width")
    return x


def charge(work, key, amount=1):
    if work is not None:
        work[key] = work.get(key, 0) + amount


def seed(bits):
    bits = tuple(bits)
    if any(type(b) is not int or b not in (0, 1) for b in bits):
        raise ValueError("a binary word of integer bits is required")
    n = len(bits) + 3
    return (n - sum(bits),) + bits + (0, 0)


def is_seed(state):
    return (len(state) >= 3 and state[0] >= 3 and state[-2:] == (0, 0)
            and all(a in (0, 1) for a in state[1:-2]))


def step(state, work=None):
    """Q=S_last O, using the independently proved contour rotation."""
    x = catalan(state)
    word = "".join("1" * a + "0" for a in x)
    height = 0
    for end, bit in enumerate(word):
        height += 1 if bit == "1" else -1
        if height == 0:
            break
    rotated = word[1:end] + "1" + word[end + 1:] + "0"
    if rotated[-4:] == "0010":
        rotated = rotated[:-4] + "0100"
    elif rotated[-4:] == "0100":
        rotated = rotated[:-4] + "0010"
    charge(work, "modified_sweeps")
    charge(work, "encoded_input_bits", len(word))
    charge(work, "matching_prefix_bits", end + 1)
    return tuple(map(len, rotated.split("0")[:-1]))


def classify(state, work=None):
    """Recognize the entire certified union in at most 2n-2 sweeps.

    Return its unique binary source and current phase, or None. Failure
    to belong to this family is not a claim of a long or difficult cycle.
    """
    x = catalan(state)
    n = len(x)
    if n < 3:
        raise ValueError("the comb family starts at width three")
    period = 2 * n - 1
    current = x
    for elapsed in range(period):
        charge(work, "seed_tests")
        if is_seed(current):
            return dict(width=n, source=current, bits=current[1:-2],
                        phase=(-elapsed) % period, period=period,
                        terminal_visits=current[0] - 1,
                        discovery_sweeps=elapsed)
        if elapsed + 1 < period:
            current = step(current, work)
    return None


def prefix_visits(head, period, time):
    """Visits at source-anchored input times [0,time)."""
    if type(time) is not int or time < 0:
        raise ValueError("a nonnegative integer time is required")
    laps, remainder = divmod(time, period)
    return laps * (head - 1) + max(0, min(remainder, head + 1) - 2)


def evaluate(state, time, work=None):
    """Exact Q endpoint and terminal count, or an explicit outside status.

    At most 4n-4 modified sweeps are evaluated, independently of time.
    Integer arithmetic is charged at the actual time and count bit lengths.
    No original Snaperz pulse count is returned by this modified-model API.
    """
    if type(time) is not int or time < 0:
        raise ValueError("a nonnegative integer time is required")
    orbit = classify(state, work)
    if orbit is None:
        return dict(status="outside_certified_family")
    source, phase, period = orbit["source"], orbit["phase"], orbit["period"]
    endpoint = source
    for _ in range((phase + time) % period):
        endpoint = step(endpoint, work)
    count = (prefix_visits(source[0], period, phase + time)
             - prefix_visits(source[0], period, phase))
    return dict(status="complete", endpoint=endpoint, elapsed=time,
                terminal_visits=count, terminal_parity=count % 2, orbit=orbit)
