"""Static block inventories, without a claim of autonomous dynamics.

A block consists of a positive occupancy a followed by length-1 zeros.
Inventories forget the order of these blocks. Every inventory with equal
total mass and length has a Catalan realization by cyclic rotation.
"""

from collections import Counter

from snaperz import sweep


def inventory(state):
    """Return sorted (mass, length, multiplicity) triples."""
    if any(type(a) is not int or a < 0 for a in state):
        raise ValueError('nonnegative integer occupancies required')
    if not state:
        return ()
    if not state[0]:
        raise ValueError('a nonempty word must start with a positive entry')
    counts = Counter()
    mass, length = state[0], 1
    for value in state[1:]:
        if value:
            counts[mass, length] += 1
            mass, length = value, 1
        else:
            length += 1
    counts[mass, length] += 1
    return tuple((a, length, count)
                 for (a, length), count in sorted(counts.items()))


def packed_inventory(triples):
    """Collision-free unsigned base-128 encoding; not a probabilistic hash."""
    out = bytearray()
    for triple in triples:
        for value in triple:
            if type(value) is not int or value <= 0:
                raise ValueError('positive integer inventory entries required')
            while value >= 128:
                out.append((value & 127) | 128)
                value >>= 7
            out.append(value)
    return bytes(out)


def realize(triples):
    """Construct a Catalan arrangement in time proportional to its length."""
    packed_inventory(triples)  # validate the integer entries
    blocks = [(a, length) for a, length, count in triples
              for _ in range(count)]
    if sum(a-length for a, length in blocks):
        raise ValueError('total mass must equal total length')
    height = minimum = cut = 0
    for i, (a, length) in enumerate(blocks, 1):
        height += a-length
        if height < minimum:
            minimum, cut = height, i
    blocks = blocks[cut:] + blocks[:cut]
    return tuple(value for a, length in blocks
                 for value in (a,) + (0,)*(length-1))


def inventory_counts(max_width):
    """Exact diagonal coefficients of product_(a,l>=1) (1-u^a v^l)^-1.

    All coefficients up to (max_width,max_width) are constructed. The
    reported additions charge the dense O(max_width^4) dynamic program.
    This counts inventories, not canonical states or their arrangements.
    """
    if type(max_width) is not int or max_width < 0:
        raise ValueError('nonnegative integer width required')
    table = [[0]*(max_width+1) for _ in range(max_width+1)]
    table[0][0] = 1
    additions = 0
    for a in range(1, max_width+1):
        for length in range(1, max_width+1):
            for mass in range(a, max_width+1):
                source, target = table[mass-a], table[mass]
                for width in range(length, max_width+1):
                    target[width] += source[width-length]
                    additions += 1
    return dict(counts=[table[n][n] for n in range(max_width+1)],
                coefficient_additions=additions,
                allocated_coefficients=(max_width+1)**2)


def canonical_census(width, max_sweeps):
    """Traverse a bounded root orbit and count exact inventory fibres.

    This is a diagnostic, not a faster counter. A budget expiration yields
    only observed multiplicities; it must not be used as an upper bound.
    """
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError('positive integer sweep budget required')
    root = (width,) + (0,)*(width-1)
    state, visits, largest = root, 0, 0
    counts = {}
    key_bytes = blocks_read = collision_pairs = 0
    witness = None
    for elapsed in range(1, max_sweeps+1):
        triples = inventory(state)
        blocks_read += sum(count for _, _, count in triples)
        key = packed_inventory(triples)
        before = counts.get(key, 0)
        collision_pairs += before
        if not before:
            key_bytes += len(key)
        counts[key] = multiplicity = before+1
        if multiplicity > largest:
            largest = multiplicity
            witness = dict(phase=elapsed-1, state=state, inventory=triples)
        visits += state[-1]
        state = sweep(state)
        if state == root:
            break
    complete = state == root
    epsilon = (visits % 2 if width > 1 else 0) if complete else None
    return dict(width=width, complete=complete,
                period=elapsed if complete else None,
                terminal_visits=visits if complete else None,
                epsilon=epsilon,
                pulses=(1+epsilon)*elapsed-width+1 if complete else None,
                distinct_observed_inventories=len(counts),
                pairs_with_same_inventory=collision_pairs,
                max_observed_multiplicity=largest,
                maximum_is_certified=complete,
                last_new_maximum=witness,
                work=dict(sweeps=elapsed, gates=elapsed*(width-1),
                          inventory_coordinates=elapsed*width,
                          blocks_read=blocks_read,
                          retained_keys=len(counts), retained_key_bytes=key_bytes))
