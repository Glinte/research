"""Independent changes about the two endpoints of a directed layer path."""

from facilitated_sweep import layers, scheduled


def root_vertex(n, bits):
    """Dyck bits, low position first. Each selected pair travels to the right."""
    size = (n-1)//4
    if n < 1 or len(bits) != size:
        raise ValueError("use floor((n-1)/4) binary choices")
    word = (1 << n)-1
    for j, bit in enumerate(bits):
        if bit:
            word ^= (3 << (n-4*size+1+4*j)) | (3 << (n+1+4*j))
    return word


def endpoint(n):
    """Literal terminal row and idle phase, U=0, V=1."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    z, phase = (0,)*(n-1)+(n,), 0
    schedule = layers(n)
    while True:
        other = scheduled(z, schedule[phase])
        if other == z:
            return z, phase
        z, phase = other, 1-phase


def nonempty(z, phase):
    """List the occupied pairs of an idle layer by their left indices."""
    return tuple(j for j in layers(len(z))[phase] if z[j] >= 2)


def endpoint_vertex(z, phase, bits):
    pairs = nonempty(z, phase)
    if len(bits) != len(pairs):
        raise ValueError("one bit per occupied pair")
    result = list(z)
    for j, bit in zip(pairs, bits):
        if bit:
            result[j+1] += result[j]-1
            result[j] = 1
    return tuple(result)

def packed_endpoint(binary, n):
    """Use layer_clock and its existing cap mode to recover the last state."""
    import json
    from subprocess import check_output
    from paired_layers import lift

    full = json.loads(check_output([binary, str(n)]))
    rows = full["rows"]
    last = json.loads(check_output([binary, str(n), str(rows-1)]))
    word = int(last["row"][::-1], 2)
    if n % 2:
        # Count zeros between changes of prefix parity.
        z = []
        for j in range(2*n):
            if (word ^ (word << 1)) >> j & 1:
                z.append(0)
            else:
                z[-1] += 1
        z = tuple(z)
    else:
        # The final paired row is idle, after the last nonidle U.
        z = lift(word, (n//2-rows+1) % 2)
    period = full["period"]
    phase = (period-1) % 2
    assert scheduled(z, layers(n)[phase]) == z
    assert int(phase and z[-1] == 1) == full["epsilon"]
    return period, full["epsilon"], len(nonempty(z, phase)), z


if __name__ == "__main__":
    from sys import argv

    print("n,period,epsilon,pairs,gaps")
    for arg in argv[2:]:
        width = int(arg)
        p, e, d, state = packed_endpoint(argv[1], width)
        print(width, p, e, d, " ".join(map(str, state)), sep=",", flush=True)
