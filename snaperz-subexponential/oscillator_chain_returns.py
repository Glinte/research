"""Two exact local returns in a one-unit perturbation of three-cycles.

The supplied bit code fixes the first block's phase to zero. No rule for
prefix 11 is claimed. The independently checked constant trajectories
certify that both implemented rules isolate their entire suffix.
"""

from bounded_three import shield_block


MACROS = (
    dict(name='zero', incoming=(0,), outgoing=(1,), clock=23,
         phases=(0,0), next_phases=(0,2)),
    dict(name='one_zero', incoming=(1,0), outgoing=(0,1), clock=297,
         phases=(0,2,2), next_phases=(0,0,2)),
)


def phase_prefix(phases):
    word = sum((shield_block(5,p) for p in phases), ())
    return (word[0]+1,)+word[1:]


def encode(bits):
    bits = tuple(bits)
    if any(type(b) is not int or b not in (0,1) for b in bits):
        raise ValueError('a binary relative-phase word is required')
    phases = [0]
    for bit in bits:
        phases.append((phases[-1]+2*bit) % 3)
    return phase_prefix(phases)+(0,)


def decode(state):
    """Recognize the whole phase-zero section, including nonbinary differences.

    Return (phase_tuple, difference_tuple), or None. Difference one is
    retained so an experimental escape cannot be hidden by the decoder.
    """
    state = tuple(state)
    if (len(state) < 6 or (len(state)-1) % 5 or state[0] != 3
            or state[-1] != 0):
        return None
    q = (state[0]-1,)+state[1:-1]
    lookup = {shield_block(5,p):p for p in range(3)}
    phases = tuple(lookup.get(q[j:j+5]) for j in range(0,len(q),5))
    if None in phases:
        return None
    return phases, tuple((b-a) % 3 for a,b in zip(phases,phases[1:]))


def local_return(bits):
    """Exact first phase-zero return, or None for the unresolved guard."""
    bits = tuple(bits)
    if any(type(b) is not int or b not in (0,1) for b in bits):
        raise ValueError('a binary relative-phase word is required')
    for macro in MACROS:
        size = len(macro['incoming'])
        if bits[:size] == macro['incoming']:
            return dict(endpoint=macro['outgoing']+bits[size:],
                        elapsed=macro['clock'], terminal_visits=0,
                        terminal_parity=0, literal_sweeps=0,
                        macro=macro['name'])
    return None
