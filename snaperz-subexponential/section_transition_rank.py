"""Universal exchange and section-transition rank witnesses in every bit order.

Root-prefix exchange embeds a linear-time ordinary power. A sufficiently
long positive buffer preserves the transported 2/3 data under the fixed
post-sweeps in F=P^d A^q E. Erodibility and canonical membership of these
full-domain witnesses are not asserted.
"""

from arithmetic_return_family import Family, sweep_power, tail_power, work_ledger
from bit_layout_rank import encode_pair, route_for_cut
from layout_independent_rank import witness as transport_witness
from physical_power_rank import is_catalan
from snaperz import sweep


def exchange_embedding(state, power):
    """E(R_(k+1)||y)=1^k || A(1||A^k y), with explicit power work."""
    if type(power) is not int or power < 0 or not is_catalan(state):
        raise ValueError('Catalan state and nonnegative integer power required')
    state = tuple(state)
    head = power+1
    source = (head,)+(0,)*power+state
    after = state
    for _ in range(power):
        after = sweep(after)
    target = (1,)*power+sweep((1,)+after)
    return {'input': source, 'output': target, 'embedded_power': power,
            'inner_width': len(state), 'width': len(source),
            'formula_sweeps': power+1,
            'formula_gate_evaluations': power*max(0, len(state)-1)+len(state)}


def configuration(corridor, d=0, q=0, padding=0):
    if type(corridor) is not int or corridor < 1:
        raise ValueError('positive integer corridor required')
    if any(type(v) is not int or v < 0 for v in (d, q, padding)):
        raise ValueError('nonnegative integer post-sweep counts and padding required')
    total = d+q
    power = 5*corridor+2*total+1
    head = power+1
    inner_width = 4*power+11*corridor+16+padding
    width = inner_width+head
    start = head+power+7
    bits = width.bit_length()
    # First group: output data in the left corridor. Second: input data
    # in the right corridor. The actual route is chosen after the cut.
    marked = (tuple(width*bits+(start+i)*bits for i in range(corridor))
              + tuple((start+j)*bits for j in range(corridor, 2*corridor)))
    return {'corridor': corridor, 'd': d, 'q': q, 'padding': padding,
            'power': power, 'input_head': head, 'common_step_clock': head+total,
            'inner_width': inner_width, 'width': width, 'window_start': start,
            'cell_bits': bits, 'variable_count': 2*width*bits,
            'marked_variables': marked}


def parameters_for_width(width, d=0, q=0):
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    if any(type(v) is not int or v < 0 for v in (d, q)):
        raise ValueError('nonnegative integer post-sweep counts required')
    overhead = 10*(d+q)+22
    corridor = (width-overhead)//36
    if corridor < 1:
        raise ValueError('width below the certified construction range')
    config = configuration(corridor, d, q, width-(36*corridor+overhead))
    assert config['width'] == width
    return config


def encoded_witness(config, cut, signature=None):
    route = route_for_cut(config, cut)
    base = transport_witness(config['corridor'], route['mask'], signature,
                             config['power'], config['padding'])
    k, head = config['power'], config['input_head']
    source = (head,)+(0,)*k+base['target']
    exchanged = (1,)*k+sweep((1,)+base['source'])
    post_work = work_ledger()
    target = tail_power(sweep_power(exchanged, config['q'], post_work), config['d'], post_work)
    start, m = config['window_start'], config['corridor']
    assert len(source) == len(target) == config['width']
    assert is_catalan(source) and is_catalan(target)
    assert source[start+route['shift']:start+route['shift']+m] == base['data']
    assert exchanged[start:start+m] == target[start:start+m] == base['data']
    return {'config': config, 'route': route, 'signature': base['signature'],
            'input': source, 'output': target, 'word': encode_pair(source, target),
            'input_side': 1-route['source_side'], 'signature_sites': base['signature_sites'],
            'identity_size': base['identity_size'],
            'constructor_work': {'inverse_sweeps': k,
                                 'inverse_flux_evaluations': k*(config['inner_width']-1),
                                 'wrapper_sweep_gate_evaluations': config['inner_width'],
                                 'post_sweeps': post_work}}


def verify(record):
    work = work_ledger()
    config = record['config']
    actual, clock = Family(config['d'], config['q']).step(record['input'], work)
    assert actual == record['output']
    assert clock == config['common_step_clock']
    return work


def natural_cut(config):
    """Both input and output bits before the middle of the physical corridor."""
    cells = config['window_start']+config['corridor']
    n, bits = config['width'], config['cell_bits']
    return frozenset(role*n*bits+cell*bits+bit
                     for role in (0, 1) for cell in range(cells) for bit in range(bits))
