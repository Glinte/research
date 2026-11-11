"""Finite gate certificates exhausting all unimodal return-kernel widths."""
from dataclasses import dataclass
from unimodal_return_kernel import Kernel, certify_kernel, charge
from snaperz import sweep


KERNEL_PLATEAUS = {1: 1, 2: 2, 3: 1, 4: 6, 8: 16, 16: 436}
CONTACT_BY_RESIDUE = (436, 1, 2, 1, 6, 1, 2, 1, 16, 1, 2, 1, 6, 1, 2, 1)
QUIET_435 = (2, 0, 4, 0, 0, 1, 1, 0, 2, 0, 2, 0, 2, 1, 1, 0)


def classified_kernel(removed):
    """Use the proved all-width classification; no orbit query is hidden."""
    if type(removed) is not int or removed < 1:
        raise ValueError('positive removed width required')
    if removed not in KERNEL_PLATEAUS:
        return None
    return Kernel(removed, KERNEL_PLATEAUS[removed])


def stream(carry, word, work=None):
    """One gate per read symbol; output is shifted one column to the left."""
    out = []
    for value in word:
        if carry == 0:
            out.append(0)
            carry = value
        elif carry == 1:
            out.append(value+1)
            carry = 0
        else:
            out.append(carry-1)
            carry = value+1
        charge(work, 'stream_gates')
    return tuple(out), carry


@dataclass(frozen=True, slots=True)
class AllOneReturn:
    width: int
    clock: int
    prefix: tuple
    block: tuple
    copies: int
    suffix: tuple
    terminal_visits: int = 1

    def at(self, index):
        if type(index) is not int or not 0 <= index < self.width:
            raise ValueError('coordinate outside the compact endpoint')
        if index < len(self.prefix):
            return self.prefix[index]
        index -= len(self.prefix)
        if index < len(self.block)*self.copies:
            return self.block[index % len(self.block)]
        return self.suffix[index-len(self.block)*self.copies]

    def materialize(self, limit):
        if type(limit) is not int or limit < self.width:
            raise ValueError('endpoint exceeds explicit coordinate limit')
        return self.prefix+self.block*self.copies+self.suffix


def all_one_terminal_return(width, work=None):
    """Exact first positive terminal-one return from O_width, at every width.

    The endpoint stays compact even for an arbitrarily large supplied width.
    Prepending the known root expansion gives clock width-1+answer.clock.
    """
    if type(width) is not int or width < 1:
        raise ValueError('positive width required')
    copies, residue = divmod(width, 16)
    clock = CONTACT_BY_RESIDUE[residue]
    if residue == 0:
        first, carry = stream(0, QUIET_435, work)
        block, following = stream(carry, QUIET_435, work)
        assert first[0] == 0 and carry == following == 1
        return AllOneReturn(width, clock, first[1:], block, copies-1, (1,))
    block, suffix = (1,)*16 if copies else (), (1,)*residue
    for _ in range(clock):
        if copies:
            block = sweep(block)
            charge(work, 'endpoint_gates', 15)
        suffix = sweep(suffix)
        charge(work, 'endpoint_gates', residue-1)
    return AllOneReturn(width, clock, (), block, copies, suffix)


def classification_certificate(work=None):
    finite = []
    for r in range(1, 17):
        row = certify_kernel(r, 436, work)
        assert (row['status'] == 'certified') == (r in KERNEL_PLATEAUS)
        contact = row['kernel'].plateau if row['status'] == 'certified' else row['first_contact']
        assert contact == CONTACT_BY_RESIDUE[r % 16]
        if r < 16:
            assert contact+r <= 435
        if row['status'] == 'certified':
            assert row['kernel'] == classified_kernel(r)
        finite.append({'removed': r, 'first_contact': contact,
                       'status': row['status'], 'failed_fall': row.get('failed_fall')})
    b, quiet = (1,)*16, None
    for t in range(1, 437):
        b = sweep(b)
        charge(work, 'quiet_prefix_sweeps')
        charge(work, 'quiet_prefix_gates', 15)
        assert b[-1] == int(t == 436)
        if t == 435:
            quiet = b
    assert quiet == QUIET_435
    prefix, bulk, suffix, rows = quiet, quiet, quiet+(1,), []
    for time in range(436, 444):
        pp, carry = stream(0, prefix, work)
        bb, bulk_exit = stream(carry, bulk, work)
        ss, terminal = stream(carry, suffix, work)
        assert pp[0] == 0 and carry == bulk_exit == 1
        prefix, bulk, suffix = pp[1:], bb, ss+(terminal,)
        rows.append({'time': time, 'prefix': prefix, 'bulk': bulk, 'suffix': suffix,
                     'entry_and_exit_carry': carry,
                     'trailing_zeros': len(suffix)-1-max(i for i, a in enumerate(suffix) if a)})
    expected_prefix = (2, 0, 2, 0, 2, 1, 1, 0)
    expected_bulk = (10,)+(0,)*9+(2, 1, 3, 0, 0, 0)
    assert prefix == expected_prefix and bulk == expected_bulk
    assert suffix == bulk+(9,)+(0,)*8
    assert stream(0, prefix, work)[1] == 1
    exit_checks = []
    for carry in (0, 1):
        _, next_carry = stream(carry, bulk, work)
        final, last = stream(carry, suffix, work)
        final += (last,)
        assert next_carry == 0
        assert final[-8:] == (1,)+(0,)*7
        exit_checks.append({'incoming_carry': carry, 'bulk_exit_carry': next_carry,
                            'suffix_after_step': final})
    return {'finite_widths': finite, 'quiet_block_at_435': quiet,
            'block_at_436': b, 'repeated_block_steps': rows,
            'rise_at_444': exit_checks,
            'all_width_result': KERNEL_PLATEAUS,
            'argument': 'Nonzero residues use quiet 16-blocks; positive multiples >=32 use the repeated-block certificate.'}
