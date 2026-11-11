"""Capped numeric execution for differential checks of boundary-rule compilers.

Every jump is exact on its guard. A failed cap gives no return answer;
no uniform coverage theorem for arbitrary inputs is asserted here.
"""

from collections import Counter

from four_cell_dynamics import checked_word, section_prefix, section_return
from seven_boundary_outer_transfer import transfer as outer_transfer
from seven_boundary_three_transfer import checked_lower as checked_three_lower, transfer as three_transfer
from seven_boundary_corner_transfers import four_unit_transfer, six_unit_transfer, front_transfer


def first_return(b, a, c, work=None, *, cap=2048, thin_lower=8, three_lower=12, extra_transfers=False):
    checked_three_lower(three_lower)
    if type(extra_transfers) is not bool:
        raise ValueError('extra_transfers must be boolean')
    z = checked_word((1, b, 1, a, c, 1))
    if type(cap) is not int or cap < 1:
        raise ValueError('positive operation cap required')
    if type(thin_lower) is not int or thin_lower not in (2, 8):
        raise ValueError('thin transfer lower bound must be 2 or 8')
    mass, elapsed, visits, returns = sum(z)+1, 0, 0, 0
    work = Counter() if work is None else work
    for operation in range(cap + 1):
        if operation and z[0] == z[2] == z[5] == 1:
            work['operations'] = operation
            return dict(endpoint=(1,)+z, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)
        if operation == cap:
            break
        if (z[:3] == (1, 9, 1) and z[3] >= 17 and z[4] >= 14 and z[5] >= 27
                and tuple(value % 4 for value in z[3:]) == (1, 2, 3)):
            jump = outer_transfer(*z[3:])
            z = jump['endpoint'][1:]
            elapsed += jump['elapsed']; visits += jump['terminal_visits']; returns += jump['head_one_returns']
            work['outer_jumps'] += 1
        elif z[0] == z[2] == 1 and (z[1] == 2 or z[1] >= 6) and z[3] >= 2 and z[4] >= 4 and z[5] >= 4:
            repetitions, residue = divmod(z[5], 4)
            z = (1, z[1]+4*repetitions, 1, z[3], z[4], residue)
            elapsed += repetitions * (mass+8)
            visits += 5*repetitions - int(residue <= 1)
            returns += 8*repetitions
            work['wide_jumps'] += 1
        elif z[0] == z[2] == 1 and z[1] >= 3 and z[3] >= thin_lower and z[4] == 2 and z[5] >= 2:
            repetitions = z[5]-1
            elapsed += repetitions * (mass+8)
            visits += 8*repetitions + int(z[1] == 3)-1
            returns += 6*repetitions
            z = (1, z[1]+repetitions, 1, z[3], 2, 1)
            work['thin_jumps'] += 1
        elif z[0] == 1 and z[1] >= 7 and z[2:4] == (2, 2) and z[4] >= 10 and z[5] >= three_lower:
            jump = three_transfer(z[1], z[4], z[5], c_lower=three_lower)
            z = jump['endpoint'][1:]
            elapsed += jump['elapsed']; visits += jump['terminal_visits']; returns += jump['head_one_returns']
            work['three_jumps'] += 1
        elif extra_transfers and z[0] == z[2] == z[4] == 1 and z[1] >= 2 and z[3] in (2, 3) and z[5] >= 4:
            jump = four_unit_transfer(z[1], z[3], z[5])
            z = jump['endpoint'][1:]
            elapsed += jump['elapsed']; visits += jump['terminal_visits']; returns += jump['head_one_returns']
            work['four_unit_jumps'] += 1
        elif extra_transfers and z[0] == z[4] == 1 and z[1] >= 9 and z[2] == 3 and z[3] >= 3 and z[5] == 0:
            jump = six_unit_transfer(z[1], z[3])
            z = jump['endpoint'][1:]
            elapsed += jump['elapsed']; visits += jump['terminal_visits']; returns += jump['head_one_returns']
            work['six_unit_jumps'] += 1
        elif (extra_transfers and z[0] >= 9 and z[1] == 0 and z[2] in (1, 2) and z[3:5] == (3, 1)
              and z[5] >= (13 if z[2] == 1 else 10)):
            jump = front_transfer(z[0], z[5], z[2])
            z = jump['endpoint'][1:]
            elapsed += jump['elapsed']; visits += jump['terminal_visits']; returns += jump['head_one_returns']
            work['front_jumps'] += 1
        else:
            visits += section_prefix(z, z[0]+1, work)
            z, duration = section_return(z, work)
            elapsed += duration; returns += 1
            work['explicit_T_steps'] += 1
    raise RuntimeError('boundary-return operation cap exceeded; no answer supplied')
