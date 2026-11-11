"""An exact nested Q-free passage with a quadratic lap clock."""

from fractions import Fraction
from functools import lru_cache

from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_symbolic import add, compile_domain, const, multiply, poly, scale


def substitute(polynomial, replacements):
    answer = {}
    for monomial, coefficient in polynomial.items():
        term = const(coefficient)
        for index in monomial:
            term = multiply(term, replacements[index])
        answer = add(answer, term)
    return answer


@lru_cache(maxsize=1)
def certificate():
    verify_drifts()
    first_box = ((1, 1), (9, 9), (1, 1), (17, None), (14, None), (27, None))
    second_box = ((1, 1), (9, 9), (1, 1), (16, None), (34, None), (8, None))
    first, work_first = compile_domain(first_box, {3: 1, 4: 2, 5: 3}, modulus=4,
                                       target='F9', use_three=False)
    second, work_second = compile_domain(second_box, {3: 0, 4: 2, 5: 0}, modulus=4,
                                         target='F9', use_three=False)
    if len(first) != 1 or len(second) != 1:
        raise AssertionError('unexpected parameter-rotation branching')
    first, second = first[0], second[0]
    target_first = ((-1, 1), (-1, 9), (-1, 1), (4, 2), (5, 7), (3, -9))
    target_second = ((-1, 1), (-1, 9), (-1, 1), (5, 9), (3, 2), (4, -11))
    if first.tail != target_first or second.tail != target_second:
        raise AssertionError('false parameter rotation endpoint')
    # First endpoint meets the complete second domain and its residues:
    # C+2>=16 is 0 mod 4; D+7>=34 is 2 mod 4; A-9>=8 is 0 mod 4.
    for (index, offset), (low, high) in zip(first.tail, second_box):
        image_low = offset + (first_box[index][0] if index >= 0 else 0)
        image_high = (None if index >= 0 and first_box[index][1] is None
                      else offset + (first_box[index][1] if index >= 0 else 0))
        if image_low < low or high is not None and (image_high is None or image_high > high):
            raise AssertionError('first rotation leaves the next guard')
    first_residues = {3: 1, 4: 2, 5: 3}
    for i, expected in ((3, 0), (4, 2), (5, 0)):
        index, offset = first.tail[i]
        if (first_residues[index] + offset) % 4 != expected:
            raise AssertionError('first rotation has wrong next residue')
    replacements = [poly(first_box, value) for value in first.tail]
    clock = add(first.clock, substitute(second.clock, replacements))
    visits = add(first.visits, substitute(second.visits, replacements))
    returns = add(first.returns, substitute(second.returns, replacements))
    mass8 = add(*(poly(first_box, (i, 0)) for i in range(6)), const(9))
    r1 = scale(add(poly(first_box, (3, 0)), scale(poly(first_box, (4, 0)), 2),
                   scale(poly(first_box, (5, 0)), 2), const(41)), Fraction(1, 4))
    mass8_second = add(*(poly(second_box, (i, 0)) for i in range(6)), const(9))
    r2 = scale(add(poly(second_box, (5, 0)), const(8)), Fraction(1, 4))
    if (first.clock != add(multiply(r1, mass8), const(6))
            or first.visits != add(scale(r1, 5), const(1))
            or first.returns != add(scale(r1, 8), const(-10))
            or second.clock != add(multiply(r2, mass8_second), const(-4))
            or second.visits != add(scale(r2, 5), const(-1))
            or second.returns != add(scale(r2, 8), const(-2))):
        raise AssertionError('false factored rotation weights')
    expected_clock = scale(add(multiply(mass8, mass8), const(4)), Fraction(1, 2))
    if (clock != expected_clock or visits != scale(mass8, Fraction(5, 2))
            or returns != add(scale(mass8, 4), const(-12))):
        raise AssertionError('false nested-lap weights')
    return dict(first=work_first, second=work_second,
                endpoint='F(A,C+4,D-4)', clock='((M+8)^2+4)/2',
                terminal_visits='5(M+8)/2', head_one_returns='4M+20')


def transfer(a, c, d):
    """Advance physical (1,1,9,1,a,c,d) by all outer laps until d=23."""
    if (any(type(value) is not int for value in (a, c, d))
            or a < 17 or c < 14 or d < 27 or (a % 4, c % 4, d % 4) != (1, 2, 3)):
        raise ValueError('A>=17,C>=14,D>=27 with residues (1,2,3) modulo four required')
    repetitions, mass = (d - 23) // 4, a + c + d + 12
    return dict(endpoint=(1, 1, 9, 1, a, c + 4*repetitions, 23),
                elapsed=repetitions * ((mass+8)**2 + 4) // 2,
                terminal_visits=repetitions * 5 * (mass+8) // 2,
                head_one_returns=repetitions * (4*mass+20))


if __name__ == '__main__':
    import json
    print(json.dumps(certificate(), indent=2))
