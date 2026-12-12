"""Finite certificates at the wall 21. Run this file to check all masses."""

from binary_mass_retiming import retiming_word_fast
from peak_gap_observe import Wall, observe_step, observed_wall


def _tagged_sweep(x, label):
    """One ordinary sweep with a distinguished extra payload."""
    x = list(x)
    for i in range(len(x)-1):
        a = x[i]
        if i == label and a < 2:
            raise AssertionError("label too small for a uniform branch")
        if a == 1:
            x[i], x[i+1] = x[i+1]+1, 0
            if label == i+1:
                label = i
        elif a >= 2:
            x[i] -= 1
            x[i+1] += 1
    if x[label] < 5:
        raise AssertionError("terminal test could depend on the payload")
    return tuple(x), label


def verify_large_branch():
    """Check that the 790-row residual trace lifts to every mass >=451."""
    root = x = (435, 0, 0, 0, 0)
    period = top = one = 0
    for j in range(790):
        if x[0] < 9 or (j and not any(x[1:-1])):
            raise AssertionError("head guard or root/full-gap exclusion failed")
        period += x[0]+466
        y = retiming_word_fast(x)
        if y[-1] != x[0]-4:
            raise AssertionError("unexpected injection output")
        label = 4
        for _ in range(435):
            y, label = _tagged_sweep(y, label)
        if label != 0:
            raise AssertionError("extra payload did not return to the head")
        x, t, u = observe_step(x, 31, 435)
        if y[0] != x[0]:
            raise AssertionError("the final tail power changed the head")
        top += t
        one += u
    if x != root or (period, top, one) != (478660, 12, 3603):
        raise AssertionError("large-mass trace did not close at expected cost")
    if observed_wall(21, 451) != Wall(period, top, one, 0, None, None):
        raise AssertionError("formula and trace disagree")


def has_portal(mass):
    """Test membership of Z at width 21, without computing the period."""
    if type(mass) is not int or mass < 21:
        raise ValueError("mass at least 21 required")
    return 432 % (mass-8) == 0


def verify_small_masses():
    """Check all the remaining symbolic inputs by exact reduced laps."""
    hits = []
    for mass in range(21, 451):
        result = observed_wall(21, mass)
        if (result.portal_from_o is not None) != has_portal(mass):
            raise AssertionError((mass, result))
        if has_portal(mass):
            hits.append(mass)
            h = 432//(mass-8)
            expected = Wall(mass+920, 12*h+38, 2*h+1, mass-20, 470, mass+469)
            if result != expected:
                raise AssertionError((mass, result))
    return hits


if __name__ == "__main__":
    verify_large_branch()
    print(verify_small_masses())
