"""Constructive constraints on exact autonomous factors of occupancy support.

The controlled paths resample the occupancies after each support transition.
They are proof witnesses, NOT trajectories or a fast-forwarding algorithm.
Erodibility follows from root-cone and root-append closure, not a search.
See support-factor-obstruction.md for the all-width theorem.
"""

from snaperz import sweep


JOINT_SUPPORT_PREFIXES = frozenset({
    (1, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 0),
    (1, 1, 1, 1), (1, 0, 1, 0),
})


def support(state):
    return tuple(int(a > 0) for a in state)


def leading_run(state):
    """Number of initial positive cells, including the all-positive case."""
    return next((i for i, a in enumerate(state) if a == 0), len(state))


def controlled_completion(mask):
    """An erodible Catalan completion whose next leading run is one longer.

    The all-one mask is completed by the all-one state instead. Every mask
    with a joint-root-color prefix is completed inside both root colors.
    Construction uses linear time and storage and no dynamics evaluation.
    """
    mask = tuple(mask)
    if not mask or mask[0] != 1 or any(a not in (0, 1) for a in mask):
        raise ValueError("a nonempty binary support with initial one is required")
    n, ell = len(mask), leading_run(mask)
    if ell == n:
        return (1,) * n
    end = ell
    while end < n and mask[end] == 0:
        end += 1
    gap = end - ell
    # This first block is A^(ell-1) R_(ell+gap), hence erodible.
    state = [gap + 1] + [1] * (ell - 1) + [0] * gap
    # Every remaining 10* block is filled by a root of the same width.
    start = end
    while start < n:
        end = start + 1
        while end < n and mask[end] == 0:
            end += 1
        state.extend([end - start] + [0] * (end - start - 1))
        start = end
    return tuple(state)


def controlled_path(mask):
    """Support-graph path to all ones; resamples, not a physical trajectory."""
    mask = support(controlled_completion(mask))  # validates the input
    path = [mask]
    while leading_run(mask) < len(mask):
        mask = support(sweep(controlled_completion(mask)))
        path.append(mask)
    return tuple(path)


def forcing_witnesses(width, joint_colors=False):
    """Two root concatenations forcing coprime latent-cycle divisors.

    Their leading runs fall from 2 and m to 1, where m=3 or 5. Together
    with the completion paths they force F^2(q)=F^m(q)=q, hence F(q)=q.
    """
    m = 5 if joint_colors else 3
    if width < m:
        raise ValueError(f"width must be at least {m}")
    a = (1, width - 1) + (0,) * (width - 2)
    b = (1,) * (m - 1) + (width - m + 1,) + (0,) * (width - m)
    return a, b
