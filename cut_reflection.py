"""Contact conjugacy and a sufficient certificate for reflection across a cut.

The contact conjugator is the recursion from ledger section 21. The triangle
conjugator uses only commutation of disjoint gates. See Round 44 for the
all-tail factorization, including the extra prefix sweep in the triangle.
"""

from sixteen_section import is_catalan
from snaperz import sweep


def gate_word(state, indices, *, inverse=False):
    a = list(state)
    for i in indices:
        if inverse:
            if a[i] == 0:
                continue
            if a[i + 1] == 0:
                a[i], a[i + 1] = 1, a[i] - 1
            else:
                a[i] += 1
                a[i + 1] -= 1
        elif a[i] == 1:
            a[i], a[i + 1] = a[i + 1] + 1, 0
        elif a[i] > 1:
            a[i] -= 1
            a[i + 1] += 1
    return tuple(a)


def opposite(state):
    return gate_word(state, range(len(state) - 2, -1, -1))


def inverse_sweep(state):
    return gate_word(state, range(len(state) - 2, -1, -1), inverse=True)


def inverse_opposite(state):
    return gate_word(state, range(len(state) - 1), inverse=True)


def contact_conjugator(state):
    """F(p||q)=F(p)||F(q); F(Prim(b))=Prim(opposite(F(b)))."""
    if len(state) <= 1:
        return tuple(state)
    mass = 0
    for k, value in enumerate(state, 1):
        mass += value
        if mass == k and k < len(state):
            return contact_conjugator(state[:k]) + contact_conjugator(state[k:])
    inner = (state[0] - 1,) + tuple(state[1:-1])
    image = opposite(contact_conjugator(inner))
    return (image[0] + 1,) + image[1:] + (0,)


def triangle(state, *, inverse=False):
    word = [j for i in range(len(state) - 2) for j in range(i, -1, -1)]
    return gate_word(state, reversed(word) if inverse else word, inverse=inverse)


def reflection(state):
    """K=C^-1 F, so K A=A^-1 K by the two conjugacies.

    This definition does not use an orbit. Round 46 proves root anchoring
    at every length; no global uniqueness claim is needed.
    """
    if not is_catalan(state):
        raise ValueError("a nonempty Catalan state is required")
    return triangle(contact_conjugator(tuple(state)), inverse=True)


def certify_cut(prefix, tail_length, forward_steps):
    """Certify A^d K(P||Q)=P' || A^d K(Q) for EVERY Q in C_r.

    Only the fixed prefix is evaluated. A failed sufficient condition says
    nothing about whether a different factorization might exist.
    """
    if (not is_catalan(prefix) or type(tail_length) is not int or tail_length < 1
            or type(forward_steps) is not int or forward_steps < 0):
        raise ValueError("Catalan prefix, positive tail length, nonnegative time required")
    u = contact_conjugator(tuple(prefix))
    for j in range(tail_length):
        u = inverse_opposite(u)
        # r-1 rows cross the cut; the r-th row ends just before it.
        if j < tail_length - 1 and u[-1] != 0:
            raise ValueError("inverse triangle can couple across this cut")
    reflected_prefix = triangle(u, inverse=True)
    u = reflected_prefix
    for _ in range(forward_steps):
        u = sweep(u)
        if u[-1] != 0:
            raise ValueError("forward sweep can couple across this cut")
    return {"reflected_prefix": reflected_prefix, "final_prefix": u,
            "inverse_boundary_checks": tail_length - 1,
            "forward_boundary_checks": forward_steps}


def certify_transported_cut(prefix, extra_steps=0):
    """Certify a reflection cut at time r-1+extra_steps for EVERY tail length r.

    The gate-word identity A_(m+r)^(r-1) C_(m+r)^-1 splits at m
    without a boundary condition. Its prefix operator is A_m^-1 C_m^-1.
    Only the additional forward sweeps need zero-boundary checks.
    See Round 46 for the word cancellation proof.
    """
    if (not is_catalan(prefix) or type(extra_steps) is not int
            or extra_steps < 0):
        raise ValueError("Catalan prefix and nonnegative extra time required")
    initial = inverse_sweep(reflection(tuple(prefix)))
    u = initial
    for _ in range(extra_steps):
        u = sweep(u)
        if u[-1] != 0:
            raise ValueError("extra forward sweep can couple across this cut")
    return {"initial_prefix": initial, "final_prefix": u,
            "forward_boundary_checks": extra_steps}


def transported_reflection(prefix, tail, extra_steps=0):
    """Compute A^(r-1+extra_steps) K(prefix||tail) using the certified cut."""
    if not is_catalan(tail):
        raise ValueError("a nonempty Catalan tail is required")
    proof = certify_transported_cut(prefix, extra_steps)
    u = reflection(tuple(tail))
    for _ in range(len(tail) - 1 + extra_steps):
        u = sweep(u)
    return proof["final_prefix"] + u
