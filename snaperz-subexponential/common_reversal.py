"""Compact all-width certificates and exhaustive small-domain reversor search.

The certificate uses two explicit transitions, not an enumerated period.
The graph search is an audit tool on supplied finite permutations; it is
not a canonical counting algorithm or a way to construct large domains.
"""

from collections import deque


def reversal_certificate(width, interface="sweep_tail"):
    if type(width) is not int or width < 1:
        raise ValueError("positive integer width required")
    if interface not in ("sweep_tail", "gate_tail", "adjacent_gates"):
        raise ValueError("unknown reversal interface")
    if (interface == "gate_tail" and width < 2) or (interface == "adjacent_gates" and width < 3):
        raise ValueError("the requested local gates must exist")
    result = dict(width=width, interface=interface,
                  same_domain_reversal_excluded=width >= 4,
                  root_fixing_reversal_excluded=width >= 3,
                  canonical_period_computed=False)
    if width < 3:
        result["scope"] = "Degenerate small width; the identity reverses these primitives."
        return result
    result.update(unique_gate_cycle_length=width,
                  fixed_cycle_indices=(0, 1), forced_cycle_reflection="b -> (1-b) mod n",
                  forced_root_image_index=1, witness_index=2,
                  forced_witness_image_index=width-1)
    if width >= 4:
        # Sparse coordinate prefixes plus a zero-tail count avoid O(width)
        # allocation, even when width is supplied as a very large integer.
        after = ((1, width-3, 2) if interface == "adjacent_gates"
                 else (1, width-3, 1, 1))
        result.update(witness_prefix=(width-2, 2), witness_zero_tail=width-2,
                      forced_image_prefix=(1, width-1), forced_image_zero_tail=width-2,
                      witness_fixed_by_square=True,
                      image_after_square_prefix=after,
                      image_after_square_zero_tail=width-len(after),
                      forced_image_fixed_by_square=False)
    else:
        result["scope"] = "A common reversor exists, but it must move the root."
    return result


def inverse_permutation(permutation):
    permutation = tuple(permutation)
    if any(type(i) is not int for i in permutation) or sorted(permutation) != list(range(len(permutation))):
        raise ValueError("a permutation of 0,...,size-1 is required")
    inverse = [0] * len(permutation)
    for source, target in enumerate(permutation):
        inverse[target] = source
    return tuple(inverse)


def cycle_lengths(permutation):
    inverse_permutation(permutation)
    lengths = [0] * len(permutation)
    for start in range(len(permutation)):
        if lengths[start]:
            continue
        orbit, state = [], start
        while not orbit or state != start:
            orbit.append(state)
            state = permutation[state]
        for state in orbit:
            lengths[state] = len(orbit)
    return tuple(lengths)


def common_reversors(permutations, root=0):
    """Enumerate every common reversing bijection of a transitive action.

    Once the root image is chosen, C(Ux)=U^-1 C(x) forces every entry.
    Every possible root image is tried. A nontransitive input is rejected,
    not silently classified as having no reversor.
    """
    permutations = tuple(tuple(p) for p in permutations)
    if not permutations or not permutations[0]:
        raise ValueError("nonempty permutation action required")
    size = len(permutations[0])
    if any(len(p) != size for p in permutations) or type(root) is not int or not 0 <= root < size:
        raise ValueError("common domain and valid root required")
    inverses = tuple(inverse_permutation(p) for p in permutations)
    reached, queue = {root}, deque([root])
    while queue:
        state = queue.popleft()
        for p in permutations:
            target = p[state]
            if target not in reached:
                reached.add(target)
                queue.append(target)
    if len(reached) != size:
        raise ValueError("the supplied action must be transitive")
    lengths = tuple(cycle_lengths(p) for p in permutations)
    statistics = dict(domain_size=size, root_images_considered=size,
                      root_images_after_cycle_filter=0, forced_assignments=0,
                      relation_checks=0)
    answers = []
    for root_image in range(size):
        if any(row[root_image] != row[root] for row in lengths):
            continue
        statistics["root_images_after_cycle_filter"] += 1
        forward, backward = [-1] * size, [-1] * size
        forward[root], backward[root_image] = root_image, root
        statistics["forced_assignments"] += 1
        queue, valid = deque([root]), True
        while queue and valid:
            source = queue.popleft()
            image = forward[source]
            for p, inv in zip(permutations, inverses):
                destination, required = p[source], inv[image]
                statistics["relation_checks"] += 1
                if forward[destination] != -1:
                    if forward[destination] != required:
                        valid = False
                        break
                elif backward[required] != -1:
                    valid = False
                    break
                else:
                    forward[destination], backward[required] = required, destination
                    statistics["forced_assignments"] += 1
                    queue.append(destination)
        if valid:
            assert -1 not in forward
            answers.append(tuple(forward))
    return dict(reversors=answers, statistics=statistics)
