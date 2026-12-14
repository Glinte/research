"""Check the sparse diagonal differences and their shifted replay."""

from itertools import accumulate, pairwise

from rank_mask_diagonals import minimum, path_values
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def test_sparse_replay():
    for n in range(3, 17):
        rows = lap(n)
        masks = list(map(collisions, rows))
        p = len(rows)
        last = [2*n*n]*p
        for b in range(n//2+1):
            stream = []
            for t in range(p):
                values = [max(0, minimum(masks, j, -t-j, b)-1)
                          for j in range(n+1)]
                diff = [y-x for x, y in pairwise(values)]
                cost = sum(map(abs, diff))
                assert min(diff) >= -1
                assert cost <= 2*max(0, n-2*b-1)
                if n % 2 == t % 2 == 0:
                    assert not cost
                assert cost <= last[t]
                last[t] = cost
                recovered = list(accumulate(diff, initial=0))
                assert recovered == values
                stream.append(recovered)
                for j in range(1, n):
                    assert min(recovered[j-1:j+2]) == max(
                        0, minimum(masks, j, -t-j, b+1)-1
                    )
            assert 3*(2*b+1)*sum(last) <= 2*n*p
            for t, row in enumerate(rows):
                for i in range(1, n):
                    if not masks[t] >> i & 1:
                        amounts = path_values(rows, i, t, b)
                        v = stream[(t+n-sum(row[:i])-i) % p][i]
                        assert v == max(0, min(amounts or (0,))-1)
