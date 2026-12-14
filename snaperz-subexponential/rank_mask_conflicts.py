"""Best of an amount prediction and a last-site prediction per context."""

from collections import Counter, defaultdict


def predict(records):
    """Records are (context, amount, last_site) on eligible ticks only.

    Return a prediction table and the minimum number of wrong records.
    Each prediction is (0, amount) or (1, last_site).
    """
    votes = defaultdict(Counter)
    count = 0
    for context, amount, last in records:
        votes[context][0, amount] += 1
        votes[context][1, last] += 1
        count += 1
    table = {}
    for context, ballot in votes.items():
        ((tag, wins),) = ballot.most_common(1)
        table[context] = tag
        count -= wins
    return table, count
