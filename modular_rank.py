"""One-sided exact rational rank certificates from a prime field.

Full column rank modulo p proves full column rank over Q. If the augmented
system also has a constant pivot modulo p, Q-inconsistency follows. A modular
contradiction without full coefficient rank proves neither assertion over Q.
"""


class PrimeSystem:
    def __init__(self, variables, prime=65537):
        self.variables = variables
        self.prime = prime
        self.pivots = {}
        self.inconsistent = False
        self.rows = 0

    def add(self, row):
        self.rows += 1
        p = self.prime
        row = {j: value % p for j, value in row.items() if value % p}
        while row:
            j = min(row)
            if j == self.variables:
                # Continue processing later rows: full coefficient rank may
                # only be established after this augmented constant pivot.
                self.inconsistent = True
                return
            if j not in self.pivots:
                inverse = pow(row[j], -1, p)
                self.pivots[j] = {k: value * inverse % p for k, value in row.items()}
                return
            multiplier = row[j]
            for k, value in self.pivots[j].items():
                updated = (row.get(k, 0) - multiplier * value) % p
                if updated:
                    row[k] = updated
                else:
                    row.pop(k, None)

    def certifies_full_rank(self):
        return len(self.pivots) == self.variables

    def certifies_rational_inconsistency(self):
        return self.certifies_full_rank() and self.inconsistent
