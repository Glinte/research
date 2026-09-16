"""Constant-state-storage scalar pulse counter for performance comparisons.

Count one root lap in place. If needed, replay half a lap for the midpoint.
The orbit list used by snaperz.reference_count is unnecessary here.
"""

import time


def _advance(a):
    for i in range(len(a) - 1):
        if a[i] == 1:
            a[i], a[i + 1] = a[i + 1] + 1, 0
        elif a[i] >= 2:
            a[i] -= 1
            a[i + 1] += 1


def streaming_count(n, *, timeout=None):
    if type(n) is not int or n < 1 or (timeout is not None and timeout <= 0):
        raise ValueError("positive length and timeout required")
    started = time.monotonic()
    root = [n] + [0] * (n - 1)
    a = root.copy()
    work = 0

    def step():
        nonlocal work
        if (timeout is not None and work % 256 == 0
                and time.monotonic() - started > timeout):
            raise TimeoutError
        _advance(a)
        work += 1

    try:
        period = 0
        while True:
            step()
            period += 1
            # Nonnegative total mass n makes this equivalent to the whole root.
            if a[0] == n:
                break
        epsilon = 0
        if period % 2 == 0:
            a[:] = root
            for _ in range(period // 2):
                step()
            epsilon = int(a[-1] > 0)
        result = {"status": "verified", "period": period, "epsilon": epsilon,
                  "pulses": (1 + epsilon) * period - n + 1}
    except TimeoutError:
        result = {"status": "time_limit"}
    result.update({"length": n, "sweep_evaluations": work,
                   "elapsed_seconds": time.monotonic() - started})
    return result
