"""Exact small-path checks for the count and the prescribed sweep."""
from collections import Counter
from itertools import product
from math import log, pi

STEPS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def path(increments):
    x = y = 0
    sites = [(x, y)]
    for dx, dy in increments:
        x += dx
        y += dy
        sites.append((x, y))
    return sites


def eligible_count(visits, offsets, threshold):
    return sum(n >= threshold and
               all((x + u, y + v) not in visits for u, v in offsets)
               for (x, y), n in visits.items())


def discovery_check():
    patterns = (((1, 0),), ((2, 1),), ((1, 0), (2, 0)),
                ((2, 0), (-2, 0)), ((0, 1), (2, -1), (-1, 1)))
    n = 7
    for offsets in patterns:
        past = []
        futures = []
        direct = [0] * 4
        for length in range(n + 1):
            safe_past = 0
            safe_future = [0] * 4
            for increments in product(STEPS, repeat=length):
                sites = path(increments)
                visits = Counter(sites)
                avoids = all(h not in visits for h in offsets)
                local = visits[0, 0]
                safe_past += avoids and local == 1
                for k in range(1, 5):
                    safe_future[k-1] += avoids and local >= k
                    if length == n:
                        direct[k-1] += eligible_count(visits, offsets, k)
            past.append(safe_past)
            futures.append(safe_future)
        for k in range(4):
            split = sum(past[i] * futures[n-i][k] for i in range(n + 1))
            assert split == direct[k], (offsets, k+1, split, direct[k])
    print("First-discovery formula agrees for 20 integer counts over all 4^7 paths.")


def sweep_check():
    # A small deterministic window. Check the monotonic witness implication on
    # all paths, with two distinct offsets used at successive assigned times.
    n = 3
    offsets = ((2, 0), (1, 1))
    witnessed = 0
    for inc in product(STEPS, repeat=2*n):
        sites = path(inc)
        past = Counter(sites[:n+1])
        whole = set(sites)
        x, y = max(past, key=past.get)
        for i, (u, v) in enumerate(offsets):
            if (x+u, y+v) not in whole:
                prefix = Counter(sites[:n+i+1])
                assert (x+u, y+v) not in prefix and prefix[x, y] >= past[x, y]
                witnessed += 1
    print(f"Sweep witness implication verified for {witnessed} qualifying path-offset pairs.")


def constants():
    print("beta  uniform_lower  cluster_lower  seven_separated_upper  singleton_upper")
    for beta in (0.05, 0.125, 0.20, 0.25):
        c = 2 * beta
        rho = 1 - c
        lower = c * (1 + rho + c * log(c)) / pi
        upper = c * (1 + rho / (c + 7*rho)) / pi
        singleton = (1-rho*rho) / pi
        assert c/pi < upper < lower < singleton
        print(f"{beta:.3f}  {c/pi:.8f}     {lower:.8f}     {upper:.8f}            {singleton:.8f}")


if __name__ == "__main__":
    discovery_check()
    sweep_check()
    constants()
