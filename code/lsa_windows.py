#!/usr/bin/env python3
"""Walzer's adapted local search allocation (LSA) for k-ary cuckoo hashing
with windows of size ell, run on small random instances below the threshold.

Model (Walzer, arXiv:1707.06855, Section 10): n bins of capacity ell on a
cycle; for each i, ell-1 helper balls with options {i, i+1 mod n}, initially in
bin i; floor(c*n) ordinary balls, each with k options drawn independently and
uniformly from Z_n (with replacement).

Rules: a pending ball goes to an admissible bin of least label.  If that bin
then holds ell+1 balls, the ball with the least alternative label is evicted
(alternative label = least label of an option other than this bin, +inf if
there is none) and becomes pending.  After every insertion (with or without
an eviction) the bin's label becomes 1 + the least alternative label of its
current residents.  Ties go to the first candidate.

The script prints, per run, the total number of steps (placements of a
pending ball, i.e. insertions plus evictions) divided by n, and checks that
the final placement respects all capacities and options.

It also runs the "literal" reading of Walzer's text, in which the label is
not updated when the evicted ball is the ball just placed (the content of the
bin did not change).  With the first-candidate tie rule the state after such
a step equals the state before it, so the algorithm repeats that step forever;
the script detects this at the first such step.  It shows the explicit
6-bin instance of Remark 2.3(3) of the paper, checks its spare capacity over
all nonempty bin sets with exact fractions, and counts how often the literal
reading loops on random instances.

Pure Python 3, one process, one thread.  Usage: python3 lsa_windows.py [seed]
"""
from fractions import Fraction
import random
import sys
import time

INF = float("inf")

# gamma_{k,ell} from Table 1 of Walzer (arXiv:1707.06855v3), keys (k, ell).
GAMMA = {(2, 2): 0.9649949234, (3, 2): 0.9968991072, (2, 3): 0.9944227538}


class Loops(Exception):
    pass


def run(n, k, ell, c, rng, max_steps=None, literal=False, balls=None):
    m = int(c * n) if balls is None else len(balls)
    opts = []          # opts[b] = tuple of distinct admissible bins of ball b
    content = [[] for _ in range(n)]
    for i in range(n):  # helper balls, placed in their left option
        for _ in range(ell - 1):
            opts.append((i, (i + 1) % n))
            content[i].append(len(opts) - 1)
    first_ordinary = len(opts)
    for r in range(m):
        lst = balls[r] if balls is not None else [rng.randrange(n) for _ in range(k)]
        opts.append(tuple(dict.fromkeys(lst)))
    label = [0] * n
    if max_steps is None:
        max_steps = 10 ** 8

    def alt(b, v):
        best = INF
        for u in opts[b]:
            if u != v and label[u] < best:
                best = label[u]
        return best

    steps = evictions = 0
    for y in range(first_ordinary, len(opts)):
        pending = y
        while pending is not None:
            steps += 1
            if steps > max_steps:
                raise RuntimeError("step cap reached")
            o = opts[pending]
            y_step = pending
            v = min(o, key=lambda u: label[u])       # least label, first on ties
            content[v].append(pending)
            pending = None
            if len(content[v]) > ell:                # overloaded: evict
                alts = [alt(b, v) for b in content[v]]
                j = min(range(len(alts)), key=alts.__getitem__)
                pending = content[v].pop(j)
                evictions += 1
                if literal and pending == y_step:
                    raise Loops()                    # state unchanged: repeats forever
            label[v] = 1 + min(alt(b, v) for b in content[v])  # update
    # check the final placement
    seen = 0
    for v in range(n):
        assert len(content[v]) <= ell
        for b in content[v]:
            assert v in opts[b]
            seen += 1
    assert seen == len(opts)
    return steps, evictions, sum(label)


def spare_capacity(n, ell, balls):
    """min over nonempty S of ell - F(S)/|S| (exact), helpers included."""
    best = None
    for mask in range(1, 1 << n):
        S = {i for i in range(n) if mask >> i & 1}
        F = (ell - 1) * sum(1 for i in S if (i + 1) % n in S)
        F += sum(1 for b in balls if set(b) <= S)
        val = ell - Fraction(F, len(S))
        best = val if best is None else min(best, val)
    return best


def literal_demo(rng):
    n, ell = 6, 2
    balls = [(0, 2), (3, 4), (5, 1), (0, 4), (3, 0)]
    print("Example of Remark 2.3(3): n=6, k=ell=2, balls", balls)
    print("  spare capacity min_S (ell - F(S)/|S|) =", spare_capacity(n, ell, balls))
    s, e, p = run(n, 2, ell, 0, rng, balls=balls)
    print(f"  Algorithm 2.2: stops after {s} steps, {e} evictions")
    try:
        run(n, 2, ell, 0, rng, balls=balls, literal=True)
        print("  literal reading: stops")
    except Loops:
        print("  literal reading: repeats a step forever")
    print("Literal reading on random instances (first-candidate ties):")
    for (k, ell), g in sorted(GAMMA.items()):
        for c in (round(g - 0.10, 4), round(g - 0.05, 4)):
            for n in (1000, 10000):
                loops = 0
                for _ in range(10):
                    try:
                        run(n, k, ell, c, rng, literal=True)
                    except Loops:
                        loops += 1
                print(f"  k={k} ell={ell} c={c:.4f} n={n:6d}: loops in {loops}/10 runs")


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    rng = random.Random(seed)
    print("k ell  gamma        c       n   steps/n  evictions/n  sum(labels)/n  sec")
    for (k, ell), g in sorted(GAMMA.items()):
        for eps in (0.10, 0.05, 0.02):
            c = round(g - eps, 4)
            for n in (1000, 4000, 16000, 64000):
                t0 = time.time()
                s, e, p = run(n, k, ell, c, rng)
                print(f"{k} {ell:3d}  {g:.6f}  {c:.4f}  {n:6d}  {s/n:7.3f}  {e/n:11.3f}"
                      f"  {p/n:13.3f}  {time.time()-t0:4.1f}")
    print()
    literal_demo(rng)


if __name__ == "__main__":
    main()
