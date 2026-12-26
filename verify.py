"""Independent finite checks for PC-8454. Python 3 standard library."""
from collections import Counter
from itertools import accumulate, product
from random import Random


def require(test):
    if not test:
        raise ArithmeticError("check failed")


def words(n, total):
    if n == 0:
        yield ()
        return
    for z in range(max(0, total-3*(n-1)), min(3, total)+1):
        for other in words(n-1, total-z):
            yield (z,) + other


def direct(z):
    n = len(z)
    seen = {}
    while z not in seen:
        seen[z] = len(seen)
        f = tuple(int(v >= 2) for v in z)
        z = tuple(v+f[i-1]+f[(i+1) % n]-2*f[i] for i, v in enumerate(z))
    return len(seen)-seen[z]


def scaled_primitive(z):
    # The differences of the result are N times the centered lift.
    h = tuple(accumulate(v-1 for v in z))
    s = sum(h)
    return tuple(accumulate(len(z)*v-s for v in h))


def signs(g, i, m):
    n = len(g)

    def at(j):
        return g[j % n] + (j // n)*m

    return int(at(i) > at(i-2))


def check_lift(z, period):
    n = len(z)
    h = tuple(accumulate(v-1 for v in z))
    residue = -sum(i*(v-1) for i, v in enumerate(z)) % n
    require(sum(h) % n == residue)
    m = min(residue, n-residue)
    require(n % period == 0 and period*m % n == 0)
    if m == 0:
        require(period == 1)
    if 2*m == n:
        require(period == 2)

    # Check the proof on the centered, possibly reflected word.
    h = tuple(v-(sum(h)+n//2)//n for v in h)
    if sum(h) < 0:
        h = tuple(-h[-i] for i in range(n))
    require(sum(h) == m)
    g = tuple(accumulate(h))
    initial = g
    nR = n+max(abs(n*v-m) for v in h)
    history = []
    t0 = None
    t = 0

    def value(g, i):
        return g[i % n]+(i//n)*m

    def dual(g, t, i):
        return (t+i)//2-value(g, i)

    def score(g, t, i, peak):
        return value(g, i) if peak else dual(g, t, i)

    while t0 is None or t <= 2*t0+n:
        history.append(g)
        if (t0 is None and min(h) >= 0 and max(h) <= 1
                and all(h[i]*h[i-1] == 0 for i in range(n))):
            t0 = t
            require(h[period:]+h[:period] == h)
        f = tuple(int(h[i] > h[i-1]) for i in range(n))
        next_g = tuple(g[i]+f[(i+1) % n] for i in range(n))
        for i in range(n):
            require(next_g[i] == (value(g, i-1)+value(g, i+1)+1)//2)
            require(dual(next_g, t+1, i) ==
                    (dual(g, t, i-1)+dual(g, t, i+1)+1)//2)
            require((dual(initial, 0, i)-dual(g, t, i))*n*n <= 10*nR*nR)
        h = tuple(v-f[i]+f[(i+1) % n] for i, v in enumerate(h))
        g = next_g
        t += 1

    final = len(history)-1
    last = history[-1]
    endpoints = [(i, signs(last, i, m)) for i in range(n)
                 if signs(last, i, m) != signs(last, i+2, m)]
    current = endpoints
    if 2 < period < n:
        require(len(current) >= 4)

    for t in range(final-1, -1, -1):
        old = history[t]
        previous = []
        for i, peak in current:
            j = i+1 if signs(old, i+1, m) == peak else i-1
            require(signs(old, j, m) == peak != signs(old, j+2, m))
            require(score(old, t, j, peak) >= score(history[t+1], t+1, i, peak))
            if peak:
                require(value(old, j) == value(history[t+1], i))
            if t >= t0:
                require(j == i+1)
            previous.append((j, peak))
        for parity in [0, 1]:
            ordered = [i for i, _ in previous if i % 2 == parity]
            require(ordered == sorted(ordered))
        require(len({i % n for i, _ in previous}) == len(previous))
        current = previous

    V = [v*n-i*m for i, v in enumerate(initial)]
    for (root, peak), (end, _) in zip(current, endpoints):
        require(root-end >= n)
        val = V[root % n]
        if peak:
            require(max(V)-val <= n*m)
        else:
            require((val-min(V))*n <= n**3+10*nR*nR)
    roots = {i: j for (i, peak), (j, _) in zip(endpoints, current) if peak}
    valleys = {j % n for j, peak in current if not peak}
    for i, j in roots.items():
        level = value(initial, j)
        require(level in [value(initial, j-1), value(initial, j+1)])
        for step in (2, -2):
            for count in range(1, n+1):
                k = j+step*count
                require(value(initial, k) <= level)
                if k % n in valleys:
                    break
            else:
                raise ArithmeticError("missing valley")
        if period < n:
            k = roots[(i+period) % n]
            require((value(initial, k)-level-period*m//n) % m == 0)
            require(any(0 < (v-j) % n < (k-j) % n for v in valleys))
            require(any(0 < (v-k) % n < (j-k) % n for v in valleys))
    return len(current)


def switches_of_four():
    # Variable weights b+1,...,2b in each of two families.
    n, b = 100, 3
    groups = [(i+k, i+b+2*k, j+k, j+b+2*k)
              for i, j in [(0, 16), (33, 49)] for k in range(1, b+1)]
    all_sites = {i for group in groups for i in group}
    require(len(all_sites) == 8*b)
    baseline = None
    for bits in product(range(2), repeat=2*b):
        z = [1]*n
        for bit, group in zip(bits, groups):
            for i, val in zip(group, (bit, 1-bit, 1-bit, bit)):
                z[i] = val
        for i in range(77, 89):
            z[i] += 1
        require(sum(z) == n)
        V = scaled_primitive(z)
        if baseline is None:
            baseline = V
        delta1 = sum((b+k)*bit for k, bit in enumerate(bits[:b], start=1))
        delta2 = sum((b+k)*bit for k, bit in enumerate(bits[b:], start=1))
        for low, high, delta in [(11, 14, delta1), (44, 47, delta2),
                                 (62, 68, 0), (91, 96, 0)]:
            require(all(V[k]-baseline[k] == n*delta for k in range(low, high)))
    print("two independent weighted shifts, all 64 assignments checked")


def main():
    switches_of_four()
    for n in range(3, 11):
        counts = Counter()
        traced = 0
        for z in words(n, n):
            period = direct(z)
            counts[period] += 1
            if all(z <= z[k:]+z[:k] for k in range(1, n)):
                check_lift(z, period)
                traced += 1
        print("N", n, "words", sum(counts.values()), "traces", traced,
              "periods", dict(sorted(counts.items())))

    for d, repeat, ones in ((17, 2, 8), (17, 2, 5), (21, 3, 5), (18, 4, 3)):
        block = (1, 0)*ones + (0,)*(d-2*ones)
        h = block*repeat
        z = tuple(1+v-h[i-1] for i, v in enumerate(h))
        period = direct(z)
        require(period == d)
        count = check_lift(z, period)
        print("repeated word, N", len(z), "T", d, "switches", count)

    rng = Random(8454)
    for n in (15, 32, 63, 90):
        total = 0
        for _ in range(12):
            z = [1]*n
            for _ in range(3*n):
                i, j = rng.randrange(n), rng.randrange(n)
                if z[i] >= 1 and z[j] <= 2:
                    z[i] -= 1
                    z[j] += 1
            z = tuple(z)
            total += check_lift(z, direct(z))
        print("N", n, "12 stress cases, switches traced", total)


if __name__ == "__main__":
    main()
