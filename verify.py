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


def switches(g, t, m):
    n = len(g)
    length = n if n % 2 == 0 else 2*n
    return [(i, signs(g, i, m)) for i in range(t % 2, length, 2)
            if signs(g, i, m) != signs(g, i+2, m)]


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
    current = switches(history[-1], final, m)
    endpoints = current
    if 0 < 2*m < n and period < n:
        if n % 2:
            require(len(current) >= 6)
        elif 2*m != n-2:
            require(len(current) >= 4)

    for t in range(final-1, -1, -1):
        old = history[t]
        previous = []
        for i, peak in current:
            j = i+1 if signs(old, i+1, m) == peak else i-1
            require(signs(old, j, m) == peak != signs(old, j+2, m))
            require(score(old, t, j, peak) >= score(history[t+1], t+1, i, peak))
            if t >= t0:
                require(j == i+1)
            previous.append((j, peak))
        require(all(a[0] < b[0] for a, b in zip(previous, previous[1:])))
        current = previous

    V = [v*n-i*m for i, v in enumerate(initial)]
    for (root, peak), (end, _) in zip(current, endpoints):
        require(root-end >= n)
        val = V[root % n]
        if peak:
            require(max(V)-val <= n*m)
        else:
            require((val-min(V))*n <= n**3+10*nR*nR)
    return len(current)


def switches_of_four():
    # Two families with two independent choices each.
    n, b = 80, 5
    groups = [(i, i+b, j, j+b) for i, j in
              [(1, 16), (2, 17), (27, 44), (28, 45)]]
    all_sites = {i for group in groups for i in group}
    require(len(all_sites) == 16)
    baseline = None
    for bits in product(range(2), repeat=4):
        z = [1]*n
        for bit, group in zip(bits, groups):
            for i, val in zip(group, (bit, 1-bit, 1-bit, bit)):
                z[i] = val
        for i in range(60, 68):
            z[i] += 1
        require(sum(z) == n)
        V = scaled_primitive(z)
        if baseline is None:
            baseline = V
        for low, high, delta in [(9, 14, sum(bits[:2])),
                                 (36, 41, sum(bits[2:])),
                                 (54, 59, 0), (71, 76, 0)]:
            require(all(V[k]-baseline[k] == n*b*delta for k in range(low, high)))
    print("two independent shifts, all 16 assignments checked")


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
