def count_naive(a, b, c):
    count = 0
    for y in range(b):
        r = 1 % b
        for j in range(y):
            r = r * a % b
        if r == c:
            count += 1
    return count


def my_pow(a, y, b):
    result = 1 % b
    base = a % b
    while y > 0:
        if y % 2 == 1:
            result = result * base % b
        base = base * base % b
        y = y // 2
    return result


def count_fastpow(a, b, c):
    count = 0
    for y in range(b):
        if pow(a, y, b) == c:
            count += 1
    return count


def count_iter(a, b, c):
    count = 0
    r = 1 % b
    for y in range(b):
        if r == c:
            count += 1
        r = r * a % b
    return count


def all_counts(a, b):
    counts = [0] * b
    r = 1 % b
    for y in range(b):
        counts[r] += 1
        r = r * a % b
    return counts


def perturbations(a, b, c):
    result = []
    for d in [1, -1]:
        result.append(((a + d) % b, b, c))
    for d in [1, -1]:
        result.append((a, b, (c + d) % b))
    for d in [1, -1]:
        b2 = b + d
        if b2 >= 2:
            result.append((a % b2, b2, c % b2))
    return result


def sensitivity(p, p2, N):
    n1 = N(p[0], p[1], p[2])
    n2 = N(p2[0], p2[1], p2[2])
    top = abs(n2 - n1) / max(n1, 1)
    bottom = 0
    for i in range(3):
        rel = abs(p2[i] - p[i]) / max(abs(p[i]), 1)
        if rel > bottom:
            bottom = rel
    if bottom == 0:
        return None
    return top / bottom


def kappa_lab(a, b, c, N=count_iter):
    p = (a, b, c)
    best = 0
    for p2 in perturbations(a, b, c):
        s = sensitivity(p, p2, N)
        if s is not None and s > best:
            best = s
    return best


K = 500


def sparse_Y(b, k=K):
    ys = set()
    for i in range(k):
        ys.add(i * (b - 1) // (k - 1))
    return sorted(ys)


def count_sp_naive(a, b, c):
    count = 0
    for y in sparse_Y(b):
        r = 1 % b
        for j in range(y):
            r = r * a % b
        if r == c:
            count += 1
    return count


def count_sp_fastpow(a, b, c):
    count = 0
    for y in sparse_Y(b):
        if pow(a, y, b) == c:
            count += 1
    return count


def count_sp_iter(a, b, c):
    ys = set(sparse_Y(b))
    count = 0
    r = 1 % b
    for y in range(b):
        if r == c and y in ys:
            count += 1
        r = r * a % b
    return count
