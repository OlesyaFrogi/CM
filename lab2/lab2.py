import math

TAU = (math.sqrt(5) - 1) / 2


class Counter:
    def __init__(self, f):
        self.f = f
        self.values = {}
        self.nf = 0

    def __call__(self, x):
        if x in self.values:
            return self.values[x]
        self.nf += 1
        y = self.f(x)
        self.values[x] = y
        return y


def can_spend(F, k, budget):
    if budget is None:
        return True
    return F.nf + k <= budget - 1


def finish(F, a, b, iters, reason, intervals, points, ties, x=None):
    if x is None:
        x = (a + b) / 2
    fx = F(x)
    return {
        "x": x,
        "fx": fx,
        "a": a,
        "b": b,
        "L": b - a,
        "iters": iters,
        "nf": F.nf,
        "reason": reason,
        "intervals": intervals,
        "points": points,
        "ties": ties,
    }


def grid(f, a, b, eps=None, budget=None, limit=100000):
    if budget is not None:
        n_nodes = budget - 1
    else:
        n_nodes = math.ceil((b - a) / eps) + 1
    if n_nodes > limit:
        return {
            "x": None, "fx": None, "a": a, "b": b, "L": None, "iters": 0,
            "nf": n_nodes, "reason": "превышен лимит", "intervals": [(a, b)],
            "points": [], "ties": 0,
        }
    F = Counter(f)
    F(a)
    F(b)
    n = n_nodes - 1
    nodes = []
    for i in range(n + 1):
        nodes.append(a + i * (b - a) / n)
    nodes[-1] = b
    best = 0
    for i in range(n + 1):
        if F(nodes[i]) < F(nodes[best]):
            best = i
    lo = nodes[max(best - 1, 0)]
    hi = nodes[min(best + 1, n)]
    if 0 < best < n:
        x = nodes[best]
    else:
        x = None
    if budget is not None:
        reason = "бюджет"
    else:
        reason = "точность"
    return finish(F, lo, hi, 1, reason, [(a, b), (lo, hi)], [], 0, x)


def dichotomy(f, a, b, eps=0.0, delta=None, budget=None, max_iter=100000):
    if delta is None:
        delta = eps
    F = Counter(f)
    F(a)
    F(b)
    intervals = [(a, b)]
    points = []
    ties = 0
    k = 0
    while True:
        if b - a <= 2 * eps:
            reason = "точность"
            break
        if k >= max_iter:
            reason = "лимит итераций"
            break
        if not can_spend(F, 2, budget):
            reason = "бюджет"
            break
        m = (a + b) / 2
        c = m - delta / 2
        d = m + delta / 2
        if not (a < c < d < b):
            reason = "округление"
            break
        fc = F(c)
        fd = F(d)
        if fc == fd:
            ties += 1
        if fc <= fd:
            b = d
            points.append((c, d, fc, fd, "[a, d]"))
        else:
            a = c
            points.append((c, d, fc, fd, "[c, b]"))
        k += 1
        intervals.append((a, b))
    return finish(F, a, b, k, reason, intervals, points, ties)


def golden(f, a, b, eps=0.0, budget=None, max_iter=100000):
    F = Counter(f)
    F(a)
    F(b)
    intervals = [(a, b)]
    points = []
    ties = 0
    k = 0
    if b - a <= 2 * eps:
        return finish(F, a, b, k, "точность", intervals, points, ties)
    if not can_spend(F, 2, budget):
        return finish(F, a, b, k, "бюджет", intervals, points, ties)
    c = b - TAU * (b - a)
    d = a + TAU * (b - a)
    fc = F(c)
    fd = F(d)
    while True:
        if fc == fd:
            ties += 1
        if fc <= fd:
            points.append((c, d, fc, fd, "[a, d]"))
            b = d
            d = c
            fd = fc
            new_point = "c"
        else:
            points.append((c, d, fc, fd, "[c, b]"))
            a = c
            c = d
            fc = fd
            new_point = "d"
        k += 1
        intervals.append((a, b))
        if b - a <= 2 * eps:
            reason = "точность"
            break
        if k >= max_iter:
            reason = "лимит итераций"
            break
        if not can_spend(F, 1, budget):
            reason = "бюджет"
            break
        if new_point == "c":
            c = b - TAU * (b - a)
        else:
            d = a + TAU * (b - a)
        if not (a < c < d < b):
            reason = "округление"
            break
        if new_point == "c":
            fc = F(c)
        else:
            fd = F(d)
    return finish(F, a, b, k, reason, intervals, points, ties)


def fib_numbers(n):
    fib = [1, 1]
    while len(fib) <= n:
        fib.append(fib[-1] + fib[-2])
    return fib


def fib_index(L0, eps, delta):
    fib = fib_numbers(100)
    n = 3
    while L0 / fib[n] + delta > 2 * eps:
        n += 1
    return n


def fibonacci(f, a, b, eps=None, budget=None, delta=None):
    L0 = b - a
    if budget is not None:
        n = budget - 3
        if delta is None:
            delta = 1e-9
    else:
        if delta is None:
            delta = eps / 10
        n = fib_index(L0, eps, delta)
    fib = fib_numbers(n)
    F = Counter(f)
    F(a)
    F(b)
    intervals = [(a, b)]
    points = []
    ties = 0
    k = 0
    if n < 3:
        return finish(F, a, b, k, "бюджет", intervals, points, ties)
    m = n
    c = a + (b - a) * fib[m - 2] / fib[m]
    d = a + (b - a) * fib[m - 1] / fib[m]
    fc = F(c)
    fd = F(d)
    reason = None
    while m >= 3:
        if fc == fd:
            ties += 1
        if fc <= fd:
            points.append((c, d, fc, fd, "[a, d]"))
            b = d
            d = c
            fd = fc
            new_point = "c"
        else:
            points.append((c, d, fc, fd, "[c, b]"))
            a = c
            c = d
            fc = fd
            new_point = "d"
        k += 1
        m -= 1
        intervals.append((a, b))
        if m < 3:
            break
        if new_point == "c":
            c = a + (b - a) * fib[m - 2] / fib[m]
            fc = F(c)
        else:
            d = a + (b - a) * fib[m - 1] / fib[m]
            fd = F(d)
        if not (a < c < d < b):
            reason = "округление"
            break
    if reason is None:
        if new_point == "c":
            p = d
            fp = fd
        else:
            p = c
            fp = fc
        q = p + delta
        if not (a < p < q < b):
            reason = "округление"
        else:
            fq = F(q)
            if fp == fq:
                ties += 1
            if fp <= fq:
                b = q
                points.append((p, q, fp, fq, "[a, d]"))
            else:
                a = p
                points.append((p, q, fp, fq, "[c, b]"))
            k += 1
            intervals.append((a, b))
            if budget is not None:
                reason = "бюджет"
            elif b - a <= 2 * eps:
                reason = "точность"
            else:
                reason = "точность не достигнута"
    return finish(F, a, b, k, reason, intervals, points, ties)


def parabola_vertex(x1, f1, x2, f2, x3, f3):
    A = (f2 - f1) / (x2 - x1)
    B = ((f3 - f2) / (x3 - x2) - A) / (x3 - x1)
    if B <= 0:
        return None
    return (x1 + x2) / 2 - A / (2 * B)


def brent(f, a, b, eps, max_iter=10000):
    F = Counter(f)
    F(a)
    F(b)
    tol = eps / 2
    x = a + (1 - TAU) * (b - a)
    w = x
    v = x
    fx = F(x)
    fw = fx
    fv = fx
    d = 0.0
    e = 0.0
    intervals = [(a, b)]
    points = []
    steps = []
    k = 0
    reason = "лимит итераций"
    while k < max_iter:
        m = (a + b) / 2
        if max(x - a, b - x) <= 2 * tol:
            reason = "точность"
            break
        step = "золотое"
        if abs(e) > tol and x != w and w != v and x != v:
            u = parabola_vertex(x, fx, w, fw, v, fv)
            if u is not None and a < u < b and abs(u - x) < abs(e) / 2:
                step = "парабола"
                e = d
                d = u - x
                if u - a < 2 * tol or b - u < 2 * tol:
                    if m > x:
                        d = tol
                    else:
                        d = -tol
        if step == "золотое":
            if x >= m:
                e = a - x
            else:
                e = b - x
            d = (1 - TAU) * e
        if abs(d) >= tol:
            u = x + d
        elif d > 0:
            u = x + tol
        else:
            u = x - tol
        if u == x:
            reason = "округление"
            break
        fu = F(u)
        steps.append(step)
        points.append((u, fu, step))
        if fu <= fx:
            if u >= x:
                a = x
            else:
                b = x
            v, fv = w, fw
            w, fw = x, fx
            x, fx = u, fu
        else:
            if u < x:
                a = u
            else:
                b = u
            if fu <= fw or w == x:
                v, fv = w, fw
                w, fw = u, fu
            elif fu <= fv or v == x or v == w:
                v, fv = u, fu
        k += 1
        intervals.append((a, b))
    result = finish(F, a, b, k, reason, intervals, points, 0, x)
    result["steps"] = steps
    return result
