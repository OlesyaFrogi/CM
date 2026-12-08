import time
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lab1 import *


def measure(func, a, b, c, repeats=1):
    results = []
    for k in range(repeats):
        start = time.perf_counter()
        func(a, b, c)
        results.append(time.perf_counter() - start)
    results.sort()
    return results[len(results) // 2]


def explain_table():
    print("=== 6.1 Проверочная таблица ===")
    print("a  b  c | naive fastpow iter | значения a^y mod b, y=0..b-1")
    for a, b, c in [(2, 7, 4), (2, 7, 3), (3, 11, 1), (0, 7, 0), (0, 7, 1)]:
        powers = [pow(a, y, b) for y in range(b)]
        print(a, b, c, "|", count_naive(a, b, c), count_fastpow(a, b, c),
              count_iter(a, b, c), "|", powers)


def timing_full():
    print("\n=== 6.2 Замеры времени, a=2, c=1 ===")
    bs = [100, 300, 1000, 3000, 10000]
    funcs = [count_naive, count_fastpow, count_iter]
    times = {}
    for f in funcs:
        times[f.__name__] = []
        for b in bs:
            if f == count_naive and b >= 3000:
                repeats = 5
            else:
                repeats = 21
            t = measure(f, 2, b, 1, repeats)
            times[f.__name__].append(t)
    print("b      naive      fastpow    iter")
    for i in range(len(bs)):
        print(bs[i], "%.5f  %.5f  %.6f" % (times["count_naive"][i],
              times["count_fastpow"][i], times["count_iter"][i]))
    for name in times:
        xs = [math.log10(b) for b in bs]
        ys = [math.log10(t) for t in times[name]]
        n = len(xs)
        mx = sum(xs) / n
        my = sum(ys) / n
        slope = sum((xs[i] - mx) * (ys[i] - my) for i in range(n)) / \
            sum((xs[i] - mx) ** 2 for i in range(n))
        print(name, "наклон =", round(slope, 2))
    ratio = times["count_naive"][-1] / times["count_iter"][-1]
    print("naive / iter при b=10^4:", round(ratio))
    print("экстраполяция naive при b=10^5: %.0f c" % (times["count_naive"][-1] * 100))

    plt.figure(figsize=(7, 5))
    for name in times:
        plt.loglog(bs, times[name], "o-", label=name)
    plt.xlabel("b")
    plt.ylabel("время, с")
    plt.title("Полный диапазон, a=2, c=1 (логарифмические оси)")
    plt.legend()
    plt.grid(True, which="both", alpha=0.3)
    plt.savefig("time_full.png", dpi=120, bbox_inches="tight")


def task1():
    print("\n=== 7.2 (1) Таблица N(a,b,c) и N(a,b,c+1) ===")
    jumps = []
    rows = []
    for b in [7, 11, 13, 17]:
        for a in [2, 3, 5]:
            for c in range(b):
                n0 = count_iter(a, b, c)
                n1 = count_iter(a, b, (c + 1) % b)
                rows.append((a, b, c, n0, n1))
                if n0 != n1:
                    jumps.append((a, b, c, n0, n1))
    with open("table_c.csv", "w") as f:
        f.write("a;b;c;N(a,b,c);N(a,b,(c+1) mod b)\n")
        for r in rows:
            f.write("%d;%d;%d;%d;%d\n" % r)
    print("всего строк:", len(rows), " скачков:", len(jumps))
    big = sorted(jumps, key=lambda r: -abs(r[4] - r[3]))
    for r in big[:8]:
        print(r)


def task2():
    print("\n=== 7.2 (2) Возмущения a±1 и b±1 ===")
    with open("table_ab.csv", "w") as f:
        f.write("a;b;c;N;N(a+1);N(a-1);N(b+1);N(b-1)\n")
        changed = {"a": 0, "b": 0, "c": 0}
        total = 0
        sum_diff = {"a": 0, "b": 0, "c": 0}
        for b in [7, 11, 13, 17]:
            for a in [2, 3, 5]:
                for c in range(b):
                    n = count_iter(a, b, c)
                    na1 = count_iter((a + 1) % b, b, c)
                    na2 = count_iter((a - 1) % b, b, c)
                    nb1 = count_iter(a % (b + 1), b + 1, c % (b + 1))
                    nb2 = count_iter(a % (b - 1), b - 1, c % (b - 1))
                    nc1 = count_iter(a, b, (c + 1) % b)
                    nc2 = count_iter(a, b, (c - 1) % b)
                    f.write("%d;%d;%d;%d;%d;%d;%d;%d\n" % (a, b, c, n, na1, na2, nb1, nb2))
                    total += 1
                    for key, vals in [("a", [na1, na2]), ("b", [nb1, nb2]), ("c", [nc1, nc2])]:
                        if vals[0] != n or vals[1] != n:
                            changed[key] += 1
                        sum_diff[key] += abs(vals[0] - n) + abs(vals[1] - n)
    for key in "abc":
        print("возмущение", key, ": N изменилось в", changed[key], "из", total,
              "точек; средний |dN| =", round(sum_diff[key] / (2 * total), 2))
    for a, b, c in [(2, 7, 1), (3, 11, 1), (2, 13, 1), (2, 7, 4), (5, 17, 1)]:
        print("p=", (a, b, c), "N=", count_iter(a, b, c),
              " b+1:", count_iter(a % (b + 1), b + 1, c % (b + 1)),
              " b-1:", count_iter(a % (b - 1), b - 1, c % (b - 1)))


def task3():
    print("\n=== 7.2 (3) kappa_lab для 10 точек ===")
    points = [(2, 7, 4), (2, 7, 1), (3, 11, 1), (2, 7, 3), (2, 13, 1),
              (5, 17, 1), (4, 15, 1), (0, 7, 0), (1, 7, 1), (6, 12, 0)]
    for p in points:
        n = count_iter(*p)
        details = []
        for p2 in perturbations(*p):
            s = sensitivity(p, p2, count_iter)
            details.append("%s:N=%d,S=%s" % (p2, count_iter(*p2),
                           "-" if s is None else round(s, 2)))
        print(p, "N=", n, "kappa=", round(kappa_lab(*p), 3))
        print("    ", "  ".join(details))


def task4():
    print("\n=== 7.2 (4) Точки N=0 -> N>0 ===")
    for p, p2 in [((2, 7, 3), (2, 7, 4)), ((2, 7, 3), (3, 7, 3)),
                  ((3, 11, 2), (3, 11, 1)), ((2, 7, 6), (3, 7, 6)),
                  ((10, 49, 0), (10, 50, 0))]:
        n1 = count_iter(*p)
        n2 = count_iter(*p2)
        s = sensitivity(p, p2, count_iter)
        print("p=", p, "p'=", p2, "N(p)=", n1, "N(p')=", n2, "S_reg=", round(s, 3))


def mini_study():
    print("\n=== 7.2 (5) Мини-исследование b <= 50 ===")
    table = {}
    for b in range(2, 52):
        for a in range(b):
            counts = all_counts(a, b)
            for c in range(b):
                table[(a, b, c)] = counts[c]

    def N(a, b, c):
        return table[(a, b, c)]

    zeros = 0
    many = 0
    total = 0
    best = None
    stable_example = None
    hist = {}
    frac_by_b = []
    frac_c_by_b = []
    for b in range(2, 51):
        changed_here = 0
        changed_c_here = 0
        for a in range(b):
            for c in range(b):
                n = N(a, b, c)
                total += 1
                hist[n] = hist.get(n, 0) + 1
                if n == 0:
                    zeros += 1
                if n >= 2:
                    many += 1
                k = kappa_lab(a, b, c, N)
                if best is None or k > best[0]:
                    best = (k, (a, b, c), n)
                ns = [N(*q) for q in perturbations(a, b, c)]
                if all(x == n for x in ns):
                    if stable_example is None and n > 0 and len(ns) == 6:
                        stable_example = ((a, b, c), n, ns)
                else:
                    changed_here += 1
                if N(a, b, (c + 1) % b) != n:
                    changed_c_here += 1
        frac_by_b.append(changed_here / (b * b))
        frac_c_by_b.append(changed_c_here / (b * b))
    print("всего точек:", total)
    print("N = 0:", zeros, "(%.1f%%)" % (100 * zeros / total))
    print("N >= 2:", many, "(%.1f%%)" % (100 * many / total))
    print("max kappa_lab:", best)
    print("устойчивая точка:", stable_example)
    print("гистограмма (N: количество):", sorted(hist.items())[:15], "... max N =", max(hist))

    plt.figure(figsize=(7, 4.5))
    ns = sorted(hist)
    plt.bar(ns, [hist[n] for n in ns])
    plt.yscale("log")
    plt.xlabel("N(a, b, c)")
    plt.ylabel("число точек (лог. шкала)")
    plt.title("Распределение N по всем (a, b, c), b ≤ 50")
    plt.savefig("hist_N.png", dpi=120, bbox_inches="tight")

    plt.figure(figsize=(7, 4.5))
    plt.plot(range(2, 51), frac_by_b, "o-", markersize=3, label="хотя бы одно из 6 возмущений")
    plt.plot(range(2, 51), frac_c_by_b, "s-", markersize=3, label="только c → c+1")
    plt.xlabel("b")
    plt.ylabel("доля точек с ΔN ≠ 0")
    plt.title("Доля точек, где N меняется при возмущении на 1")
    plt.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)
    plt.grid(alpha=0.3)
    plt.savefig("frac_changed.png", dpi=120, bbox_inches="tight")


if __name__ == "__main__":
    explain_table()
    timing_full()
    task1()
    task2()
    task3()
    task4()
    mini_study()
