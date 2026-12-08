import time
from lab1 import *


def measure(func, a, b, c):
    start = time.perf_counter()
    func(a, b, c)
    return time.perf_counter() - start


def check_equal():
    print("=== 8.3 (1) Совпадение трёх реализаций, b <= 10^5 ===")
    bs = [2, 3, 10, 100, 499, 500, 501, 1000, 10000, 100000]
    ac = [(2, 1), (3, 1), (7, 0), (0, 1), (10, 0)]
    ok = True
    for b in bs:
        for a, c in ac:
            a1 = a % b
            c1 = c % b
            r1 = count_sp_naive(a1, b, c1)
            r2 = count_sp_fastpow(a1, b, c1)
            r3 = count_sp_iter(a1, b, c1)
            if not (r1 == r2 == r3):
                ok = False
            print("b=%-6d a=%-2d c=%d |Y|=%-3d  naive=%d fastpow=%d iter=%d" %
                  (b, a1, c1, len(sparse_Y(b)), r1, r2, r3))
    print("все совпадают:", ok)


def timing():
    print("\n=== 8.3 (2) Время, a=2, c=1 ===")
    LIMIT = 60
    results = {}
    t_naive_1e5 = measure(count_sp_naive, 2, 10**5, 1)
    t_iter_1e7 = measure(count_sp_iter, 2, 10**7, 1)
    for e in [3, 5, 7, 9, 12, 15]:
        b = 10 ** e
        row = []
        if e <= 5:
            row.append("%.4f" % measure(count_sp_naive, 2, b, 1))
        else:
            row.append("не выполнять (~%.0e c)" % (t_naive_1e5 * b / 10**5))
        row.append("%.5f" % measure(count_sp_fastpow, 2, b, 1))
        if e <= 9:
            row.append("%.4f" % measure(count_sp_iter, 2, b, 1))
        else:
            row.append("не выполнять (~%.0e c)" % (t_iter_1e7 * b / 10**7))
        results[e] = row
        print("10^%-2d | %s | %s | %s" % (e, row[0], row[1], row[2]))


def kappa_sparse():
    print("\n=== 8.3 (3) kappa_lab для разреженной модели ===")
    for e in [6, 9, 12]:
        b = 10 ** e
        for a, c in [(2, 1), (3, 1), (7, 1), (2, 4)]:
            p = (a, b, c)
            n = count_sp_fastpow(a, b, c)
            parts = []
            for p2 in perturbations(a, b, c):
                n2 = count_sp_fastpow(*p2)
                s = sensitivity(p, p2, count_sp_fastpow)
                parts.append("%d" % n2)
            k = kappa_lab(a, b, c, count_sp_fastpow)
            print("b=10^%d a=%d c=%d  Nsp=%d  соседи (a+1,a-1,c+1,c-1,b+1,b-1)=%s  kappa=%.4g" %
                  (e, a, c, n, ",".join(parts), k))


def task4():
    print("\n=== 8.3 (4) b = 10^12, c = 1 ===")
    b = 10 ** 12
    ys = sparse_Y(b)
    print("первые y из Y(b):", ys[:4], "...")
    for a in [0, 1, 2, 3, 5, 7, 11, 12345, 999999, b - 1]:
        print("a=%-13d Nsp=%d" % (a, count_sp_fastpow(a, b, 1)))


if __name__ == "__main__":
    check_equal()
    timing()
    kappa_sparse()
    task4()
