import math
from decimal import Decimal, getcontext
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lab2 import *

C = 0.37
R = 0.4
A0 = -2.0
B0 = 2.0


def f0(x):
    return 1.0


def f1(x):
    return x


def f2(x):
    return -x


def f3(x):
    return (x - C) ** 2


def f4(x):
    return abs(x - C)


def f5(x):
    return (x - C) ** 4


def f6(x):
    return max(abs(x - C) - R, 0) ** 2


def f_edge(x):
    return (x - 2) ** 2


FUNCS = {
    "f1": (f1, -2.0, -2.0, -2.0),
    "f2": (f2, -2.0, 2.0, 2.0),
    "f3": (f3, 0.0, C, C),
    "f4": (f4, 0.0, C, C),
    "f5": (f5, 0.0, C, C),
    "f6": (f6, 0.0, C - R, C + R),
}

EXTRA = {
    "f0": (f0, 1.0, -2.0, 2.0),
    "(x-2)^2": (f_edge, 0.0, 2.0, 2.0),
}

METHODS = ["сетка", "дихотомия", "золотое сечение", "Фибоначчи"]


def dist(x, lo, hi):
    if x < lo:
        return lo - x
    if x > hi:
        return x - hi
    return 0.0


def run(method, f, a, b, eps=None, budget=None):
    if method == "сетка":
        return grid(f, a, b, eps=eps, budget=budget)
    if method == "дихотомия":
        if budget is not None:
            return dichotomy(f, a, b, eps=0.0, delta=1e-9, budget=budget)
        return dichotomy(f, a, b, eps=eps)
    if method == "золотое сечение":
        if budget is not None:
            return golden(f, a, b, eps=0.0, budget=budget)
        return golden(f, a, b, eps=eps)
    if method == "Фибоначчи":
        return fibonacci(f, a, b, eps=eps, budget=budget)


def errors(r, fstar, lo, hi):
    if r["x"] is None:
        return None, None
    return dist(r["x"], lo, hi), r["fx"] - fstar


def fmt(v):
    if v is None:
        return "-"
    if v == 0:
        return "0"
    if abs(v) >= 1e-3 and abs(v) < 1e4:
        return "%.6f" % v
    return "%.2e" % v


def ratios(intervals):
    r = []
    for i in range(len(intervals) - 1):
        l1 = intervals[i][1] - intervals[i][0]
        l2 = intervals[i + 1][1] - intervals[i + 1][0]
        r.append(l2 / l1)
    return r


def lengths(intervals):
    return [b - a for a, b in intervals]


def section3(out):
    out.write("=== Раздел 3. Промежуток неопределённости, f3 на [-2, 2] ===\n")
    L0 = B0 - A0
    runs = []
    for delta in [1e-2, 1e-4]:
        r = dichotomy(f3, A0, B0, eps=0.0, delta=delta, max_iter=30)
        runs.append(("дихотомия, δ = %g" % delta, r, delta))
    rg = golden(f3, A0, B0, eps=1e-6)
    rf = fibonacci(f3, A0, B0, eps=1e-6)
    rg0 = golden(f3, A0, B0, eps=0.0, max_iter=200)
    runs.append(("золотое сечение", rg, None))
    runs.append(("Фибоначчи", rf, None))

    for name, r, delta in runs:
        rr = ratios(r["intervals"])
        out.write(name + ": итераций %d, причина: %s\n" % (r["iters"], r["reason"]))
        out.write("  r_k: " + " ".join("%.4f" % v for v in rr) + "\n")

    n = fib_index(L0, 1e-6, 1e-7)
    fib = fib_numbers(n)
    out.write("Фибоначчи: n = %d, F_n = %d\n" % (n, fib[n]))
    theory = []
    for m in range(n, 2, -1):
        theory.append(fib[m - 1] / fib[m])
    out.write("  F_(m-1)/F_m: " + " ".join("%.4f" % v for v in theory) + "\n")
    out.write("  1/phi = %.10f, F_(m-1)/F_m при m=%d: %.10f\n" % (TAU, n, fib[n - 1] / fib[n]))
    out.write("золотое сечение до округления: итераций %d, причина: %s, L = %.3e\n"
              % (rg0["iters"], rg0["reason"], rg0["L"]))
    rr0 = ratios(rg0["intervals"])
    dev = [abs(v - TAU) for v in rr0]
    out.write("  max|r_k - tau| при k < 60: %.2e, на последних 5 шагах: %s\n"
              % (max(dev[:60]), " ".join("%.4f" % v for v in rr0[-5:])))

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    styles = ["o-", "s-", "^-", "d-"]
    for i in range(len(runs)):
        name, r, delta = runs[i]
        L = lengths(r["intervals"])
        ax[0].semilogy(range(len(L)), L, styles[i], markersize=3, label=name)
        rr = ratios(r["intervals"])
        ax[1].plot(range(len(rr)), rr, styles[i], markersize=3, label=name)
    for delta in [1e-2, 1e-4]:
        k = list(range(31))
        ax[0].semilogy(k, [delta + (L0 - delta) / 2 ** j for j in k], ":", color="gray")
    ax[0].semilogy(range(32), [L0 * TAU ** j for j in range(32)], ":", color="black",
                   label="теория: L0·τ^k")
    ax[1].axhline(TAU, color="black", linestyle=":", label="τ ≈ 0.618")
    ax[1].axhline(0.5, color="gray", linestyle=":", label="1/2")
    ax[0].set_xlabel("k")
    ax[0].set_ylabel("L_k")
    ax[0].set_title("Длина интервала неопределённости")
    ax[0].grid(True, which="both", alpha=0.3)
    ax[0].legend(fontsize=8)
    ax[1].set_xlabel("k")
    ax[1].set_ylabel("r_k = L_(k+1) / L_k")
    ax[1].set_title("Отношение соседних длин")
    ax[1].set_ylim(0.4, 1.05)
    ax[1].grid(True, alpha=0.3)
    ax[1].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("s3_lengths.png", dpi=130)
    plt.close()

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(range(len(rr0)), rr0, "o-", markersize=2)
    ax.axhline(TAU, color="black", linestyle=":")
    ax.set_xlabel("k")
    ax.set_ylabel("r_k")
    ax.set_title("Золотое сечение без ограничения точности")
    ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig("s3_golden_rounding.png", dpi=130)
    plt.close()


def section4_extra(out):
    out.write("\n=== 4.1 Проверка f0 = 1 и (x-2)^2 при eps = 1e-4 ===\n")
    for name in EXTRA:
        f, fstar, lo, hi = EXTRA[name]
        for m in METHODS:
            r = run(m, f, A0, B0, eps=1e-4)
            ex, ef = errors(r, fstar, lo, hi)
            out.write("%s | %s | Nf=%d | L=%s | x=%s | Ex=%s | Ef=%s | %s | равенств %d\n"
                      % (name, m, r["nf"], fmt(r["L"]), fmt(r["x"]), fmt(ex), fmt(ef),
                         r["reason"], r["ties"]))


def section4_accuracy(out):
    out.write("\n=== 4.2 Заданная точность ===\n")
    rows = []
    for eps in [1e-2, 1e-4, 1e-6]:
        for name in FUNCS:
            f, fstar, lo, hi = FUNCS[name]
            for m in METHODS:
                r = run(m, f, A0, B0, eps=eps)
                ex, ef = errors(r, fstar, lo, hi)
                rows.append((name, m, eps, r["nf"], r["L"], r["x"], ex, ef, r["reason"]))
    with open("table_accuracy.csv", "w") as f:
        f.write("функция;метод;eps;Nf;L;x;Ex;Ef;причина\n")
        for row in rows:
            f.write("%s;%s;%g;%d;%s;%s;%s;%s;%s\n" % (row[0], row[1], row[2], row[3],
                    fmt(row[4]), fmt(row[5]), fmt(row[6]), fmt(row[7]), row[8]))
    for row in rows:
        out.write("%s | %s | %g | Nf=%d | L=%s | x=%s | Ex=%s | Ef=%s | %s\n"
                  % (row[0], row[1], row[2], row[3], fmt(row[4]), fmt(row[5]),
                     fmt(row[6]), fmt(row[7]), row[8]))
    return rows


def section4_budget(out):
    out.write("\n=== 4.3 Заданный бюджет ===\n")
    rows = []
    for name in ["f3", "f6"]:
        f, fstar, lo, hi = FUNCS[name]
        for N in [10, 20, 40]:
            for m in METHODS:
                r = run(m, f, A0, B0, budget=N)
                ex, ef = errors(r, fstar, lo, hi)
                rows.append((name, m, N, r["nf"], r["L"], r["x"], ex, ef, r["reason"]))
    with open("table_budget.csv", "w") as f:
        f.write("функция;метод;N;Nf;L;x;Ex;Ef;причина\n")
        for row in rows:
            f.write("%s;%s;%d;%d;%s;%s;%s;%s;%s\n" % (row[0], row[1], row[2], row[3],
                    fmt(row[4]), fmt(row[5]), fmt(row[6]), fmt(row[7]), row[8]))
    for row in rows:
        out.write("%s | %s | N=%d | Nf=%d | L=%s | x=%s | Ex=%s | Ef=%s | %s\n"
                  % (row[0], row[1], row[2], row[3], fmt(row[4]), fmt(row[5]),
                     fmt(row[6]), fmt(row[7]), row[8]))
    return rows


def section4_plots(out):
    L0 = B0 - A0
    eps_list = [10 ** (-j / 2) for j in range(2, 13)]
    plt.figure(figsize=(7, 5))
    marks = ["o-", "s-", "^-", "d-"]
    for i in range(4):
        m = METHODS[i]
        nfs = []
        for eps in eps_list:
            r = run(m, f3, A0, B0, eps=eps)
            nfs.append(r["nf"])
        plt.loglog(eps_list, nfs, marks[i], markersize=4, label=m)
    plt.axhline(1e5, color="red", linestyle="--", linewidth=1, label="лимит сетки 10^5")
    plt.gca().invert_xaxis()
    plt.xlabel("требуемая точность ε_x")
    plt.ylabel("N_f")
    plt.title("Число вычислений f3 в зависимости от точности")
    plt.grid(True, which="both", alpha=0.3)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("s4_nf_eps.png", dpi=130)
    plt.close()

    Ns = list(range(6, 41))
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    fib = fib_numbers(60)
    for i in range(4):
        m = METHODS[i]
        Ls = []
        Ex3 = []
        Ex6 = []
        for N in Ns:
            r = run(m, f3, A0, B0, budget=N)
            Ls.append(r["L"])
            Ex3.append(max(abs(r["x"] - C), 1e-18))
            r6 = run(m, f6, A0, B0, budget=N)
            Ex6.append(dist(r6["x"], C - R, C + R))
        ax[0].semilogy(Ns, Ls, marks[i], markersize=3, label=m)
        ax[1].semilogy(Ns, Ex3, marks[i], markersize=3, label=m + " (f3)")
    ax[0].semilogy(Ns, [L0 * TAU ** (N - 4) for N in Ns], ":", color="black", label="L0·τ^(N-4)")
    ax[0].semilogy(Ns, [L0 / fib[N - 3] for N in Ns], "--", color="gray", label="L0/F_(N-3)")
    ax[0].set_xlabel("бюджет N")
    ax[0].set_ylabel("итоговая длина L")
    ax[0].set_title("Длина интервала от бюджета (f3)")
    ax[0].grid(True, which="both", alpha=0.3)
    ax[0].legend(fontsize=8)
    ax[1].set_xlabel("бюджет N")
    ax[1].set_ylabel("E_x")
    ax[1].set_title("Ошибка по аргументу от бюджета (f3)")
    ax[1].grid(True, which="both", alpha=0.3)
    ax[1].legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("s4_budget.png", dpi=130)
    plt.close()


def g(x):
    return min((x - 1.2) ** 2, (x + 0.8) ** 2 + 0.15)


def section5(out):
    out.write("\n=== Раздел 5. g(x) без унимодальности ===\n")
    xs = [-2 + 4 * i / 2000 for i in range(2001)]
    plt.figure(figsize=(7, 4.2))
    plt.plot(xs, [g(x) for x in xs], label="g(x)")
    plt.plot(xs, [(x - 1.2) ** 2 for x in xs], ":", color="gray", label="(x - 1.2)^2")
    plt.plot(xs, [(x + 0.8) ** 2 + 0.15 for x in xs], "--", color="gray", label="(x + 0.8)^2 + 0.15")
    plt.axvline(0.5, color="red", linewidth=1, label="левый конец [0.5, 2]")
    plt.plot([1.2], [0], "ko")
    plt.plot([-0.8], [0.15], "ks", markerfacecolor="white")
    plt.ylim(-0.1, 2.5)
    plt.xlabel("x")
    plt.ylabel("g(x)")
    plt.title("Функция g на [-2, 2]")
    plt.grid(True, alpha=0.3)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig("s5_g.png", dpi=130)
    plt.close()

    histories = {}
    for a, b in [(-2.0, 2.0), (0.5, 2.0)]:
        for m in METHODS:
            r = run(m, g, a, b, eps=1e-4)
            ex = abs(r["x"] - 1.2)
            ef = r["fx"] - 0.0
            out.write("[%g, %g] | %s | Nf=%d | L=%s | x=%s | Ex=%s | Ef=%s | %s\n"
                      % (a, b, m, r["nf"], fmt(r["L"]), fmt(r["x"]), fmt(ex), fmt(ef), r["reason"]))
            if m != "сетка":
                histories[(a, m)] = r
                lost = None
                for k in range(len(r["intervals"])):
                    lo, hi = r["intervals"][k]
                    if not (lo <= 1.2 <= hi):
                        lost = k
                        break
                if lost is not None:
                    c, d, fc, fd, keep = r["points"][lost - 1]
                    out.write("   глобальный минимум исключён на шаге %d: c=%.6f, d=%.6f, "
                              "g(c)=%.6f, g(d)=%.6f, оставлен %s\n" % (lost, c, d, fc, fd, keep))
                out.write("   первые интервалы: " + "; ".join(
                    "[%.4f, %.4f]" % iv for iv in r["intervals"][:6]) + "\n")

    fig, ax = plt.subplots(1, 3, figsize=(13, 4))
    seq = ["дихотомия", "золотое сечение", "Фибоначчи"]
    for i in range(3):
        r = histories[(-2.0, seq[i])]
        iv = r["intervals"][:14]
        for k in range(len(iv)):
            ax[i].plot([k, k], [iv[k][0], iv[k][1]], color="tab:blue", linewidth=3)
        ax[i].axhline(1.2, color="green", linestyle="--", label="глобальный минимум 1.2")
        ax[i].axhline(-0.8, color="red", linestyle=":", label="локальный минимум -0.8")
        ax[i].set_title(seq[i] + " на [-2, 2]")
        ax[i].set_xlabel("шаг k")
        ax[i].set_ylabel("[a_k, b_k]")
        ax[i].grid(True, alpha=0.3)
        ax[i].legend(fontsize=7)
    plt.tight_layout()
    plt.savefig("s5_history.png", dpi=130)
    plt.close()


def exact_value(func_name, x, A, B):
    getcontext().prec = 80
    t = Decimal(x) - Decimal(C)
    if func_name == "f3":
        v = t * t
    else:
        v = t * t * t * t
    return Decimal(A) * v + Decimal(B)


def section6(out):
    out.write("\n=== Раздел 6. Масштабирование Af + B, золотое сечение, eps = 1e-6 ===\n")
    rows = []
    for name in ["f3", "f5"]:
        f = FUNCS[name][0]
        base = golden(f, A0, B0, eps=1e-6)
        base_choice = [p[4] for p in base["points"]]
        for A in [1e-12, 1.0, 1e12]:
            for B in [0.0, 1e16]:
                def fe(x, A=A, B=B, f=f):
                    return A * f(x) + B
                r = golden(fe, A0, B0, eps=1e-6)
                choice = [p[4] for p in r["points"]]
                first = None
                for i in range(min(len(choice), len(base_choice))):
                    if choice[i] != base_choice[i]:
                        first = i
                        break
                ex = abs(r["x"] - C)
                ef_true = f(r["x"])
                ef_scaled = (fe(r["x"]) - B) / A
                rows.append((name, A, B, r["x"], r["L"], r["nf"], ex, ef_true, ef_scaled,
                             r["ties"], first))
                out.write("%s | A=%g B=%g | x=%s | L=%s | Nf=%d | Ex=%s | Ef(по f)=%s | "
                          "Ef(по fe)=%s | равенств %d | первое расхождение: %s\n"
                          % (name, A, B, fmt(r["x"]), fmt(r["L"]), r["nf"], fmt(ex),
                             fmt(ef_true), fmt(ef_scaled), r["ties"], first))
                if first is not None:
                    c, d, fc, fd, keep = r["points"][first]
                    ec = exact_value(name, c, A, B)
                    ed = exact_value(name, d, A, B)
                    if ec <= ed:
                        exact_keep = "[a, d]"
                    else:
                        exact_keep = "[c, b]"
                    out.write("    шаг %d: c=%.12f d=%.12f\n" % (first, c, d))
                    out.write("    в double: fe(c)=%r fe(d)=%r -> %s\n" % (fc, fd, keep))
                    out.write("    точно (80 знаков): fe(c)-fe(d) = %s -> %s\n"
                              % (format(ec - ed, ".6e"), exact_keep))
    return rows


def section7(out):
    out.write("\n=== Раздел 7. Брент и золотое сечение ===\n")
    rows = []
    for name in ["f3", "f4", "f5"]:
        f, fstar, lo, hi = FUNCS[name]
        for eps in [1e-4, 1e-6]:
            rb = brent(f, A0, B0, eps)
            rg = golden(f, A0, B0, eps=eps)
            for m, r in [("Брент", rb), ("золотое сечение", rg)]:
                ex, ef = errors(r, fstar, lo, hi)
                if m == "Брент":
                    npar = r["steps"].count("парабола")
                    ngold = r["steps"].count("золотое")
                    crit = "max(x - a, b - x) <= ε_x"
                else:
                    npar = 0
                    ngold = r["iters"]
                    crit = "b - a <= 2ε_x"
                rows.append((name, eps, m, r["nf"], r["iters"], npar, ngold, r["L"], ex, ef,
                             r["reason"], crit))
                out.write("%s | %g | %s | Nf=%d | итер=%d | парабол=%d | золотых=%d | L=%s | "
                          "Ex=%s | Ef=%s | %s | %s\n"
                          % (name, eps, m, r["nf"], r["iters"], npar, ngold, fmt(r["L"]),
                             fmt(ex), fmt(ef), r["reason"], crit))
            if name == "f4" and eps == 1e-6:
                out.write("   шаги Брента на f4: " + " ".join(
                    "П" if s == "парабола" else "З" for s in rb["steps"]) + "\n")
            if name == "f5" and eps == 1e-6:
                out.write("   шаги Брента на f5: " + " ".join(
                    "П" if s == "парабола" else "З" for s in rb["steps"]) + "\n")
    return rows


def h_asym(x):
    if x <= C:
        return (x - C) ** 2
    return 100 * (x - C) ** 2


def section4_theory(out):
    out.write("\n=== 4.4 Теория и эксперимент: N_f при заданной точности (f3) ===\n")
    L0 = B0 - A0
    fib = fib_numbers(100)
    for eps in [1e-2, 1e-4, 1e-6]:
        k_gold = math.ceil(math.log(2 * eps / L0) / math.log(TAU))
        k_dich = math.ceil(math.log2((L0 - eps) / eps))
        n_fib = fib_index(L0, eps, eps / 10)
        nodes = math.ceil(L0 / eps) + 1
        theory = {
            "сетка": nodes,
            "дихотомия": 2 * k_dich + 3,
            "золотое сечение": k_gold + 4,
            "Фибоначчи": n_fib + 3,
        }
        for m in METHODS:
            r = run(m, f3, A0, B0, eps=eps)
            out.write("eps=%g | %s | теория %d | эксперимент %d\n" % (eps, m, theory[m], r["nf"]))


def section4_asym(out):
    out.write("\n=== 4.5 Несимметричная функция: лучший по Ex и по Ef ===\n")
    for eps in [1e-2, 1e-4]:
        for m in METHODS:
            r = run(m, h_asym, A0, B0, eps=eps)
            out.write("eps=%g | %s | Ex=%s | Ef=%s\n" % (eps, m, fmt(abs(r["x"] - C)), fmt(r["fx"])))


def section5_lucky(out):
    out.write("\n=== 5.3 Разные отрезки [a, 2] для g ===\n")
    for a in [-1.9, -1.5, -1.0]:
        line = []
        for m in METHODS[1:]:
            r = run(m, g, a, 2.0, eps=1e-4)
            line.append("%s: x=%.4f" % (m, r["x"]))
        out.write("[%g, 2] | " % a + " | ".join(line) + "\n")


if __name__ == "__main__":
    with open("results.txt", "w") as out:
        section3(out)
        section4_extra(out)
        section4_accuracy(out)
        section4_budget(out)
        section4_plots(out)
        section4_theory(out)
        section4_asym(out)
        section5(out)
        section5_lucky(out)
        section6(out)
        section7(out)
    print(open("results.txt").read())
