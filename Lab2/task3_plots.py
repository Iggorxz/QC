import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

LIMIT = 900
recs = [json.loads(l) for l in open("results/task3_scaling.jsonl", encoding="utf-8") if l.strip()]
ok = [r for r in recs if r["status"] == "ok"]
bad = [r for r in recs if r["status"] != "ok"]
n = np.array([r["n"] for r in ok])
t = np.array([r["t_sim"] for r in ok])
mem = np.array([r["peak_rss_mb"] for r in ok])

fit_mask = n >= max(10, n.max() - 6)
slope, icpt = np.polyfit(n[fit_mask], np.log2(t[fit_mask]), 1)
c15 = np.mean(t[fit_mask] / 2.0 ** (1.5 * n[fit_mask]))
ns = np.linspace(n.min(), n.max() + 1, 200)

fig, axes = plt.subplots(1, 3, figsize=(13, 3.6))
for ax, logy in ((axes[0], True), (axes[1], False)):
    ax.plot(n, t, "o", color="#EB811B", label="експеримент (час симуляції)")
    ax.plot(ns, c15 * 2.0 ** (1.5 * ns), "-", color="#23373B", lw=1, label=r"теорія $c\cdot 2^{1.5n}$")
    ax.plot(ns, 2.0 ** (slope * ns + icpt), "--", color="gray", lw=1, label=f"апроксимація $2^{{{slope:.2f}n}}$")
    for r in bad:
        if r["status"] == "timeout":
            ax.plot(r["n"], LIMIT, "x", color="red", ms=10, mew=2, label="> 15 хв")
    ax.set_xlabel(r"n  ($N = 2^n$)")
    ax.set_ylabel("час, с")
    ax.grid(alpha=0.3, which="both")
    if logy:
        ax.set_yscale("log")
        ax.set_title("логарифмічна шкала", fontsize=9)
    else:
        ax.set_ylim(0, max(t.max(), 1) * 1.3)
        ax.set_xlim(n.max() - 6, n.max() + 1.5)
        ax.set_title("лінійна шкала (останні точки)", fontsize=9)
    ax.legend(fontsize=7)
axes[2].plot(n, mem, "o-", color="#EB811B", label="пікова пам'ять процесу")
axes[2].plot(n, 2.0 ** (n + 1) * 16 / 2 ** 20, "--", color="#23373B", label=r"вектор стану $2^{n+1}\cdot 16$ Б")
axes[2].set_yscale("log")
axes[2].set_xlabel("n")
axes[2].set_ylabel("МіБ")
axes[2].grid(alpha=0.3, which="both")
axes[2].legend(fontsize=7)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task3_scaling.{ext}", dpi=200)

lines = [f"{'n':>3} {'N':>10} {'R':>6} {'кубітів':>8} {'час сим., с':>12} {'пам., МіБ':>10} {'знайдено':>28} {'P':>6}"]
for r in recs:
    if r["status"] == "ok":
        lines.append(f"{r['n']:>3} {r['N']:>10} {r['R']:>6} {r['qubits']:>8} {r['t_sim']:>12.2f} {r['peak_rss_mb']:>10.1f} "
                     f"{r['found']:>28} {r['p_succ']:>6.3f}")
    else:
        lines.append(f"{r['n']:>3} {r['status']} {r.get('note', '')}")
lines.append(f"\nАпроксимація часу на n >= {n[fit_mask].min()}: t ~ 2^({slope:.3f} n); теорія O(2^(1.5 n))")
with open("results/task3_summary.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
