import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LABELS = {"std": "стандартна 3n-схема", "semi": "напівкласична (n+1) схема"}
COLORS = {"std": "#23373B", "semi": "#EB811B"}
LIMIT = 900


def load(mode):
    with open(f"results/task3_{mode}.jsonl", encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]


data = {mode: load(mode) for mode in ("std", "semi")}

fig, (ax_t, ax_m) = plt.subplots(1, 2, figsize=(10, 3.8))
for mode, recs in data.items():
    ok = [r for r in recs if r["status"] == "ok"]
    fail = [r for r in recs if r["status"] in ("timeout", "error")]
    ax_t.plot([r["n"] for r in ok], [r["wall"] for r in ok], "o-", color=COLORS[mode], label=LABELS[mode])
    ax_m.plot([r["n"] for r in ok], [r["peak_rss_mb"] for r in ok], "o-", color=COLORS[mode], label=LABELS[mode])
    for r in fail:
        ax_t.plot(r["n"], r["wall"], "x", color=COLORS[mode], ms=10, mew=2)
        ax_t.annotate("> 15 хв", (r["n"], r["wall"]), textcoords="offset points", xytext=(8, -14), fontsize=8)
        ax_m.plot(r["n"], r["peak_rss_mb"], "x", color=COLORS[mode], ms=10, mew=2)
ax_t.axhline(LIMIT, color="red", lw=0.8, ls="--", label="ліміт 15 хв")
ax_t.set_yscale("log")
ax_t.set_ylabel("час, с (лог. шкала)")
ax_m.set_yscale("log")
ax_m.set_ylabel("пікова пам'ять процесу, МіБ (лог. шкала)")
for ax in (ax_t, ax_m):
    ax.set_xlabel("бітова довжина n числа N")
    ax.grid(alpha=0.3, which="both")
    ax.legend(fontsize=8)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task3_scaling.{ext}", dpi=200)

lines = [f"{'схема':10} {'n':>3} {'N':>6} {'кубітів':>8} {'запусків':>9} {'режим U':>8} "
         f"{'час, с':>9} {'пам., МіБ':>10}  результат"]
for mode, recs in data.items():
    for r in recs:
        res = (f"r = {r['r']}, {r['N']} = {r['factors'][0]}·{r['factors'][1]}" if r["status"] == "ok"
               else r["status"])
        q = r.get("qubits", 3 * r["n"] if mode == "std" else r["n"] + 1)
        lines.append(f"{mode:10} {r['n']:>3} {r['N']:>6} {q:>8} {r.get('shots', '-'):>9} {r.get('mult', '-'):>8} "
                     f"{r.get('wall', float('nan')):>9.1f} {r.get('peak_rss_mb', float('nan')):>10.1f}  {res}")
with open("results/task3_summary.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
