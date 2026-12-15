import math
import os
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator

from bbht import BBHT
from grover_core import counts_to_int, data_amplitudes, grover_circuit, label, optimal_iterations, theory_success
from variant import F1, F2

n, N = 4, 16
K = range(9)
SHOTS, SEED = 2048, 2026
RUNS = 100

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
out = open("results/task2_unknown_m.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


sols2 = F2.solutions()
M2 = len(sols2)
R1 = optimal_iterations(N, 1)
R2 = optimal_iterations(N, M2)
say("f2(x) = (x1 ⊕ x2) ∧ (x2 ⊕ ¬x3) ∧ (x3 ⊕ x4)")
say(f"Класична перевірка: розв'язки {[label(s, n) for s in sols2]}, M = {M2}; оптимум для M = 2: R = {R2}")
say(f"Якщо вважати M = 1 (як для f1), обирається R = {R1}")

sim = AerSimulator(method="statevector", seed_simulator=SEED, max_parallel_threads=2)
curves = {}
for f in (F1, F2):
    sols = f.solutions()
    exact, emp = [], []
    for k in K:
        exact.append(sum(abs(data_amplitudes(Statevector(grover_circuit(f, k, measure=False)), n)[s]) ** 2 for s in sols))
        counts = counts_to_int(sim.run(grover_circuit(f, k), shots=SHOTS).result().get_counts())
        emp.append(sum(counts.get(s, 0) for s in sols) / SHOTS)
    curves[f.name] = (exact, emp, len(sols))

say(f"\n k   f1: теорія  точно   Aer   |  f2: теорія  точно   Aer")
for k in K:
    e1, a1, _ = curves["f1"]
    e2, a2, _ = curves["f2"]
    say(f" {k}       {theory_success(N, 1, k):.3f}  {e1[k]:.3f}  {a1[k]:.3f}  |      {theory_success(N, M2, k):.3f}  {e2[k]:.3f}  {a2[k]:.3f}")
say(f"\nЗайві ітерації: для f2 при R = {R1} P_succ = {curves['f2'][0][R1]:.3f} замість {curves['f2'][0][R2]:.3f} при R = {R2}")

say(f"\n=== BBHT (lambda = 6/5), M невідоме ===")
bb = BBHT(seed=SEED)
log = []
found, q = bb.find_all(F2, log)
say("Один запуск find_all з журналом (m — верхня межа, j — кількість ітерацій Гровера):")
for row in log:
    if row[0] == "end":
        res = label(row[1], n) if row[1] is not None else "не знайдено -> зупинка"
        say(f"    ---- пошук завершено: {res}, запитів {row[2]}")
    else:
        m, j, x, ok, qq = row
        say(f"    m = {m:5.2f}, j = {j}, виміряно {label(x, n)}, f = {ok}")
say(f"  Знайдено: {[label(s, n) for s in found]}, усього запитів до оракула: {q}")

single_q = {"f1": [], "f2": []}
for f in (F1, F2):
    for _ in range(RUNS):
        x, qq = bb.search(f)
        if x is not None:
            single_q[f.name].append(qq)
all_sets = Counter()
all_q = []
for _ in range(RUNS):
    fs, qq = bb.find_all(F2)
    all_sets[tuple(sorted(label(s, n) for s in fs))] += 1
    all_q.append(qq)
say(f"\n{RUNS} запусків пошуку одного розв'язку:")
for name, M in (("f1", 1), ("f2", M2)):
    arr = np.array(single_q[name])
    say(f"  {name} (M = {M}): успіхів {len(arr)}/{RUNS}, середня кількість запитів {arr.mean():.2f} "
        f"(sqrt(N/M) = {math.sqrt(N / M):.2f})")
say(f"\n{RUNS} запусків find_all для f2 (з виключенням знайдених):")
for k, v in all_sets.most_common():
    say(f"  знайдена множина {list(k)}: {v} раз")
say(f"  середня кількість запитів {np.mean(all_q):.1f}")
out.close()

fig, axes = plt.subplots(1, 2, figsize=(10, 3.4))
ax = axes[0]
for name, color in (("f1", "#23373B"), ("f2", "#EB811B")):
    exact, emp, M = curves[name]
    ks = np.linspace(0, max(K), 200)
    ax.plot(ks, [math.sin((2 * k + 1) * math.asin(math.sqrt(M / N))) ** 2 for k in ks], "-", color=color, lw=1,
            label=f"{name}: теорія, M = {M}")
    ax.plot(list(K), emp, "o", color=color, ms=5, label=f"{name}: Aer")
ax.axvline(R1, color="red", ls="--", lw=0.8)
ax.annotate(f"R = {R1}: f2 лише {curves['f2'][0][R1]:.2f}", (R1, curves['f2'][0][R1]), textcoords="offset points",
            xytext=(8, -4), fontsize=8)
ax.set_xlabel("кількість ітерацій k")
ax.set_ylabel("P_succ(k)")
ax.set_ylim(0, 1.05)
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc="upper right")
ax.set_title("f2 при зайвих ітераціях", fontsize=9)
ax = axes[1]
bins = np.arange(0, max(max(single_q["f1"]), max(single_q["f2"])) + 2) - 0.5
ax.hist(single_q["f1"], bins=bins, alpha=0.7, color="#23373B", label="f1 (M = 1)")
ax.hist(single_q["f2"], bins=bins, alpha=0.7, color="#EB811B", label="f2 (M = 2)")
ax.set_xlabel("запитів до оракула до першого розв'язку")
ax.set_ylabel("кількість запусків")
ax.set_title(f"BBHT, {RUNS} запусків", fontsize=9)
ax.legend(fontsize=7)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task2_unknown_m.{ext}", dpi=200)
print("\nЗбережено results/ і figures/")
