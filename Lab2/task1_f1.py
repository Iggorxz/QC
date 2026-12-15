import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator

from grover_core import (counts_to_int, data_amplitudes, grover_circuit, label, optimal_iterations,
                         theory_success)
from variant import F1

n, N = 4, 16
K = range(6)
SHOTS, SEED = 2048, 2026
sols = F1.solutions()
M = len(sols)
R = optimal_iterations(N, M)

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
out = open("results/task1_f1.txt", "w", encoding="utf-8")


def say(s=""):
    print(s)
    out.write(s + "\n")


say("f1(x) = ¬x1 ∧ (x1 ⊕ x2) ∧ (x2 ⊕ ¬x3) ∧ (x3 ⊕ x4)")
say(f"Розв'язки (класична перевірка таблиці істинності): {[label(s, n) for s in sols]}, M = {M}, R = {R}")
qc = grover_circuit(F1, 1)
say(f"Кубітів у схемі: {qc.num_qubits} (x: 4, out: 1, допоміжні t: {F1.n_terms})")

sim = AerSimulator(method="statevector", seed_simulator=SEED, max_parallel_threads=2)
exact, emp, theo, found = [], [], [], []
say(f"\n k   теорія   точно    Aer ({SHOTS})   найчастіший результат")
for k in K:
    p = sum(abs(data_amplitudes(Statevector(grover_circuit(F1, k, measure=False)), n)[s]) ** 2 for s in sols)
    counts = counts_to_int(sim.run(grover_circuit(F1, k), shots=SHOTS).result().get_counts())
    e = sum(counts.get(s, 0) for s in sols) / SHOTS
    top = max(counts, key=counts.get)
    exact.append(p)
    emp.append(e)
    theo.append(theory_success(N, M, k))
    found.append(top)
    say(f" {k}   {theo[-1]:.4f}   {p:.4f}   {e:.4f}         {label(top, n)} ({counts[top]})")
say(f"\nПри R = {R}: P_succ = {exact[R]:.4f}, знайдений розв'язок x* = {label(found[R], n)}")
out.close()

fig, ax = plt.subplots(figsize=(6, 3.4))
ax.plot(list(K), theo, "-", color="#23373B", label="теорія sin²((2k+1)θ)")
ax.plot(list(K), exact, "o", color="#23373B", ms=5, label="точно (Statevector)")
ax.plot(list(K), emp, "s", mfc="none", color="#EB811B", ms=8, label=f"Aer, {SHOTS} запусків")
ax.axvline(R, color="red", ls="--", lw=0.8)
ax.annotate(f"R = {R}, x* = {label(found[R], n)}\nP = {exact[R]:.3f}", (R, exact[R]),
            textcoords="offset points", xytext=(10, -30), fontsize=8)
ax.set_xlabel("кількість ітерацій k")
ax.set_ylabel("P_succ(k)")
ax.set_ylim(0, 1.05)
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc="lower center")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task1_f1.{ext}", dpi=200)
print("\nЗбережено results/ і figures/")
