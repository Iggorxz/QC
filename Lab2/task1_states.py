import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator

from grover_core import (MarkedStringOracle, append_diffusion, counts_to_int, data_amplitudes,
                         grover_circuit, grover_registers, label, optimal_iterations, theory_success)

n, N = 3, 8
W = [1, 0, 1]
SHOTS, SEED = 2048, 2026
oracle = MarkedStringOracle(n, W, "w")
w = oracle.solutions()[0]
R = optimal_iterations(N, 1)
theta = math.asin(1 / math.sqrt(N))

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
out = open("results/task1_states_n3.txt", "w", encoding="utf-8")


def say(s=""):
    print(s)
    out.write(s + "\n")


def show(title, amps):
    mu = amps.real.mean()
    say(f"\n=== {title} ===")
    say("  x1x2x3   амплітуда   ймовірність")
    for xv in range(N):
        mark = "  <- w" if xv == w else ""
        say(f"  {label(xv, n)}     {amps[xv].real:+.4f}     {abs(amps[xv]) ** 2:.4f}{mark}")
    say(f"  середнє значення амплітуди mu = {mu:+.4f}")
    return mu


x, outq, anc, aux, regs = grover_registers(oracle, "noancilla")
qc = QuantumCircuit(*regs)
qc.x(outq)
qc.h(outq)
qc.h(x)

say(f"n = {n}, N = {N}, позначений елемент w = {label(w, n)}, M = 1")
say(f"theta = arcsin(1/sqrt(N)) = {theta:.4f} рад, R = floor(pi/4 * sqrt(N)) = {R}")

snap = {}
snap[1] = data_amplitudes(Statevector(qc), n)
mu1 = show("Стан 1: H^n|0^n> ⊗ |->", snap[1])

oracle.append_oracle(qc, x, outq[0], anc, aux, "noancilla")
snap[2] = data_amplitudes(Statevector(qc), n)
mu2 = show("Стан 2: після оракула O_f (ітерація 1)", snap[2])
say(f"  Амплітуда w змінила знак; решта без змін. mu: {mu1:+.4f} -> {mu2:+.4f}")

append_diffusion(qc, x, aux, "noancilla")
snap[3] = data_amplitudes(Statevector(qc), n)
show("Стан 3: після дифузії D (ітерація 1)", snap[3])
say(f"  Перевірка 2*mu - alpha: для w {2 * mu2 - snap[2][w].real:+.4f}, для інших {2 * mu2 - snap[2][(w + 1) % N].real:+.4f}")
say(f"  P(w) після 1 ітерації = {abs(snap[3][w]) ** 2:.4f}, теорія sin^2(3 theta) = {theory_success(N, 1, 1):.4f}")

sv4 = Statevector(grover_circuit(oracle, R, measure=False))
snap[4] = data_amplitudes(sv4, n)
show(f"Стан 4: після R = {R} ітерацій", snap[4])
sim = AerSimulator(method="statevector", seed_simulator=SEED, max_parallel_threads=2)
counts = counts_to_int(sim.run(grover_circuit(oracle, R), shots=SHOTS).result().get_counts())
emp = counts.get(w, 0) / SHOTS
say(f"\nВимірювання ({SHOTS} запусків):")
for xv in range(N):
    say(f"  {label(xv, n)}: {counts.get(xv, 0)}")
say(f"Емпірична частота w = {emp:.4f}; теорія sin^2((2R+1) theta) = sin^2({2 * R + 1} theta) = {theory_success(N, 1, R):.4f}")
out.close()

fig, axes = plt.subplots(1, 4, figsize=(13, 3), sharey=False)
xs = np.arange(N)
names = ["Стан 1: H⊗n", "Стан 2: після O_f", "Стан 3: після D", f"Стан 4: після R={R}"]
for i, ax in enumerate(axes):
    if i < 3:
        vals = snap[i + 1].real
        ax.bar(xs, vals, color=["#EB811B" if v == w else "#23373B" for v in xs])
        ax.axhline(vals.mean(), color="red", lw=0.8, ls="--", label="середнє")
        ax.axhline(0, color="black", lw=0.5)
        ax.set_ylabel("амплітуда")
        ax.set_ylim(-0.5, 1.0)
        ax.legend(fontsize=7, loc="upper left")
    else:
        ax.bar(xs - 0.2, np.abs(snap[4]) ** 2, width=0.4, color="#23373B", label="теорія")
        ax.bar(xs + 0.2, [counts.get(v, 0) / SHOTS for v in xs], width=0.4, color="#EB811B", label=f"Aer, {SHOTS}")
        ax.set_ylabel("ймовірність")
        ax.legend(fontsize=7)
    ax.set_xticks(xs)
    ax.set_xticklabels([label(v, n) for v in xs], rotation=90, fontsize=7)
    ax.set_title(names[i], fontsize=9)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task1_states_n3.{ext}", dpi=200)
print("\nЗбережено results/ і figures/")
