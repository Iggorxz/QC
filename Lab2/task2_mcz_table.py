import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister, transpile
from qiskit_aer import AerSimulator

from grover_core import (MODES, ChainPredicate, append_diffusion, counts_to_int, grover_circuit,
                         mcx_aux_needed, optimal_iterations)

NS = [4, 6, 8, 10]
BASIS = ["cx", "u"]
SHOTS = 1024
LABELS = {"noancilla": "без допоміжних (Qiskit)", "vchain": "v-chain, CCX",
          "vchain_rel": "v-chain, RCCX"}

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
sim = AerSimulator(method="statevector", seed_simulator=1, max_parallel_threads=2)


def diffusion_only(n, mode):
    x = QuantumRegister(n, "x")
    k = mcx_aux_needed(n - 1, mode)
    regs = [x] + ([QuantumRegister(k, "a")] if k else [])
    qc = QuantumCircuit(*regs)
    append_diffusion(qc, x, regs[1] if k else [], mode)
    return qc


rows = []
for n in NS:
    oracle = ChainPredicate(n)
    sol = oracle.solutions()[0]
    R = optimal_iterations(2 ** n, 1)
    for mode in MODES:
        d = transpile(diffusion_only(n, mode), basis_gates=BASIS, optimization_level=1)
        full = transpile(grover_circuit(oracle, R, mode), basis_gates=BASIS, optimization_level=1)
        t0 = time.perf_counter()
        counts = counts_to_int(sim.run(full, shots=SHOTS).result().get_counts())
        dt = time.perf_counter() - t0
        rows.append(dict(n=n, mode=mode, R=R, qubits=full.num_qubits,
                         d_cx=d.count_ops().get("cx", 0), d_depth=d.depth(),
                         f_cx=full.count_ops().get("cx", 0), f_depth=full.depth(),
                         time=dt, p=counts.get(sol, 0) / SHOTS))
        print(rows[-1], flush=True)

lines = ["Оператор дифузії D (MCZ на n кубітах) і повна схема Гровера з R ітераціями, базис {cx, u}",
         f"{'n':>3} {'режим':32} {'кубітів':>8} {'CX у D':>7} {'глиб. D':>8} {'R':>3} {'CX схеми':>9} "
         f"{'глиб. схеми':>12} {'час, с':>7} {'P_succ':>7}"]
for r in rows:
    lines.append(f"{r['n']:>3} {LABELS[r['mode']]:32} {r['qubits']:>8} {r['d_cx']:>7} {r['d_depth']:>8} {r['R']:>3} "
                 f"{r['f_cx']:>9} {r['f_depth']:>12} {r['time']:>7.2f} {r['p']:>7.3f}")
with open("results/task2_mcz_table.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))

fig, axes = plt.subplots(1, 2, figsize=(9, 3.3))
for mode, color in zip(MODES, ("#23373B", "#EB811B", "#4C9A2A")):
    rs = [r for r in rows if r["mode"] == mode]
    axes[0].plot([r["n"] for r in rs], [r["d_cx"] for r in rs], "o-", color=color, label=LABELS[mode])
    axes[1].plot([r["n"] for r in rs], [r["d_depth"] for r in rs], "o-", color=color, label=LABELS[mode])
axes[0].set_ylabel("кількість CX в D")
axes[1].set_ylabel("глибина D після транспіляції")
for ax in axes:
    ax.set_xlabel("n")
    ax.set_xticks(NS)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task2_mcz.{ext}", dpi=200)
print("\nЗбережено results/ і figures/")
