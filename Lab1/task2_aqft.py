import os
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator

from shor_core import counts_to_int, denominator_from_measurement, find_order, iqft, num_bits
from shor_opt import semiclassical_order_finding_circuit

N = 143
BASES = [10, 3, 4]
K_LIST = [1, 2, 3, 4, 5, 6, 8, None]
SHOTS, SEED, THREADS = 1024, 2026, 2
n = num_bits(N)
m = 2 * n
Q = 2 ** m


def order(a):
    r = 1
    while pow(a, r, N) != 1:
        r += 1
    return r


def distribution(a, k_max):
    r = order(a)
    circ = iqft(m, k_max)
    P = np.zeros(Q)
    for k in range(r):
        ind = np.zeros(Q, dtype=complex)
        ind[k::r] = 1.0
        ind /= np.linalg.norm(ind)
        P += (len(range(k, Q, r)) / Q) * Statevector(ind).evolve(circ).probabilities()
    return P, r


def metrics(P, a, r):
    peaks = set()
    for s in range(r):
        c = round(s * Q / r)
        peaks.update(((c - 1) % Q, c, (c + 1) % Q))
    p_peak = sum(P[y] for y in peaks)
    p_r = 0.0
    for y in np.nonzero(P > 1e-7)[0]:
        best, _, _ = denominator_from_measurement(int(y), m, N)
        if best and best[1] > 1 and best[1] % r == 0 and pow(a, best[1], N) == 1:
            p_r += P[y]
    return p_peak, p_r


def cp_count(k_max):
    return sum(1 for j in range(m) for k in range(j) if k_max is None or j - k <= k_max)


os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
out = open(f"results/task2_aqft_N{N}.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


say(f"N = {N}, m = {m}. Точний розрахунок розподілу для кожного k_max")
say(f"{'k_max':>6} {'CP у 3n-IQFT':>13} {'умовних P у напівкл.':>21} | " +
    " | ".join(f"a={a}: P_peak  P_r " for a in BASES))
table = {}
for k in K_LIST:
    row = []
    for a in BASES:
        P, r = distribution(a, k)
        row.append(metrics(P, a, r))
    table[k] = row
    ks = "точне" if k is None else str(k)
    say(f"{ks:>6} {cp_count(k):>13} {cp_count(k):>21} | " +
        " | ".join(f"{pp:12.3f} {pr:5.3f}" for pp, pr in row))

say(f"\nНапівкласична схема (9 кубітів), a = 4, {SHOTS} запусків:")
sim = AerSimulator(method="statevector", seed_simulator=SEED, max_parallel_threads=THREADS)
for k in [1, 2, 3, None]:
    qc = semiclassical_order_finding_circuit(N, 4, k_max=k)
    t0 = time.perf_counter()
    counts = counts_to_int(sim.run(qc, shots=SHOTS).result().get_counts())
    dt = time.perf_counter() - t0
    r, _ = find_order(counts, 4, N, m)
    ks = "точне" if k is None else str(k)
    say(f"  k_max = {ks:>5}: знайдений r = {r}, різних результатів {len(counts)}, час {dt:.1f} с")

fig, axes = plt.subplots(1, 2, figsize=(9, 3.2))
xs = [k for k in K_LIST if k is not None]
for i, a in enumerate(BASES):
    axes[0].plot(xs, [table[k][i][0] for k in xs], "o-", label=f"a = {a}")
    axes[1].plot(xs, [table[k][i][1] for k in xs], "o-", label=f"a = {a}")
for ax, title in zip(axes, ["P(потрапити в пік s·2^m/r ± 1)", "P(один вимір дає r)"]):
    ax.set_xlabel("k_max")
    ax.set_title(title, fontsize=9)
    ax.set_ylim(0, 1.02)
    ax.grid(alpha=0.3)
axes[0].legend(fontsize=8)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task2_aqft_N{N}.{ext}", dpi=200)
out.close()
print("\nЗбережено results/ і figures/")
