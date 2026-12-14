import os
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit_aer import AerSimulator

from shor_core import (analyse_order, counts_to_int, find_order, num_bits,
                       order_finding_circuit)

N = 143
BASES = [int(s) for s in sys.argv[1:]] or [10, 3, 4]
SHOTS, SEED = 2048, 2026
MULT = "matrix"
THREADS = 2
n = num_bits(N)
m = 2 * n

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
tag = "_".join(map(str, BASES))
out = open(f"results/task1_variant_N{N}_a{tag}.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


say(f"N = {N}: n = {n}, m = {m}, усього кубітів 3n = {3 * n}")
sim = AerSimulator(method="statevector", seed_simulator=SEED, max_parallel_threads=THREADS)

for a in BASES:
    say(f"\n================ a = {a} ================")
    qc = order_finding_circuit(N, a, barriers=False, mult=MULT)
    t0 = time.perf_counter()
    counts = counts_to_int(sim.run(qc, shots=SHOTS).result().get_counts())
    dt = time.perf_counter() - t0
    say(f"Моделювання: {dt:.1f} с, різних результатів вимірювання: {len(counts)}")

    r, log = find_order(counts, a, N, m)
    say("Найчастіші вимірювання і ланцюгові дроби:")
    for y, c, coeffs, best, note in log[:10]:
        cf = "; ".join(map(str, coeffs))
        pq = f"{best[0]}/{best[1]}" if best else "-"
        say(f"  x = {y:5d} ({c:4d} разів), phi = x/2^{m}: [{cf}] -> {pq}: {note}")

    if r is None:
        say("Порядок не знайдено — треба більше запусків")
        continue
    res = analyse_order(a, r, N)
    say(f"Порядок r = {r}")
    say(f"Висновок: {res['text']}")
    if res["status"] == "ok":
        say(f"Успіх: {N} = {res['factors'][0]} · {res['factors'][1]}")

    fig, ax = plt.subplots(figsize=(7, 3))
    xs = np.array(sorted(counts))
    ax.vlines(xs, 0, [counts[x] / SHOTS for x in xs], color="#EB811B", lw=1)
    for s in range(r):
        ax.axvline(s * 2 ** m / r, color="#23373B", lw=0.4, ls=":")
    ax.set_xlim(0, 2 ** m)
    ax.set_xlabel(f"виміряне значення x (пунктир: s·2^{m}/r, r = {r})")
    ax.set_ylabel("частота")
    ax.set_title(f"N = {N}, a = {a}, {SHOTS} запусків")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/task1_hist_N{N}_a{a}.{ext}", dpi=200)
    plt.close(fig)

out.close()
print("\nЗбережено results/ і figures/")
