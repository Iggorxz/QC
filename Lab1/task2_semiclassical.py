import os
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit_aer import AerSimulator

from shor_core import analyse_order, counts_to_int, find_order, num_bits
from shor_opt import semiclassical_order_finding_circuit

N = 143
BASES = [int(s) for s in sys.argv[1:]] or [10, 3, 4]
SHOTS, SEED, THREADS = 2048, 2026, 2
n = num_bits(N)
m = 2 * n


def exact_distribution(a, N, m):
    r = 1
    while pow(a, r, N) != 1:
        r += 1
    Q = 2 ** m
    P = np.zeros(Q)
    for k in range(r):
        ind = np.zeros(Q)
        ind[k::r] = 1.0
        P += np.abs(np.fft.fft(ind)) ** 2
    return P / Q ** 2


os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
tag = "_".join(map(str, BASES))
out = open(f"results/task2_semiclassical_N{N}_a{tag}.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


sim = AerSimulator(method="statevector", seed_simulator=SEED, max_parallel_threads=THREADS)
say(f"N = {N}: напівкласична схема, кубітів n + 1 = {n + 1} (замість 3n = {3 * n}), m = {m} кроків")

for a in BASES:
    say(f"\n================ a = {a} ================")
    qc = semiclassical_order_finding_circuit(N, a)
    t0 = time.perf_counter()
    counts = counts_to_int(sim.run(qc, shots=SHOTS).result().get_counts())
    dt = time.perf_counter() - t0
    say(f"Моделювання: {dt:.2f} с, різних результатів: {len(counts)}")

    P = exact_distribution(a, N, m)
    emp = np.zeros(2 ** m)
    for y, c in counts.items():
        emp[y] = c / SHOTS
    tv = 0.5 * np.abs(emp - P).sum()
    rng = np.random.default_rng(0)
    noise = np.mean([0.5 * np.abs(rng.multinomial(SHOTS, P) / SHOTS - P).sum() for _ in range(50)])
    say(f"Відстань до точного розподілу 3n-схеми: TV = {tv:.3f} (шум вибірки для {SHOTS} запусків ≈ {noise:.3f})")

    r, log = find_order(counts, a, N, m)
    for y, c, coeffs, best, note in log[:6]:
        pq = f"{best[0]}/{best[1]}" if best else "-"
        say(f"  y = {y:5d} ({c:3d} разів): [{'; '.join(map(str, coeffs))}] -> {pq}: {note}")
    if r is None:
        say("Порядок не знайдено")
        continue
    res = analyse_order(a, r, N)
    say(f"Порядок r = {r}; {res['text']}")
    if res["status"] == "ok":
        say(f"Успіх: {N} = {res['factors'][0]} · {res['factors'][1]}")

    fig, ax = plt.subplots(figsize=(7, 3))
    xs = np.array(sorted(counts))
    ax.vlines(xs, 0, [counts[x] / SHOTS for x in xs], color="#EB811B", lw=1.2, label=f"напівкласична схема, {SHOTS} запусків")
    big = P > 1e-3
    ax.plot(np.arange(2 ** m)[big], P[big], ".", color="#23373B", ms=3, label="точний розподіл 3n-схеми")
    ax.set_xlim(-500, 2 ** m + 500)
    ax.set_xlabel("виміряне значення y")
    ax.set_ylabel("імовірність")
    ax.set_title(f"N = {N}, a = {a}: {n + 1} кубітів, r = {r}")
    ax.legend(loc="upper right", fontsize=7)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(f"figures/task2_semi_N{N}_a{a}.{ext}", dpi=200)
    plt.close(fig)

out.close()
print("\nЗбережено results/ і figures/")
