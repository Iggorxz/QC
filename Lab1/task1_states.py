import os
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit, QuantumRegister
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator

from shor_core import (analyse_order, append_controlled_mult, counts_to_int,
                       denominator_from_measurement, find_order, iqft, num_bits,
                       order_finding_circuit, powers_by_squaring)

N, A, SHOTS, SEED = 15, 7, 2048, 2026
n = num_bits(N)
m = 2 * n

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)
out = open(f"results/task1_states_N{N}_a{A}.txt", "w", encoding="utf-8")


def say(s=""):
    print(s)
    out.write(s + "\n")


def amp_str(z):
    z = complex(np.round(z, 6))
    if abs(z.imag) < 1e-9:
        return f"{z.real:+.4f}"
    if abs(z.real) < 1e-9:
        return f"{z.imag:+.4f}i"
    return f"({z.real:+.4f}{z.imag:+.4f}i)"


def progression_str(xs):
    xs = sorted(xs)
    if len(xs) <= 4:
        return ", ".join(map(str, xs))
    step = xs[1] - xs[0]
    if all(xs[i + 1] - xs[i] == step for i in range(len(xs) - 1)):
        return f"{xs[0]}, {xs[1]}, ..., {xs[-1]} (крок {step}, усього {len(xs)})"
    return ", ".join(map(str, xs[:6])) + f", ... (усього {len(xs)})"


def describe(sv, title):
    say(f"\n=== {title} ===")
    groups = defaultdict(list)
    for idx, z in enumerate(sv.data):
        if abs(z) > 1e-9:
            x = idx & (2 ** m - 1)
            y = idx >> m
            groups[(y, amp_str(z))].append(x)
    for (y, a), xs in sorted(groups.items()):
        say(f"  амплітуда {a}:  |x>|y>, y = {y:2d},  x = {progression_str(xs)}")
    say(f"  ненульових доданків: {sum(len(v) for v in groups.values())}")


cnt = QuantumRegister(m, "x")
work = QuantumRegister(n, "y")
qc = QuantumCircuit(cnt, work)

say(f"N = {N}, a = {A}, n = {n} робочих кубітів, m = {m} кубітів оцінювання фази")
say("Позначення: |x>|y>, x — регістр оцінювання фази, y — робочий регістр.")

describe(Statevector(qc), "Стан 1: |0...0> ⊗ |0...0>")

qc.h(cnt)
qc.x(work[0])
describe(Statevector(qc), "Стан 2: після H на регістрі x і X на y_0 — 1/16 Σ_x |x>|1>")

for k, c in enumerate(powers_by_squaring(A, N, m)):
    say(f"  k = {k}: c = a^(2^k) mod N = {c}")
    append_controlled_mult(qc, c, N, n, cnt[k], work)
describe(Statevector(qc), "Стан 3: після контрольованих U_{a^(2^k)} — 1/16 Σ_x |x>|7^x mod 15>")

qc.compose(iqft(m), qubits=cnt, inplace=True)
sv4 = Statevector(qc)
describe(sv4, "Стан 4: після оберненого КПФ")

probs = sv4.probabilities(qargs=list(range(m)))
say("\n=== Стан 5: імовірності вимірювання регістра x (теорія) ===")
for x, p in enumerate(probs):
    if p > 1e-9:
        say(f"  P(x = {x:3d}) = {p:.4f}")

circ = order_finding_circuit(N, A, barriers=False)
sim = AerSimulator(method="statevector", seed_simulator=SEED)
counts = counts_to_int(sim.run(circ, shots=SHOTS).result().get_counts())
say(f"\nВимірювання в Qiskit Aer ({SHOTS} запусків):")
for x, c in sorted(counts.items()):
    say(f"  x = {x:3d}: {c}")

say("\nВідновлення r ланцюговими дробами:")
for x in sorted(counts):
    best, coeffs, convs = denominator_from_measurement(x, m, N)
    conv_s = ", ".join(f"{p}/{q}" for p, q in convs)
    say(f"  phi = {x}/{2 ** m}: [{'; '.join(map(str, coeffs))}] -> підхідні дроби {conv_s} -> q = {best[1]}, "
        f"{A}^{best[1]} mod {N} = {pow(A, best[1], N)}")

r, _ = find_order(counts, A, N, m)
res = analyse_order(A, r, N)
say(f"\nЗнайдений порядок r = {r}; {res['text']}")
out.close()

fig, ax = plt.subplots(figsize=(7, 3.2))
xs = np.arange(2 ** m)
ax.bar(xs, [counts.get(x, 0) / SHOTS for x in xs], width=3, color="#EB811B", label=f"Qiskit Aer, {SHOTS} запусків")
ax.plot(xs[probs > 1e-9], probs[probs > 1e-9], "o", color="#23373B", ms=5, label="теорія")
ax.set_xlabel("виміряне значення x")
ax.set_ylabel("імовірність")
ax.set_xticks([0, 64, 128, 192, 255])
ax.set_ylim(0, 0.4)
ax.legend(loc="upper center", ncol=2)
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task1_hist_N{N}_a{A}.{ext}", dpi=200)
print("\nЗбережено results/ і figures/")
