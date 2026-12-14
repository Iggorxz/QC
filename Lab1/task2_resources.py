import sys
import time
from collections import Counter

from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

from shor_core import controlled_mult_circuit, iqft, num_bits, order_finding_circuit, powers_by_squaring
from shor_opt import semiclassical_order_finding_circuit

N, A, K = 143, 4, 4
BASIS = ["cx", "u"]
n = num_bits(N)
m = 2 * n
MEASURED_TIME = {"A": 315.8, "C": 26.8}


def tr(qc):
    t = transpile(qc, basis_gates=BASIS, optimization_level=1)
    return Counter(t.count_ops()), t.depth()


powers = powers_by_squaring(A, N, m)
u_cache = {}
for c in set(powers):
    if c != 1:
        u_cache[c] = tr(controlled_mult_circuit(c, N, n))
U_ops, U_depth = Counter(), 0
for c in powers:
    if c != 1:
        U_ops += u_cache[c][0]
        U_depth += u_cache[c][1]


def iqft_block(k_max):
    return tr(iqft(m, k_max))


def semi_block(k_max):
    ops, depth = Counter(), 0
    for t in range(m):
        cond = sum(1 for l in range(t) if k_max is None or t - l <= k_max)
        step = 2 + cond
        ops["u"] += step
        ops["measure"] += 1
        ops["reset"] += 1 if t < m - 1 else 0
        ops["if_else"] += cond
        depth += step + 2
    return ops, depth


rows = []
for name, k in [("A", None), ("B", K)]:
    q_ops, q_depth = iqft_block(k)
    ops = U_ops + q_ops + Counter({"u": m + 1, "measure": m})
    rows.append((name, f"3n, IQFT{'' if k is None else f' (AQFT k≤{k})'}", 3 * n, ops, 1 + U_depth + q_depth + 1))
for name, k in [("C", None), ("D", K)]:
    s_ops, s_depth = semi_block(k)
    ops = U_ops + s_ops + Counter({"u": 1})
    rows.append((name, f"n+1, напівкл.{'' if k is None else f' (AQFT k≤{k})'}", n + 1, ops, 1 + U_depth + s_depth))

times = dict(MEASURED_TIME)
if "--time" in sys.argv:
    sim = AerSimulator(method="statevector", seed_simulator=1, max_parallel_threads=2)
    for name, k, semi in [("B", K, False), ("D", K, True)]:
        qc = (semiclassical_order_finding_circuit(N, A, k_max=k) if semi
              else order_finding_circuit(N, A, k_max=k, barriers=False, mult="matrix"))
        t0 = time.perf_counter()
        sim.run(qc, shots=2048).result()
        times[name] = time.perf_counter() - t0
        print(f"  час {name}: {times[name]:.1f} с", flush=True)

lines = [f"N = {N}, a = {A}, n = {n}, m = {m}; базис транспіляції {{cx, u}}",
         f"Блоки U: {sum(1 for c in powers if c != 1)} шт., у сумі {U_ops['cx']} CX, глибина {U_depth}",
         "",
         f"{'':2} {'схема':28} {'кубітів':>7} {'усього вент.':>13} {'CX':>9} {'CX поза U':>10} {'глибина':>9} {'час, с':>8}"]
for name, label, q, ops, depth in rows:
    total = sum(v for k, v in ops.items() if k not in ("measure", "reset"))
    t = times.get(name)
    lines.append(f"{name:2} {label:28} {q:>7} {total:>13} {ops['cx']:>9} {ops['cx'] - U_ops['cx']:>10} {depth:>9} "
                 f"{(f'{t:.1f}' if t else '-'):>8}")
lines.append("")
lines.append("Однокубітні умовні фазові обертання в C/D (if_else): "
             + ", ".join(f"{name}: {ops['if_else']}" for name, _, _, ops, _ in rows[2:]))
with open(f"results/task2_resources_N{N}.txt", "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print("\n".join(lines))
