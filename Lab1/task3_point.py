import json
import math
import sys
import time

from qiskit_aer import AerSimulator

from shor_core import analyse_order, counts_to_int, find_order, num_bits, order_finding_circuit
from shor_opt import semiclassical_order_finding_circuit

mode, N, a, shots, mult = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
n = num_bits(N)
m = 2 * n

t0 = time.perf_counter()
if mode == "std":
    qc = order_finding_circuit(N, a, barriers=False, mult=mult)
else:
    qc = semiclassical_order_finding_circuit(N, a, mult=mult)
t_build = time.perf_counter() - t0

sim = AerSimulator(method="statevector", seed_simulator=2026, max_parallel_threads=2)
t0 = time.perf_counter()
counts = counts_to_int(sim.run(qc, shots=shots).result().get_counts())
t_sim = time.perf_counter() - t0

r, _ = find_order(counts, a, N, m)
res = analyse_order(a, r, N) if r else {"status": "no_r"}
print(json.dumps({"mode": mode, "N": N, "n": n, "a": a, "qubits": qc.num_qubits, "shots": shots,
                  "mult": mult, "t_build": t_build, "t_sim": t_sim, "r": r,
                  "status": res["status"], "factors": res.get("factors")}))
