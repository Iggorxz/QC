import json
import sys
import time

from qiskit_aer import AerSimulator

from grover_core import ChainPredicate, counts_to_int, grover_circuit, label, optimal_iterations

n, shots = int(sys.argv[1]), int(sys.argv[2])
oracle = ChainPredicate(n)
R = optimal_iterations(2 ** n, 1)
t0 = time.perf_counter()
qc = grover_circuit(oracle, R)
t_build = time.perf_counter() - t0
sim = AerSimulator(method="statevector", seed_simulator=2026, max_parallel_threads=2)
t0 = time.perf_counter()
counts = counts_to_int(sim.run(qc, shots=shots).result().get_counts())
t_sim = time.perf_counter() - t0
top = max(counts, key=counts.get)
print(json.dumps({"n": n, "N": 2 ** n, "R": R, "qubits": qc.num_qubits, "shots": shots, "t_build": t_build,
                  "t_sim": t_sim, "found": label(top, n), "correct": oracle.evaluate([int(c) for c in label(top, n)]),
                  "p_succ": counts.get(oracle.solutions()[0], 0) / shots if n <= 16 else counts[top] / shots}))
