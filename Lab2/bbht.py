import math

import numpy as np
from qiskit_aer import AerSimulator

from grover_core import MarkedStringOracle, counts_to_int, grover_circuit, int_to_bits


class ExcludingOracle:
    def __init__(self, base, excluded):
        self.base = base
        self.excluded = list(excluded)
        self.n = base.n
        self.factors = getattr(base, "factors", [((i + 1,), 0) for i in range(base.n)])
        self.n_terms = base.n_terms
        self.name = f"{base.name} без {len(self.excluded)}"

    def evaluate(self, bits):
        return int(self.base.evaluate(bits) and tuple(bits) not in {tuple(int_to_bits(s, self.n)) for s in self.excluded})

    def append_oracle(self, qc, x, out, anc, aux, mode):
        self.base.append_oracle(qc, x, out, anc, aux, mode)
        for s in self.excluded:
            MarkedStringOracle(self.n, int_to_bits(s, self.n)).append_oracle(qc, x, out, anc, aux, mode)


class BBHT:
    def __init__(self, lam=6 / 5, cap_factor=9.0, seed=2026, threads=2):
        self.lam = lam
        self.cap_factor = cap_factor
        self.rng = np.random.default_rng(seed)
        self.sim = AerSimulator(method="statevector", max_parallel_threads=threads)

    def measure(self, oracle, j):
        seed = int(self.rng.integers(2 ** 31))
        counts = self.sim.run(grover_circuit(oracle, j), shots=1, seed_simulator=seed).result().get_counts()
        return next(iter(counts_to_int(counts)))

    def search(self, oracle, log=None):
        N = 2 ** oracle.n
        m = 1.0
        queries = 0
        cap = self.cap_factor * math.sqrt(N)
        while queries <= cap:
            j = int(self.rng.integers(0, math.ceil(m)))
            x = self.measure(oracle, j)
            queries += j + 1
            ok = oracle.evaluate(int_to_bits(x, oracle.n))
            if log is not None:
                log.append((m, j, x, ok, queries))
            if ok:
                return x, queries
            m = min(self.lam * m, math.sqrt(N))
        return None, queries

    def find_all(self, oracle, log=None):
        found = []
        total = 0
        while True:
            current = ExcludingOracle(oracle, found) if found else oracle
            x, q = self.search(current, log)
            total += q
            if log is not None:
                log.append(("end", x, q))
            if x is None:
                return found, total
            found.append(x)
