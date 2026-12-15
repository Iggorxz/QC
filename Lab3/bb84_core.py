import math

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit_aer import AerSimulator

PLUS, CROSS = 0, 1
BASIS_NAME = {PLUS: "+", CROSS: "x"}
STATE_NAME = {(0, PLUS): "|0>", (1, PLUS): "|1>", (0, CROSS): "|+>", (1, CROSS): "|->"}
NO_ATTACK, INTERCEPT, CNOT = 0, 1, 2
QBER_MAX = 0.11


def prepare(qc, q, bit, basis):
    if bit:
        qc.x(q)
    if basis == CROSS:
        qc.h(q)


def measure_in_basis(qc, q, c, basis):
    if basis == CROSS:
        qc.h(q)
    qc.measure(q, c)


def round_circuit(bit, basis_a, basis_b, attack=NO_ATTACK, basis_e=PLUS, flip=0):
    q = QuantumRegister(1, "q")
    eve = ClassicalRegister(1, "eve")
    bob = ClassicalRegister(1, "bob")
    regs = [q]
    if attack == CNOT:
        e = QuantumRegister(1, "e")
        regs.append(e)
    qc = QuantumCircuit(*regs, eve, bob)
    prepare(qc, q[0], bit, basis_a)
    if attack == INTERCEPT:
        measure_in_basis(qc, q[0], eve[0], basis_e)
        qc.reset(q[0])
        with qc.if_test((eve, 1)):
            qc.x(q[0])
        if basis_e == CROSS:
            qc.h(q[0])
    elif attack == CNOT:
        qc.cx(q[0], e[0])
    if flip:
        qc.x(q[0])
    measure_in_basis(qc, q[0], bob[0], basis_b)
    if attack == CNOT:
        qc.measure(e[0], eve[0])
    return qc


class Channel:
    def __init__(self, seed=2026):
        self.rng = np.random.default_rng(seed)
        self.sim = AerSimulator(method="statevector", max_parallel_threads=2)

    def send(self, bits, bases_a, bases_b, p_eve=0.0, q_noise=0.0, attack=INTERCEPT):
        size = len(bits)
        attacked = self.rng.random(size) < p_eve
        bases_e = np.where(attacked & (attack == INTERCEPT), self.rng.integers(0, 2, size), PLUS)
        kinds = np.where(attacked, attack, NO_ATTACK)
        flips = (self.rng.random(size) < q_noise).astype(int)
        settings = np.stack([bits, bases_a, bases_b, kinds, bases_e, flips], axis=1)
        bob = np.zeros(size, dtype=int)
        eve = self.rng.integers(0, 2, size)
        unique, group = np.unique(settings, axis=0, return_inverse=True)
        group = group.ravel()
        for g, setting in enumerate(unique):
            rows = np.flatnonzero(group == g)
            qc = round_circuit(*(int(v) for v in setting))
            seed = int(self.rng.integers(2 ** 31))
            memory = self.sim.run(qc, shots=len(rows), memory=True, seed_simulator=seed).result().get_memory()
            answers = np.array([[int(v) for v in shot.split()] for shot in memory])
            bob[rows] = answers[:, 0]
            if setting[3] != NO_ATTACK:
                eve[rows] = answers[:, 1]
        return bob, eve, attacked, bases_e

    def random_rounds(self, size):
        return tuple(self.rng.integers(0, 2, size) for _ in range(3))


def sift(bases_a, bases_b):
    return np.flatnonzero(bases_a == bases_b)


def sample_size(sifted, delta):
    return math.ceil(delta * sifted - 1e-9)


def check_sample(rng, key_a, key_b, delta):
    order = rng.permutation(len(key_a))
    k = sample_size(len(key_a), delta)
    test, rest = np.sort(order[:k]), np.sort(order[k:])
    qber = float(np.mean(key_a[test] != key_b[test])) if k else 0.0
    return qber, key_a[rest], key_b[rest]


def qber_theory(p_eve, q_noise):
    plus = p_eve / 4 + q_noise - p_eve * q_noise / 2
    cross = p_eve / 4
    return (plus + cross) / 2


def eve_theory(p_eve):
    return 0.5 + p_eve / 4
