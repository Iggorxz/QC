import math

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.circuit.library import RCCXGate

MODES = ("noancilla", "vchain", "vchain_rel")


def mcx_aux_needed(k, mode):
    return 0 if mode == "noancilla" or k <= 2 else k - 2


def apply_mcx(qc, controls, target, mode="noancilla", aux=()):
    k = len(controls)
    if k == 0:
        qc.x(target)
        return
    if k == 1:
        qc.cx(controls[0], target)
        return
    if k == 2:
        qc.ccx(controls[0], controls[1], target)
        return
    if mode == "noancilla":
        qc.mcx(list(controls), target)
        return
    a = list(aux)[: k - 2]
    if len(a) < k - 2:
        raise ValueError("недостатньо допоміжних кубітів")
    chain = [(controls[0], controls[1], a[0])]
    for i in range(1, k - 2):
        chain.append((controls[i + 1], a[i - 1], a[i]))
    for c1, c2, t in chain:
        if mode == "vchain_rel":
            qc.append(RCCXGate(), [c1, c2, t])
        else:
            qc.ccx(c1, c2, t)
    qc.ccx(controls[k - 1], a[k - 3], target)
    for c1, c2, t in reversed(chain):
        if mode == "vchain_rel":
            qc.append(RCCXGate().inverse(), [c1, c2, t])
        else:
            qc.ccx(c1, c2, t)


class AffineAndPredicate:
    def __init__(self, n, factors, name="f"):
        self.n = n
        self.factors = [(tuple(v), int(c)) for v, c in factors]
        self.name = name
        self.n_terms = sum(1 for v, _ in self.factors if len(v) > 1)

    def evaluate(self, bits):
        return int(all((sum(bits[i - 1] for i in v) + c) % 2 == 1 for v, c in self.factors))

    def solutions(self):
        return [x for x in range(2 ** self.n) if self.evaluate(int_to_bits(x, self.n))]

    def append_oracle(self, qc, x, out, anc, aux, mode):
        ops = []
        j = 0
        lits = []
        for v, c in self.factors:
            want = 1 - c
            if len(v) == 1:
                q = x[v[0] - 1]
                if want == 0:
                    ops.append(("x", q))
                lits.append(q)
            else:
                t = anc[j]
                j += 1
                for i in v:
                    ops.append(("cx", x[i - 1], t))
                if want == 0:
                    ops.append(("x", t))
                lits.append(t)
        ops.sort(key=lambda op: op[0] != "cx")
        for op in ops:
            getattr(qc, op[0])(*op[1:])
        apply_mcx(qc, lits, out, mode, aux)
        for op in reversed(ops):
            getattr(qc, op[0])(*op[1:])


class MarkedStringOracle:
    def __init__(self, n, target_bits, name="w"):
        self.n = n
        self.target = tuple(target_bits)
        self.name = name
        self.n_terms = 0

    def evaluate(self, bits):
        return int(tuple(bits) == self.target)

    def solutions(self):
        return [bits_to_int(self.target)]

    def append_oracle(self, qc, x, out, anc, aux, mode):
        zeros = [x[i] for i, b in enumerate(self.target) if b == 0]
        for q in zeros:
            qc.x(q)
        apply_mcx(qc, list(x), out, mode, aux)
        for q in zeros:
            qc.x(q)


def int_to_bits(v, n):
    return [(v >> i) & 1 for i in range(n)]


def bits_to_int(bits):
    return sum(b << i for i, b in enumerate(bits))


def label(v, n):
    return "".join(str(b) for b in int_to_bits(v, n))


def append_diffusion(qc, x, aux, mode):
    n = len(x)
    qc.h(x)
    qc.x(x)
    qc.h(x[n - 1])
    apply_mcx(qc, list(x[: n - 1]), x[n - 1], mode, aux)
    qc.h(x[n - 1])
    qc.x(x)
    qc.h(x)
    qc.global_phase += math.pi


def grover_registers(oracle, mode):
    n = oracle.n
    k_oracle = len(oracle.factors) if hasattr(oracle, "factors") else n
    aux_n = max(mcx_aux_needed(k_oracle, mode), mcx_aux_needed(n - 1, mode))
    x = QuantumRegister(n, "x")
    out = QuantumRegister(1, "out")
    regs = [x, out]
    anc = QuantumRegister(oracle.n_terms, "t") if oracle.n_terms else []
    if oracle.n_terms:
        regs.append(anc)
    aux = QuantumRegister(aux_n, "a") if aux_n else []
    if aux_n:
        regs.append(aux)
    return x, out, anc, aux, regs


def grover_circuit(oracle, iterations, mode="noancilla", measure=True):
    x, out, anc, aux, regs = grover_registers(oracle, mode)
    qc = QuantumCircuit(*regs)
    qc.x(out)
    qc.h(out)
    qc.h(x)
    for _ in range(iterations):
        oracle.append_oracle(qc, x, out[0], anc, aux, mode)
        append_diffusion(qc, x, aux, mode)
    if measure:
        c = ClassicalRegister(oracle.n, "c")
        qc.add_register(c)
        qc.measure(x, c)
    return qc


def data_amplitudes(sv, n):
    v = np.asarray(sv.data)
    return (v[: 2 ** n] - v[2 ** n: 2 ** (n + 1)]) / math.sqrt(2)


def optimal_iterations(N, M):
    return math.floor(math.pi / 4 * math.sqrt(N / M))


def theory_success(N, M, k):
    theta = math.asin(math.sqrt(M / N))
    return math.sin((2 * k + 1) * theta) ** 2


def counts_to_int(counts):
    out = {}
    for key, v in counts.items():
        y = int(key.replace(" ", ""), 2)
        out[y] = out.get(y, 0) + v
    return out


class ChainPredicate:
    def __init__(self, n):
        self.n = n
        self.name = f"chain{n}"
        self.factors = [((1,), 1)] + [((i, i + 1), 0 if i % 2 else 1) for i in range(1, n)]
        self.n_terms = 0

    def evaluate(self, bits):
        return int(all((sum(bits[i - 1] for i in v) + c) % 2 == 1 for v, c in self.factors))

    def solutions(self):
        return [x for x in range(2 ** self.n) if self.evaluate(int_to_bits(x, self.n))]

    def append_oracle(self, qc, x, out, anc, aux, mode):
        n = self.n
        for i in range(n - 1, 0, -1):
            qc.cx(x[i - 1], x[i])
        flips = [x[0]] + [x[i] for i in range(1, n) if self.factors[i][1] == 1]
        for q in flips:
            qc.x(q)
        apply_mcx(qc, list(x), out, mode, aux)
        for q in flips:
            qc.x(q)
        for i in range(1, n):
            qc.cx(x[i - 1], x[i])
