import math

from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister

from shor_core import append_controlled_mult, num_bits, powers_by_squaring


def semiclassical_order_finding_circuit(N, a, m=None, k_max=None, mult="matrix"):
    if math.gcd(a, N) != 1:
        raise ValueError("a має бути взаємно простим з N")
    n = num_bits(N)
    if m is None:
        m = 2 * n
    ctrl = QuantumRegister(1, "q")
    work = QuantumRegister(n, "y")
    c = ClassicalRegister(m, "c")
    qc = QuantumCircuit(ctrl, work, c)
    qc.x(work[0])

    powers = powers_by_squaring(a, N, m)
    for t in range(m):
        qc.h(ctrl[0])
        append_controlled_mult(qc, powers[m - 1 - t], N, n, ctrl[0], work, mult)
        for l in range(t):
            d = t - l
            if k_max is None or d <= k_max:
                with qc.if_test((c[l], 1)):
                    qc.p(-math.pi / 2 ** d, ctrl[0])
        qc.h(ctrl[0])
        qc.measure(ctrl[0], c[t])
        if t < m - 1:
            qc.reset(ctrl[0])
    return qc
