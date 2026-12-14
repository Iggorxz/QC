import math
from fractions import Fraction

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit.circuit.library import UnitaryGate


def num_bits(N):
    return N.bit_length()


def powers_by_squaring(a, N, m):
    c = a % N
    out = []
    for _ in range(m):
        out.append(c)
        c = (c * c) % N
    return out


def mult_mod_permutation(c, N, n):
    if math.gcd(c, N) != 1:
        raise ValueError("c має бути взаємно простим з N")
    perm = list(range(2 ** n))
    for y in range(N):
        perm[y] = (c * y) % N
    return perm


def permutation_transpositions(perm):
    seen = [False] * len(perm)
    out = []
    for s in range(len(perm)):
        if seen[s]:
            continue
        cycle = []
        x = s
        while not seen[x]:
            seen[x] = True
            cycle.append(x)
            x = perm[x]
        for i in range(len(cycle) - 2, -1, -1):
            out.append((cycle[i], cycle[i + 1]))
    return out


def controlled_mult_circuit(c, N, n):
    qc = QuantumCircuit(n + 1, name=f"U_{c}")
    ctrl, work = 0, list(range(1, n + 1))
    frame = [0] * n
    for u, v in permutation_transpositions(mult_mod_permutation(c, N, n)):
        path = [u]
        g = u
        for b in range(n):
            if (u ^ v) >> b & 1:
                g ^= 1 << b
                path.append(g)
        steps = list(zip(path[:-1], path[1:]))
        for g0, g1 in steps + steps[-2::-1]:
            b = (g0 ^ g1).bit_length() - 1
            for i in range(n):
                need = 1 - (g0 >> i & 1)
                if i != b and frame[i] != need:
                    qc.x(work[i])
                    frame[i] = need
            qc.mcx([ctrl] + [work[i] for i in range(n) if i != b], work[b])
    for i in range(n):
        if frame[i]:
            qc.x(work[i])
    return qc


def controlled_mult_gate(c, N, n, label=None):
    perm = mult_mod_permutation(c, N, n)
    dim = 2 ** (n + 1)
    U = np.zeros((dim, dim), dtype=complex)
    for y in range(2 ** n):
        U[2 * y, 2 * y] = 1.0
        U[2 * perm[y] + 1, 2 * y + 1] = 1.0
    return UnitaryGate(U, label=label, check_input=False)


def iqft(m, k_max=None):
    name = "IQFT" if k_max is None else f"AQFT(k<={k_max})"
    qc = QuantumCircuit(m, name=name)
    for i in range(m // 2):
        qc.swap(i, m - 1 - i)
    for j in range(m):
        for k in range(j):
            d = j - k
            if k_max is None or d <= k_max:
                qc.cp(-math.pi / 2 ** d, k, j)
        qc.h(j)
    return qc


def append_controlled_mult(qc, c, N, n, ctrl, work, mult="mcx", label=None):
    if c == 1:
        return
    if mult == "mcx":
        qc.compose(controlled_mult_circuit(c, N, n), qubits=[ctrl, *work], inplace=True)
    else:
        qc.append(controlled_mult_gate(c, N, n, label=label), [ctrl, *work])


def order_finding_circuit(N, a, m=None, k_max=None, measure=True, barriers=True, mult="mcx"):
    if math.gcd(a, N) != 1:
        raise ValueError("a має бути взаємно простим з N")
    n = num_bits(N)
    if m is None:
        m = 2 * n
    cnt = QuantumRegister(m, "x")
    work = QuantumRegister(n, "y")
    qc = QuantumCircuit(cnt, work)
    if measure:
        qc.add_register(ClassicalRegister(m, "c"))

    qc.h(cnt)
    qc.x(work[0])
    if barriers:
        qc.barrier(label="стан 2")

    for k, c in enumerate(powers_by_squaring(a, N, m)):
        append_controlled_mult(qc, c, N, n, cnt[k], work, mult, label=f"U^(2^{k})")
    if barriers:
        qc.barrier(label="стан 3")

    qc.compose(iqft(m, k_max), qubits=cnt, inplace=True)
    if barriers:
        qc.barrier(label="стан 4")

    if measure:
        qc.measure(cnt, qc.cregs[0])
    return qc


def continued_fraction(num, den):
    coeffs = []
    while den:
        q, rem = divmod(num, den)
        coeffs.append(q)
        num, den = den, rem
    return coeffs


def convergents(coeffs):
    p_prev, p = 1, coeffs[0]
    q_prev, q = 0, 1
    out = [(p, q)]
    for c in coeffs[1:]:
        p_prev, p = p, c * p + p_prev
        q_prev, q = q, c * q + q_prev
        out.append((p, q))
    return out


def denominator_from_measurement(y, m, N):
    coeffs = continued_fraction(y, 2 ** m)
    convs = convergents(coeffs)
    best = None
    for p, q in convs:
        if q < N:
            best = (p, q)
    return best, coeffs, convs


def find_order(counts, a, N, m, top=20):
    log = []
    denoms = []
    for y, cnt in sorted(counts.items(), key=lambda kv: -kv[1])[:top]:
        best, coeffs, _ = denominator_from_measurement(y, m, N)
        if best is None or best[1] == 1:
            log.append((y, cnt, coeffs, best, "q = 1, інформації немає"))
            continue
        q = best[1]
        ok = pow(a, q, N) == 1
        log.append((y, cnt, coeffs, best, "a^q = 1 (mod N)" if ok else "a^q != 1, q — можливо, дільник r"))
        denoms.append(q)

    candidates = set(denoms)
    for i, q1 in enumerate(denoms):
        for q2 in denoms[i + 1:]:
            candidates.add(math.lcm(q1, q2))
    valid = sorted(q for q in candidates if q < N and pow(a, q, N) == 1)
    return (valid[0] if valid else None), log


def analyse_order(a, r, N):
    if r % 2 == 1:
        return {"status": "odd", "text": f"порядок r = {r} непарний — метод не дає множників"}
    h = pow(a, r // 2, N)
    if h == N - 1:
        return {"status": "trivial", "h": h,
                "text": f"a^(r/2) = {h} = -1 (mod {N}) — тривіальний корінь, множників немає"}
    p = math.gcd(h - 1, N)
    q = math.gcd(h + 1, N)
    return {"status": "ok", "h": h, "factors": (p, q),
            "text": f"a^(r/2) = {h} (mod {N}); НСД({h}-1, {N}) = {p}, НСД({h}+1, {N}) = {q}"}


def counts_to_int(counts):
    out = {}
    for key, v in counts.items():
        y = int(key.replace(" ", ""), 2)
        out[y] = out.get(y, 0) + v
    return out


def fraction_str(y, m):
    f = Fraction(y, 2 ** m)
    return f"{y}/{2 ** m} = {f.numerator}/{f.denominator}"
