import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector

from bb84_core import CNOT, CROSS, INTERCEPT, PLUS, STATE_NAME, Channel, prepare, sift

N = 100000
out = open("results/task2_attacks.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


def mutual_information(a, b):
    total = 0.0
    for x in (0, 1):
        for y in (0, 1):
            p = np.mean((a == x) & (b == y))
            if p > 0:
                total += p * np.log2(p / (np.mean(a == x) * np.mean(b == y)))
    return total


def report(name, attack):
    bits, ba, bb = ch.random_rounds(N)
    bob, eve, _, be = ch.send(bits, ba, bb, p_eve=1.0, attack=attack)
    idx = sift(ba, bb)
    a, b, e, basis = bits[idx], bob[idx], eve[idx], ba[idx]
    say(f"\n{name}: N = {N}, просіяно {len(idx)}")
    say("  базис      QBER    Єва вгадала")
    for label, mask in (("+", basis == PLUS), ("x", basis == CROSS), ("разом", np.ones(len(idx), bool))):
        say(f"  {label:6}   {np.mean(a[mask] != b[mask]):.4f}     {np.mean(a[mask] == e[mask]):.4f}")
    groups = be[idx] * 2 + basis if attack == INTERCEPT else basis
    info = sum(np.mean(groups == g) * mutual_information(a[groups == g], e[groups == g]) for g in np.unique(groups))
    say(f"  інформація Єви після оголошення базисів: {info:.4f} біта на біт ключа")
    if attack == INTERCEPT:
        right = be[idx] == basis
        say(f"  базис Єви збігся: {np.mean(right):.4f}; тоді QBER = {np.mean(a[right] != b[right]):.4f}, "
            f"інакше QBER = {np.mean(a[~right] != b[~right]):.4f}")


ch = Channel(seed=11)
report("Перехоплення та повторне надсилання, p_eve = 1", INTERCEPT)
report("Атака CNOT", CNOT)

say("\nСтани після CNOT (кубіт Аліси, кубіт Єви) і ймовірність помилки Боба:")
for basis in (PLUS, CROSS):
    for bit in (0, 1):
        qc = QuantumCircuit(2)
        prepare(qc, 0, bit, basis)
        qc.cx(0, 1)
        amp = Statevector(qc).data
        text = " ".join(f"{amp[a + 2 * e].real:+.4f}|{a}{e}>" for a in (0, 1) for e in (0, 1) if abs(amp[a + 2 * e]) > 1e-9)
        if basis == CROSS:
            qc.h(0)
        p_bob = Statevector(qc).probabilities([0])
        p_eve = Statevector(qc).probabilities([1])
        say(f"  {STATE_NAME[(bit, basis)]}: {text:28} помилка Боба {p_bob[1 - bit]:.2f}, Єва отримає правильний біт {p_eve[bit]:.2f}")
out.close()
