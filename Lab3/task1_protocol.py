import numpy as np

from bb84_core import BASIS_NAME, STATE_NAME, Channel, check_sample, sift
from variant import BASES_A, BASES_B, BITS_A, DELTA

out = open("results/task1_protocol.txt", "w", encoding="utf-8")


def say(s=""):
    print(s)
    out.write(s + "\n")


ch = Channel(seed=2026)
bob, _, _, _ = ch.send(BITS_A, BASES_A, BASES_B)
same = BASES_A == BASES_B
say("12 раундів варіанта 3 (без Єви і шуму)")
say(" i  біт A  базис A  стан  базис B  біт B  збіг  ключ")
for i in range(12):
    say(f"{i + 1:>2}    {BITS_A[i]}      {BASIS_NAME[BASES_A[i]]}      {STATE_NAME[(BITS_A[i], BASES_A[i])]}"
        f"     {BASIS_NAME[BASES_B[i]]}       {bob[i]}     {'так' if same[i] else 'ні ':3}   {bob[i] if same[i] else '-'}")
idx = sift(BASES_A, BASES_B)
say(f"Ключ Аліси: {''.join(map(str, BITS_A[idx]))}, ключ Боба: {''.join(map(str, bob[idx]))}, раунди {list(map(int, idx + 1))}")

N = 1000
bits, ba, bb = ch.random_rounds(N)
bob, _, _, _ = ch.send(bits, ba, bb)
idx = sift(ba, bb)
qber, ka, kb = check_sample(ch.rng, bits[idx], bob[idx], DELTA)
say(f"\nВипадковий сеанс, N = {N}: просіяно {len(idx)}, перевірено {len(idx) - len(ka)}, QBER = {qber:.3f}, "
    f"лишилось {len(ka)} бітів, ключі однакові: {bool(np.array_equal(ka, kb))}")
out.close()
