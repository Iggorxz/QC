from math import comb

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bb84_core import Channel, sample_size, sift
from variant import DELTA, KEY_LENGTH

SESSIONS = 1000
TARGET = 0.99


def success(n, s_min):
    return sum(comb(n, s) for s in range(s_min, n + 1)) / 2 ** n


s_min = next(s for s in range(KEY_LENGTH, 10000) if s - sample_size(s, DELTA) >= KEY_LENGTH)
n_min = next(n for n in range(s_min, 10000) if success(n, s_min) > TARGET)
points = [640, 660, 680, n_min, 720, 740]

out = open("results/task1_length.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


say(f"L = {KEY_LENGTH}, delta = {DELTA}: треба щонайменше {s_min} просіяних бітів")
say(f"Мінімальне N = {n_min}: P = {success(n_min, s_min):.4f}; для N = {n_min - 1}: P = {success(n_min - 1, s_min):.4f}")
say(f"\n  N   теорія  {SESSIONS} сеансів  середня довжина  мінімальна")
ch = Channel(seed=7)
measured = []
for n in points:
    bits, ba, bb = ch.random_rounds(SESSIONS * n)
    bob, _, _, _ = ch.send(bits, ba, bb)
    lengths = []
    for s in range(SESSIONS):
        part = slice(s * n, (s + 1) * n)
        idx = sift(ba[part], bb[part])
        assert np.array_equal(bits[part][idx], bob[part][idx])
        lengths.append(len(idx) - sample_size(len(idx), DELTA))
    lengths = np.array(lengths)
    measured.append(np.mean(lengths >= KEY_LENGTH))
    say(f"{n:>4}  {success(n, s_min):.4f}     {measured[-1]:.3f}         {lengths.mean():.1f}          {lengths.min()}")

hits = []
for seed in range(500, 510):
    ch = Channel(seed=seed)
    bits, ba, bb = ch.random_rounds(SESSIONS * n_min)
    bob, _, _, _ = ch.send(bits, ba, bb)
    sifted = (ba == bb).reshape(SESSIONS, n_min).sum(axis=1)
    hits.append(sum(s - sample_size(int(s), DELTA) >= KEY_LENGTH for s in sifted) / SESSIONS)
p = success(n_min, s_min)
say(f"\nДовша перевірка N = {n_min}: 10 серій по {SESSIONS} сеансів, від {min(hits):.3f} до {max(hits):.3f}, "
    f"разом {np.mean(hits):.4f} ± {(p * (1 - p) / (10 * SESSIONS)) ** 0.5:.4f}")
out.close()

fig, ax = plt.subplots(figsize=(6, 3.4))
ns = np.arange(620, 761)
ax.plot(ns, [success(int(n), s_min) for n in ns], "-", color="#23373B", label="теорія")
ax.plot(points, measured, "o", color="#EB811B", label=f"експеримент, {SESSIONS} сеансів")
ax.axhline(TARGET, color="red", ls="--", lw=0.8, label="99%")
ax.axvline(n_min, color="gray", ls=":", lw=1)
ax.annotate(f"N = {n_min}", (n_min, 0.6), textcoords="offset points", xytext=(5, 0), fontsize=8)
ax.set_xlabel("кількість переданих кубітів N")
ax.set_ylabel(f"P(довжина ключа ≥ {KEY_LENGTH})")
ax.set_ylim(0.2, 1.03)
ax.grid(alpha=0.3)
ax.legend(fontsize=7, loc="lower right")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task1_length.{ext}", dpi=200)
