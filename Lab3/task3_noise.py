import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from bb84_core import PLUS, QBER_MAX, Channel, check_sample, eve_theory, qber_theory, sift
from variant import DELTA, P_EVE, Q_NOISE

SESSIONS, N = 200, 701
out = open("results/task3_noise.txt", "w", encoding="utf-8")


def say(s=""):
    print(s, flush=True)
    out.write(s + "\n")


def experiment(p_eve, q_noise):
    bits, ba, bb = ch.random_rounds(SESSIONS * N)
    bob, eve, _, _ = ch.send(bits, ba, bb, p_eve=p_eve, q_noise=q_noise)
    sessions = []
    for s in range(SESSIONS):
        part = slice(s * N, (s + 1) * N)
        idx = sift(ba[part], bb[part])
        a, b, e = bits[part][idx], bob[part][idx], eve[part][idx]
        test_qber, _, _ = check_sample(ch.rng, a, b, DELTA)
        sessions.append((np.mean(a != b), np.mean(a == e), test_qber > QBER_MAX))
    idx = sift(ba, bb)
    wrong = bits[idx] != bob[idx]
    plus = ba[idx] == PLUS
    res = np.array(sessions, dtype=float)
    return dict(qber=res[:, 0].mean(), std=res[:, 0].std(), eve=res[:, 1].mean(), eve_std=res[:, 1].std(),
                rejected=res[:, 2].mean(), plus=wrong[plus].mean(), cross=wrong[~plus].mean())


ch = Channel(seed=23)
say(f"{SESSIONS} сеансів по N = {N} кубітів, delta = {DELTA}, поріг {QBER_MAX}")
say("\nПараметри варіанта:")
say("  q     p    QBER+   QBERx   QBER   теорія   Єва    теорія  відхилено")


def row(q, p):
    r = experiment(p, q)
    say(f"{q:.2f}  {p:.1f}   {r['plus']:.4f}  {r['cross']:.4f}  {r['qber']:.4f}  {qber_theory(p, q):.4f}  "
        f"{r['eve']:.4f}  {eve_theory(p):.4f}   {r['rejected']:.3f}")
    return r


for q, p in ((0.0, 0.0), (Q_NOISE, 0.0), (0.0, P_EVE), (Q_NOISE, P_EVE)):
    row(q, p)
say(f"\nЗалежність від p_eve при q = {Q_NOISE}:")
ps = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
rs = [row(Q_NOISE, p) for p in ps]
p_crit = (QBER_MAX - Q_NOISE / 2) / (0.25 - Q_NOISE / 4)
say(f"\nСередній QBER досягає порогу {QBER_MAX} при p_eve = {p_crit:.3f}")
out.close()

fig, axes = plt.subplots(1, 2, figsize=(10, 3.5))
line = np.linspace(0, 1, 50)
axes[0].plot(line, qber_theory(line, Q_NOISE), "-", color="#23373B", label="теорія: 0.24p + 0.02")
axes[0].errorbar(ps, [r["qber"] for r in rs], yerr=[r["std"] for r in rs], fmt="o", color="#EB811B", capsize=3,
                 label="експеримент (±σ сеансу)")
axes[0].axhline(QBER_MAX, color="red", ls="--", lw=0.9, label="поріг 11%")
axes[0].axvline(p_crit, color="gray", ls=":", lw=1)
axes[0].annotate(f"p = {p_crit:.3f}", (p_crit, 0.01), textcoords="offset points", xytext=(5, 0), fontsize=8)
axes[0].set_ylabel("QBER")
axes[0].set_ylim(0, 0.32)
axes[1].plot(line, eve_theory(line), "-", color="#23373B", label="теорія: 0.5 + p/4")
axes[1].errorbar(ps, [r["eve"] for r in rs], yerr=[r["eve_std"] for r in rs], fmt="o", color="#EB811B", capsize=3,
                 label="експеримент (±σ сеансу)")
axes[1].set_ylabel("частка вгаданих Євою бітів")
axes[1].set_ylim(0.4, 0.85)
for ax in axes:
    ax.set_xlabel("ймовірність перехоплення p")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="upper left")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"figures/task3_noise.{ext}", dpi=200)
