import numpy as np

BITS_A = np.array([int(c) for c in "110010110100"])
BASES_A = np.array(["+x".index(c) for c in "+x+x++xx+xx+"])
BASES_B = np.array(["+x".index(c) for c in "++xx+xx++x+x"])
DELTA = 0.2
Q_NOISE = 0.04
P_EVE = 0.6
KEY_LENGTH = 256
