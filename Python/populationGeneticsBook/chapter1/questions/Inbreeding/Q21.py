import numpy as np
from scipy.stats import chi2


def inbreeding_coefficient(H0, H):
    return (H0 - H) / H0


def inbreeding_genotype_frequencies(p, F):
    q = 1 - p

    P = p**2 + p * q * F
    Q = 2 * p * q * (1 - F)
    R = q**2 + p * q * F

    return P, Q, R

def self_breeding_coefficient(s):
    return s / (2 - s)

def hardy_weinberg_inbreeding(p, q, F):

    P = p**2 + p * q * F
    Q = 2 * p * q * (1 - F)
    R = q**2 + p * q * F

    return P, Q, R



pgm_aa = 15
pgm_ab = 6
pgm_bb = 14


s = .78
F = self_breeding_coefficient(s)

n = pgm_aa + pgm_ab + pgm_bb

p = (2 * pgm_aa + pgm_ab) / (2 * n)
q = 1 - p

P, Q , R = hardy_weinberg_inbreeding(p, q, F)

observed = np.array([pgm_aa, pgm_ab, pgm_bb])
expected = np.array([P, Q, R]) * n

print(f"p: {p:.4f}")
print(f"q: {q:.4f}")
print(f"F: {F:.4f}")
print(f"Expected counts: {expected}")

chi_square = np.sum((observed - expected)**2 / expected)

df = 1
p_value = chi2.sf(chi_square, df)

print(f"Chi-square: {chi_square:.4f}")
print(f"P-value: {p_value:.4f}")