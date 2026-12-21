"""
maj.py -- MAJ E11: a compact analytic nuclear mass formula (11 free coefficients).

Returns the total ground-state binding energy B(Z, N) in MeV.

Reference
---------
A. J. Maldonado (ORCID 0009-0009-6819-954X), "AME2020 Analytic Nuclear Mass
Formulas BEST RMS 280 KeV (MAJ family)", Zenodo, v23,
https://doi.org/10.5281/zenodo.24767504 (DOI 10.5281/zenodo.24767504).

Model
-----
B(Z, N) = sum_{i=1..11} a_i t_i(Z, N), with A = Z + N, T = |N - Z| / 2,
I = (N - Z) / A:

   t1  = A                          t7  = H / A^(1/3)
   t2  = A^(2/3)                    t8  = H * A^(1/3)
   t3  = Cc                         t9  = sqrt(QQ) / A^(2/3)
   t4  = T(T+1) / A^(2/3)           t10 = sqrt(E) * A^(2/3)
   t5  = T(T+1) / A^(1/3)           t11 = W
   t6  = delta_np / A^(1/3)

Shell terms use the distance of Z and N to the nearest shell closures:
for X in {Z, N} and a node list M, X_lo is the largest node <= X, X_hi the
next node, n = X - X_lo, m = X_hi - X, D = X_hi - X_lo.
  * H  = m_Z (n_Z/D_Z)^1.5 + m_N (n_N/D_N)^1.5   (nodes SO for Z and N)
  * QQ = (n_Z m_Z / D_Z)(n_N m_N / D_N)           (nodes SO for Z and N)
  * E  = n_Z (m_Z/D_Z)^1.5 + n_N (m_N/D_N)^1.5   (Z: KE_Z, N: KE_N)
  * W  = exp[-((N-Z)/14.7)^2] + 0.45 cos[(pi/2) S2 / 7.1],
         S2 = n_Z m_Z / D_Z + n_N m_N / D_N      (Z: STD, N: SO)
  * Cc = [Z(Z-1) - (pi/2) (Z(Z-1))^(2/3)] / A^(1/3)
  * delta_np: pairing term, even-even (17/16)(2-|I|-I^2), odd-odd |I|-I^2,
    odd A: 1-|I| if the odd nucleon is the minority species, else 1.

Domain and accuracy
-------------------
Coefficients were fitted to AME2020 (nuclides with A >= 16). Valid for
2 <= Z <= 126 and 2 <= N <= 184 (inside the node lists); results for
A < 16 and for exotic nuclei far from the measured region are not validated.
Fit residual against AME2020: RMS 0.526 MeV over the 2484 nuclides with
A >= 16 (0.520 MeV over the 2457 with Z, N >= 8). Because the formula was
fitted to those same data, this is a fit residual, not a prediction test.

Only the standard library (math) is used.
"""
import math

_STD_Z = (2, 6, 8, 14, 20, 28, 50, 82, 126)
_SO = (2, 6, 14, 28, 50, 82, 126, 184)
_KE_Z = (2, 8, 14, 20, 28, 40, 50, 82, 126)
_KE_N = (2, 6, 8, 14, 16, 20, 28, 32, 50, 82, 126, 184)

# coefficients a_1 ... a_11 (MeV), same order as t1 ... t11 above
_COEF = (16.40199696, -22.01559468, -0.7604100905, -23.0303201,
         1.248048064, 6.119532286, -4.833668553, 0.1305765519,
         6.793823938, -0.0682066688, 6.549303995)


def _bracket(x, nodes):
    """Return (n, m, D) of x with respect to the node list."""
    if x >= nodes[-1]:
        lo, hi = nodes[-2], nodes[-1]
    elif x < nodes[0]:
        lo, hi = nodes[0], nodes[1]
    else:
        lo, hi = nodes[0], nodes[1]
        for i in range(len(nodes) - 1):
            if nodes[i] <= x < nodes[i + 1]:
                lo, hi = nodes[i], nodes[i + 1]
                break
    return x - lo, hi - x, hi - lo


def _terms(Z, N):
    A = Z + N
    T = abs(N - Z) / 2.0
    I = (N - Z) / A
    # S2 and W (Z: STD nodes, N: SO nodes)
    nz, mz, dz = _bracket(Z, _STD_Z)
    nn, mn, dn = _bracket(N, _SO)
    s2 = nz * mz / dz + nn * mn / dn
    W = math.exp(-((N - Z) / 14.7) ** 2) + 0.45 * math.cos(math.pi / 2 * s2 / 7.1)
    # H and QQ (SO nodes for both)
    nzp, mzp, dzp = _bracket(Z, _SO)
    nnp, mnp, dnp = _bracket(N, _SO)
    H = mzp * (nzp / dzp) ** 1.5 + mnp * (nnp / dnp) ** 1.5
    QQ = (nzp * mzp / dzp) * (nnp * mnp / dnp)
    # E (KE nodes)
    kz = _bracket(Z, _KE_Z)
    kn = _bracket(N, _KE_N)
    E = kz[0] * (kz[1] / kz[2]) ** 1.5 + kn[0] * (kn[1] / kn[2]) ** 1.5
    # pairing
    if Z % 2 == 0 and N % 2 == 0:
        d = (17.0 / 16.0) * (2 - abs(I) - I * I)
    elif Z % 2 == 1 and N % 2 == 1:
        d = abs(I) - I * I
    elif (Z % 2 == 1 and N > Z) or (N % 2 == 1 and Z > N):
        d = 1 - abs(I)
    else:
        d = 1.0
    zz = Z * (Z - 1)
    Cc = (zz - math.pi / 2 * zz ** (2.0 / 3.0)) / A ** (1.0 / 3.0)
    a13 = A ** (1.0 / 3.0)
    a23 = A ** (2.0 / 3.0)
    return (A, Cc, T, a13, a23, d, H, QQ, E, W)


def binding_energy(Z, N):
    """Total binding energy B(Z, N) in MeV (positive for bound nuclei)."""
    Z = int(Z)
    N = int(N)
    if Z < 2 or N < 2 or Z > 126 or N > 184:
        raise ValueError("MAJ E11 is defined for 2 <= Z <= 126 and 2 <= N <= 184")
    A, Cc, T, a13, a23, d, H, QQ, E, W = _terms(Z, N)
    t = (A, a23, Cc,
         T * (T + 1) / a23, T * (T + 1) / a13,
         d / a13,
         H / a13, H * a13,
         math.sqrt(max(QQ, 0.0)) / a23,
         math.sqrt(max(E, 0.0)) * a23,
         W)
    return sum(c * x for c, x in zip(_COEF, t))


if __name__ == "__main__":
    # B from AME2020 mass excesses: B = (Z*7288.971064 + N*8071.31713 - ME)/1000 MeV
    tests = ((26, 30, "56Fe", 492.260), (50, 82, "132Sn", 1102.843),
             (82, 126, "208Pb", 1636.430))
    print("MAJ E11 -- binding energy B (MeV)")
    print("%-6s %10s %12s %10s" % ("nuclide", "B(MAJ)", "B(AME2020)", "diff"))
    for z, n, name, bexp in tests:
        b = binding_energy(z, n)
        print("%-6s %10.3f %12.3f %+10.3f" % (name, b, bexp, b - bexp))
