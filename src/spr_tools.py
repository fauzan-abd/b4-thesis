"""Tools for the S1 thesis: optical constants from UV-Vis (Kramers-Kronig) and
Kretschmann SPR (prism / Au / layer / air) with the transfer matrix method (p-polarisation).

Units: wavelengths and thicknesses in metres, angles in degrees, photon energies in eV.
"""
import numpy as np

HC_EV_NM = 1239.84193          # h c in eV nm
C_LIGHT = 2.99792458e8         # m/s


# ---------------------------------------------------------------- refractive indices
def n_bk7(lam):
    """BK7 glass, Schott Sellmeier formula (lam in m, valid 0.3-2.5 um)."""
    x = (np.asarray(lam) * 1e6) ** 2
    return np.sqrt(1 + 1.03961212 * x / (x - 0.00600069867)
                     + 0.231792344 * x / (x - 0.0200179144)
                     + 1.01046945 * x / (x - 103.560653))


def load_nk_table(path):
    """Read a refractiveindex.info 'tabulated nk' YAML file -> (lam_m, n, k) arrays."""
    import yaml
    d = yaml.safe_load(open(path))
    rows = [list(map(float, line.split())) for line in d["DATA"][0]["data"].strip().splitlines()]
    a = np.array(rows)
    return a[:, 0] * 1e-6, a[:, 1], a[:, 2]


def nk_interp(lam, table):
    """Complex index n + ik at lam (m) by linear interpolation of (lam, n, k) arrays."""
    lt, n, k = table
    return np.interp(lam, lt, n) + 1j * np.interp(lam, lt, k)


# ---------------------------------------------------------------- transfer matrix method
def reflectance_p(theta_deg, lam, n_prism, layers, n_sub=1.0):
    """p-polarised reflectance of prism | layer_1 | ... | layer_N | substrate (Kretschmann).

    theta_deg : internal angle of incidence in the prism (scalar or array)
    layers    : list of (complex index, thickness in m)
    Characteristic-matrix form with TM admittance q = kz / eps (eps = n^2).
    """
    theta = np.radians(np.atleast_1d(theta_deg).astype(float))
    k0 = 2 * np.pi / lam
    kx = k0 * n_prism * np.sin(theta)

    def kz(n):
        return np.sqrt((k0 * n) ** 2 - kx ** 2 + 0j)

    def q(n):
        return kz(n) / n ** 2

    m11 = np.ones_like(kx, dtype=complex); m12 = np.zeros_like(m11)
    m21 = np.zeros_like(m11); m22 = np.ones_like(m11)
    for n, d in layers:
        b = kz(n) * d; qi = q(n); c, s = np.cos(b), np.sin(b)
        a11, a12, a21, a22 = c, -1j * s / qi, -1j * qi * s, c
        m11, m12, m21, m22 = (m11 * a11 + m12 * a21, m11 * a12 + m12 * a22,
                              m21 * a11 + m22 * a21, m21 * a12 + m22 * a22)
    q1, qs = q(n_prism), q(n_sub)
    num = (m11 + m12 * qs) * q1 - (m21 + m22 * qs)
    den = (m11 + m12 * qs) * q1 + (m21 + m22 * qs)
    R = np.abs(num / den) ** 2
    return R if np.ndim(theta_deg) else R[0]


def resonance_angle(lam, n_prism, layers, n_sub=1.0, theta_range=(30.0, 89.0), npts=6001):
    """Angle of minimum reflectance (deg) and R_min, by a fine scan + parabolic refinement."""
    th = np.linspace(*theta_range, npts)
    R = reflectance_p(th, lam, n_prism, layers, n_sub)
    i = int(np.argmin(R))
    if 0 < i < npts - 1:
        y0, y1, y2 = R[i - 1], R[i], R[i + 1]
        denom = y0 - 2 * y1 + y2
        shift = 0.5 * (y0 - y2) / denom if denom != 0 else 0.0
        return th[i] + shift * (th[1] - th[0]), y1
    return th[i], R[i]


# ---------------------------------------------------------------- Kramers-Kronig
def k_from_absorbance(absorbance, lam, thickness):
    """Extinction coefficient from absorbance (Beer-Lambert, base-10 A): k = 2.303 A lam / (4 pi d)."""
    return 2.303 * np.asarray(absorbance) * np.asarray(lam) / (4 * np.pi * thickness)


def kk_n_simpson_masked(E, k):
    """Thesis version: drop the singular point and integrate with Simpson's rule.
    Kept to reproduce the numbers in the thesis; see kk_n_pv for the corrected principal value."""
    from scipy.integrate import simpson
    n = []
    for e in E:
        den = E ** 2 - e ** 2
        m = np.abs(den) > 1e-9
        n.append(1 + (2 / np.pi) * simpson(E[m] * k[m] / den[m], x=E[m]))
    return np.array(n)


def kk_n_pv(E, k):
    """n(E) = 1 + (2/pi) PV int_{E0}^{E1} E' k(E') / (E'^2 - E^2) dE'  (E ascending, eV).

    Singularity subtraction: the integrand E'k(E') - E k(E) is regular at E' = E, and the
    remaining PV int dE'/(E'^2 - E^2) over [E0, E1] is done analytically. Trapezoidal rule.
    Values at the two end points of the grid are returned as NaN.
    """
    E = np.asarray(E, float); k = np.asarray(k, float)
    a, b = E[0], E[-1]
    g = E * k
    dg = np.gradient(g, E)
    n = np.full_like(E, np.nan)
    for i in range(1, len(E) - 1):
        e = E[i]
        den = E ** 2 - e ** 2
        f = np.empty_like(E)
        m = den != 0
        f[m] = (g[m] - g[i]) / den[m]
        f[~m] = dg[i] / (2 * e)                     # limit E' -> E
        pv = np.log(abs((b - e) * (a + e) / ((b + e) * (a - e)))) / (2 * e)
        n[i] = 1 + (2 / np.pi) * (np.trapezoid(f, E) + g[i] * pv)
    return n
