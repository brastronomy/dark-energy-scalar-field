# -*- coding: utf-8 -*-
"""
DARK ENERGY AS A SCALAR FIELD, TESTED AGAINST REAL DATA
=======================================================

What this program does
  1. Downloads public data: DESI DR2 (galaxies) and supernovae (DES-Dovekie, Pantheon+, Union3).
  2. Computes the expansion of the universe in three models:
       lcdm : cosmological constant (dark energy never changes)
       phi  : scalar field with energy V = V0 * exp(-lambda * phi)   <- the model under test
       cpl  : w(a) = w0 + wa*(1-a), a flexible curve with no physics behind it
  3. Finds the parameters that best fit the data and compares the models.
  4. Measures the uncertainty of lambda (MCMC) and draws the charts.

How to use it
  pip install -r requirements.txt
  python dark_energy.py                 table of fits + MCMC + charts
  python dark_energy.py --quick         table of fits only
  python dark_energy.py --check         repeats calculations already published by DESI
  python dark_energy.py --simulate 200  simulated universes, to calibrate the significance
"""
import argparse
import csv
import math
import os
import sys
import urllib.request

try:
    import numpy as np
    from scipy.interpolate import CubicSpline
    from scipy.optimize import minimize
    import matplotlib
except ImportError as missing:
    sys.exit("A library is missing (%s).\nWindows:      py -m pip install numpy scipy matplotlib\n"
             "Mac or Linux: python3 -m pip install numpy scipy matplotlib\nThen run the program again." % missing.name)

for stream in (sys.stdout, sys.stderr):                   # avoids encoding errors in old terminals
    if hasattr(stream, "reconfigure"):
        stream.reconfigure(errors="replace")

trapezoid = getattr(np, "trapezoid", None) or np.trapz    # new or old NumPy

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "results")

# ----------------------------------------------------------------------------
# 1. PHYSICAL CONSTANTS
# ----------------------------------------------------------------------------
C_KM_S = 299792.458          # speed of light, km/s
C_100 = C_KM_S / 100.0       # c / (100 km/s/Mpc), in Mpc
OMEGA_PHOTONS = 2.4728e-5    # physical photon density (T = 2.7255 K)
N_EFF = 3.044                # effective number of neutrinos
ONE_NEUTRINO = 7 / 8 * (4 / 11) ** (4 / 3) * (N_EFF / 3) * OMEGA_PHOTONS
OMEGA_NU = 0.000645          # one neutrino of 0.06 eV, today
Y_NU = 0.06 / (8.617333e-5 * 2.7255 * (4 / 11) ** (1 / 3) * (N_EFF / 3) ** 0.25)

# ----------------------------------------------------------------------------
# 2. DATA
# ----------------------------------------------------------------------------
GH = "https://raw.githubusercontent.com/"
FILES = {
    "bao_mean.txt": GH + "CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt",
    "bao_cov.txt": GH + "CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt",
    "dovekie.csv": GH + "CobayaSampler/sn_data/master/DES-Dovekie/DES-Dovekie_HD.csv",
    "dovekie_invcov.npz": GH + "CobayaSampler/sn_data/master/DES-Dovekie/covtot_inv_000.npz",
    "pantheon.dat": GH + "PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat",
    "pantheon.cov": GH + "PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov",
    "union3.txt": GH + "CobayaSampler/sn_data/master/Union3/lcparam_full.txt",
    "union3_cov.txt": GH + "CobayaSampler/sn_data/master/Union3/mag_covmat.txt",
}

# Compressed CMB: (theta*, omega_b, omega_bc). DESI DR2, arXiv:2503.14738, appendix A.
# The paper rounds theta* to 0.01041; one more digit is kept here (100 theta* = 1.04110).
CMB_MEAN = np.array([0.0104110, 0.02223, 0.14208])
CMB_COV = 1e-9 * np.array([[0.006621, 0.12444, -1.1929],
                           [0.12444, 21.344, -94.001],
                           [-1.1929, -94.001, 1488.4]])
CMB_INV = np.linalg.inv(CMB_COV)


def get_file(name):
    """Return the path of a data file, downloading it from the official source if needed."""
    os.makedirs(DATA, exist_ok=True)
    path = os.path.join(DATA, name)
    if not os.path.exists(path):
        print("  downloading", name, "...")
        try:
            urllib.request.urlretrieve(FILES[name], path + ".part")
            os.replace(path + ".part", path)
        except Exception as error:
            hint = ("\nOn a Mac, open the Python folder in Applications and run 'Install Certificates.command'."
                    if "CERTIFICATE" in str(error).upper() else "\nYour network may be blocking GitHub: try another one.")
            sys.exit("Could not download %s (%s).%s\nOr download it by hand from %s\nand save it as %s"
                     % (name, error, hint, FILES[name], path))
    return path


def read_bao():
    z, value, kind = [], [], []
    with open(get_file("bao_mean.txt")) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                a, b, c = line.split()
                z.append(float(a)); value.append(float(b)); kind.append(c)
    cov = np.loadtxt(get_file("bao_cov.txt"))
    return {"z": np.array(z), "value": np.array(value), "kind": np.array(kind),
            "cov": cov, "inv": np.linalg.inv(cov)}


def read_supernovae(name):
    """Return redshift (z), brightness (mu) and the inverse of the uncertainty matrix."""
    if name == "none":
        return None
    if name == "dovekie":
        d = np.genfromtxt(get_file("dovekie.csv"), delimiter=",", names=True)
        z, zhel, mu = d["zHD"], d["zHEL"], d["MU"]
        tri = np.load(get_file("dovekie_invcov.npz"))["cov"].astype(float)
        n = len(z)
        inv = np.zeros((n, n))
        inv[np.triu_indices(n)] = tri
        inv = inv + np.triu(inv, 1).T
    elif name == "pantheon":
        d = np.genfromtxt(get_file("pantheon.dat"), names=True, dtype=None, encoding="utf-8")
        cache = os.path.join(DATA, "pantheon_cov.npy")
        if not os.path.exists(cache):
            raw = np.loadtxt(get_file("pantheon.cov"))
            np.save(cache, raw[1:].reshape(int(raw[0]), int(raw[0])))
        cov = np.load(cache)
        keep = d["zHD"] > 0.01           # drops the nearest ones (their own motion dominates)
        z, zhel, mu = d["zHD"][keep], d["zHEL"][keep], d["m_b_corr"][keep]
        inv = np.linalg.inv(cov[np.ix_(keep, keep)])
    elif name == "union3":
        d = np.genfromtxt(get_file("union3.txt"), usecols=(1, 2, 4))
        z, zhel, mu = d[:, 0], d[:, 1], d[:, 2]
        n = len(z)
        inv = np.linalg.inv(np.loadtxt(get_file("union3_cov.txt"))[1:].reshape(n, n))
    else:
        raise ValueError(name)
    ones = inv.sum(axis=1)
    return {"name": name, "z": z, "zhel": zhel, "mu": mu, "inv": inv, "ones": ones, "sum": ones.sum()}


# ----------------------------------------------------------------------------
# 3. THE MODEL: HOW THE UNIVERSE EXPANDS
#    N = ln(a) is the "clock": N = 0 is today; N = -7 is the epoch of the CMB (z ~ 1100).
#    E(N) = H(N)/H0 is the expansion rate compared with today's.
# ----------------------------------------------------------------------------
STEPS = 350
N0 = -7.02
NN = np.linspace(N0, 0.0, 2 * STEPS + 1)    # includes the midpoints that RK4 needs
STEP = 2 * (NN[1] - NN[0])
A = np.exp(NN)
F_NU = (1 + (0.3173 * Y_NU * A) ** 1.83) ** (1 / 1.83)      # neutrinos: from radiation to matter
DF_NU = F_NU ** (1 - 1.83) * (0.3173 * Y_NU * A) ** 1.83    # derivative in N


def matter_and_radiation(om, h):
    """Density of everything that is NOT dark energy, in units of today's critical density."""
    obc = om - OMEGA_NU / h ** 2                       # ordinary + dark matter
    rad = (OMEGA_PHOTONS + 2 * ONE_NEUTRINO) / h ** 2  # light + 2 massless neutrinos
    nu = ONE_NEUTRINO / h ** 2                         # 1 massive neutrino
    r = obc * A ** -3 + (rad + nu * F_NU) * A ** -4
    dr = -3 * obc * A ** -3 + (-4 * rad + nu * (DF_NU - 4 * F_NU)) * A ** -4
    return r, dr


def slope(phi, lam, exp=np.exp):
    """THE SHAPE OF THE SLOPE: V/V0 and its steepness dV/dphi. Edit this to test another potential."""
    v = exp(-lam * phi)
    return v, -lam * v


def evolve_field(u0, lam, r, dr):
    """Solve the equation of motion of the field with a 4th-order Runge-Kutta method.

       phi'' + (3 + E'/E) phi' + 3 U' / E^2 = 0,   U = u0 * V/V0,   U' = dU/dphi = -lambda U
       E^2 = (R + U) / (1 - phi'^2 / 6),   E'/E = R'/(2 E^2) - phi'^2 / 2

       The field starts at rest (phi = 0, phi' = 0): the friction of the expansion freezes it.
    """
    exp = math.exp
    r, dr = r.tolist(), dr.tolist()

    def accel(i, p, v):
        shape, steepness = slope(p, lam, exp)
        e2 = (r[i] + u0 * shape) / (1 - v * v / 6)
        return -(3 + dr[i] / (2 * e2) - v * v / 2) * v - 3 * u0 * steepness / e2

    p = v = 0.0
    phi, vel = [0.0], [0.0]
    d = STEP
    for k in range(STEPS):
        i = 2 * k
        if u0 < 1e-5 * r[i]:            # dark energy is negligible: the field is frozen
            phi.append(0.0); vel.append(0.0)
            continue
        a1 = accel(i, p, v)
        v2 = v + d / 2 * a1
        a2 = accel(i + 1, p + d / 2 * v, v2)
        v3 = v + d / 2 * a2
        a3 = accel(i + 1, p + d / 2 * v2, v3)
        v4 = v + d * a3
        a4 = accel(i + 2, p + d * v3, v4)
        p += d / 6 * (v + 2 * v2 + 2 * v3 + v4)
        v += d / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
        phi.append(p); vel.append(v)
    return np.array(phi), np.array(vel)


def expansion(model, om, h, extra):
    """Return N, E^2(N) and w(N) (pressure/density of dark energy)."""
    r, dr = matter_and_radiation(om, h)
    ode = 1 - r[-1]                         # flat universe: whatever is missing is dark energy
    n, a, rr = NN[::2], A[::2], r[::2]
    if model == "lcdm":
        return n, rr + ode, -np.ones_like(n)
    if model == "cpl":
        w0, wa = extra
        return n, rr + ode * a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a)), w0 + wa * (1 - a)
    # scalar field: find u0 so that E = 1 today (secant method)
    lam = abs(extra[0])

    def miss(u0):
        phi, v = evolve_field(u0, lam, r, dr)
        u = u0 * slope(phi, lam)[0]
        e2 = (rr + u) / (1 - v ** 2 / 6)
        return e2[-1] - 1, e2, u, v

    x0, x1 = ode, ode * (1 + 0.15 * lam ** 2)
    f0, f1 = miss(x0), miss(x1)
    for _ in range(12):
        if abs(f1[0]) < 1e-9 or f1[0] == f0[0]:
            break
        x0, x1, f0 = x1, max(x1 - f1[0] * (x1 - x0) / (f1[0] - f0[0]), 1e-3), f1
        f1 = miss(x1)
    if abs(f1[0]) > 1e-5:
        return None
    _, e2, u, v = f1
    kinetic = e2 * v ** 2 / 6
    return n, e2, (kinetic - u) / (kinetic + u)


def distances(n, e2, h):
    """Comoving distance D_M = c * integral of dz/H, and D_H = c/H, in Mpc."""
    e = np.sqrt(e2)
    integral = CubicSpline(n, np.exp(-n) / e).antiderivative()
    total = integral(0.0)
    return (lambda z: C_100 / h * (total - integral(-np.log1p(z))),
            lambda z: C_100 / h / CubicSpline(n, e)(-np.log1p(z)))


# --- the sound ruler: how far sound travelled in the primordial plasma --------
X_SOUND = np.linspace(0, 1, 2001)


def ruler_cmb(ob, obc):
    """Sound horizon at the epoch of the CMB, and its redshift (z* calibrated with the CAMB code)."""
    zs = 1090.07 * (ob / 0.02223) ** -0.0277 * (obc / 0.14208) ** 0.0114
    a = X_SOUND / (1 + zs)
    rad = OMEGA_PHOTONS + 3 * ONE_NEUTRINO
    f = 1 / np.sqrt((obc * a + rad) * (1 + 3 * ob / (4 * OMEGA_PHOTONS) * a))
    return C_100 / math.sqrt(3) * trapezoid(f, a), zs


def ruler_bao(ob, obc):
    """Sound horizon at the baryon drag epoch, r_d in Mpc (calibrated with CAMB)."""
    return 147.298 * (ob / 0.02223) ** -0.1285 * (obc / 0.14208) ** -0.2552


# ----------------------------------------------------------------------------
# 4. THE TEST: chi-square = sum of (predicted - measured)^2 / uncertainty^2
# ----------------------------------------------------------------------------
def predict(model, p, data):
    bao, sn = data["bao"], data["sn"]
    om, h, ob = p[:3]
    if not (0.05 < om < 0.7 and 0.4 < h < 1.0 and 0.015 < ob < 0.03):
        return None
    if model == "cpl" and (not -3 < p[3] < 1 or not -3 < p[4] < 2 or p[3] + p[4] > 0):
        return None
    if model == "phi" and abs(p[3]) > 3:
        return None
    res = expansion(model, om, h, p[3:])
    if res is None or np.any(res[1] <= 0):
        return None
    dm, dh = distances(res[0], res[1], h)
    obc = om * h * h - OMEGA_NU
    rd = ruler_bao(ob, obc)
    z = bao["z"]
    vm, vh = dm(z), dh(z)
    dv = (z * vm ** 2 * vh) ** (1 / 3)
    t = bao["kind"]
    y_bao = np.where(t == "DM_over_rs", vm, np.where(t == "DH_over_rs", vh, dv)) / rd
    rs, zs = ruler_cmb(ob, obc)
    y_cmb = np.array([rs / float(dm(zs)), ob, obc])
    y_sn = None if sn is None else 5 * np.log10((1 + sn["zhel"]) * dm(sn["z"]))
    return y_bao, y_cmb, y_sn


def chi2(model, p, data):
    bao, sn = data["bao"], data["sn"]
    y = predict(model, p, data)
    if y is None:
        return 1e10
    d = bao["value"] - y[0]
    total = d @ bao["inv"] @ d
    if data["cmb"] is not None:
        d = y[1] - data["cmb"]
        total += d @ CMB_INV @ d
    if sn is not None:
        # the absolute brightness of supernovae is unknown: a free constant is added
        # and eliminated here exactly
        d = sn["mu"] - y[2]
        total += d @ sn["inv"] @ d - (sn["ones"] @ d) ** 2 / sn["sum"]
    return float(total)


START = {"lcdm": [[0.303, 0.683, 0.0223]],
         "phi": [[0.312, 0.672, 0.0223, 0.7], [0.305, 0.68, 0.0223, 0.25]],
         "cpl": [[0.318, 0.668, 0.0223, -0.8, -0.7]]}
SIZE = {"lcdm": [0.005, 0.005, 1e-4], "phi": [0.005, 0.005, 1e-4, 0.2],
        "cpl": [0.005, 0.005, 1e-4, 0.08, 0.3]}


def fit(model, data, starts=None, rounds=2, precision=1e-4):
    """Best fit: the parameters with the smallest chi-square."""
    best = None
    for p0 in starts or START[model]:
        p0 = np.array(p0, float)
        for _ in range(rounds):         # restarts once, to avoid stopping at a false minimum
            simplex = np.vstack([p0] + [p0 + np.eye(len(p0))[i] * SIZE[model][i] for i in range(len(p0))])
            r = minimize(lambda p: chi2(model, p, data), p0, method="Nelder-Mead",
                         options=dict(initial_simplex=simplex, xatol=precision / 100, fatol=precision, maxiter=3000))
            p0 = r.x
        if best is None or r.fun < best.fun:
            best = r
    if model == "phi":
        best.x[3] = abs(best.x[3])
    return best.x, best.fun


# ----------------------------------------------------------------------------
# 5. UNCERTAINTIES: Markov chain (MCMC, Metropolis algorithm)
#    Walks through the parameters, visiting each region as often as the data support it.
# ----------------------------------------------------------------------------
def mcmc(data, p0, chains=4, steps=5000, seed=1):
    rng = np.random.default_rng(seed)
    cov = np.diag([0.006, 0.006, 1.2e-4, 0.2]) ** 2

    def walk(p, n, cov, scale):
        q = chi2("phi", p, data)
        L = np.linalg.cholesky(cov) * scale
        path, accepted = [], 0
        for _ in range(n):
            new = p + L @ rng.standard_normal(4)
            new[3] = abs(new[3])                     # lambda and -lambda are the same universe
            qn = chi2("phi", new, data)
            if math.log(rng.random()) < (q - qn) / 2:
                p, q, accepted = new, qn, accepted + 1
            path.append(p)
        return np.array(path), accepted / n

    warm, _ = walk(np.array(p0, float), 1500, cov, 0.5)
    warm, _ = walk(warm[-1], 2000, np.cov(warm[500:].T), 1.0)
    cov = np.cov(warm[300:].T)
    every = []
    for c in range(chains):
        start = warm[rng.integers(300, len(warm))]
        path, acc = walk(start, steps, cov, 1.15)
        every.append(path)
        print("  chain %d of %d done (acceptance %.0f%%)" % (c + 1, chains, 100 * acc), flush=True)
    x = np.array(every)
    within = x.var(axis=1, ddof=1).mean(axis=0)      # Gelman-Rubin convergence test
    between = x.mean(axis=1).var(axis=0, ddof=1)
    rhat = np.sqrt((steps - 1) / steps + between / within)
    return x.reshape(-1, 4), rhat


def shortest_interval(x, fraction):
    """Shortest interval holding the requested fraction. Unlike a central one, it can include zero."""
    x = np.sort(x)
    k = int(fraction * len(x))
    i = np.argmin(x[k:] - x[:-k])
    return x[i], x[i + k]


# ----------------------------------------------------------------------------
# 6. CONTROL: simulated universes in which dark energy IS constant
#    How often does chance alone mimic the signal seen in the real data?
# ----------------------------------------------------------------------------
def simulate(data, p_lcdm, how_many, seed=1):
    rng = np.random.default_rng(seed)
    y_bao, y_cmb, y_sn = predict("lcdm", p_lcdm, data)
    l_bao, l_cmb = np.linalg.cholesky(data["bao"]["cov"]), np.linalg.cholesky(CMB_COV)
    sn = data["sn"]
    l_sn = None if sn is None else np.linalg.inv(np.linalg.cholesky(sn["inv"])).T
    gains = []
    for k in range(how_many):
        fake = {"bao": dict(data["bao"], value=y_bao + l_bao @ rng.standard_normal(len(y_bao))),
                "cmb": y_cmb + l_cmb @ rng.standard_normal(3), "sn": None}
        if sn is not None:
            fake["sn"] = dict(sn, mu=y_sn + l_sn @ rng.standard_normal(len(y_sn)))
        q0 = fit("lcdm", fake, [p_lcdm], 1, 1e-3)[1]
        q1 = fit("phi", fake, [list(p_lcdm) + [0.6]], 1, 1e-3)[1]
        gains.append(min(q1 - q0, 0))
        if (k + 1) % 20 == 0:
            print("  %d of %d universes" % (k + 1, how_many), flush=True)
    return np.array(gains)


# ----------------------------------------------------------------------------
# 7. CHARTS
# ----------------------------------------------------------------------------
BLUE, ORANGE, GREEN = "#257de0", "#f47230", "#00b894"
INK, GREY, GRID = "#191919", "#666666", "#e6e6e6"
NAMES = {"dovekie": "DES-Dovekie", "pantheon": "Pantheon+", "union3": "Union3", "none": "No supernovae"}


def new_chart(width=7.2, height=4.2, panels=1):
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": GREY, "ytick.color": GREY, "axes.edgecolor": "#bdbdbd"})
    fig, axes = plt.subplots(1, panels, figsize=(width, height), dpi=200)
    for e in np.atleast_1d(axes):
        e.spines[["top", "right"]].set_visible(False)
        e.grid(axis="y", color=GRID, lw=0.8)
        e.set_axisbelow(True)
    return plt, fig, axes


def save(plt, fig, name, top=1.0):
    fig.tight_layout(rect=(0, 0, 1, top))
    fig.savefig(os.path.join(OUT, name), facecolor="white")
    plt.close(fig)


def chart_w(fits, chain):
    """Pressure/density of dark energy over time."""
    plt, fig, ax = new_chart()
    zz = np.linspace(0, 2.5, 150)
    curves = []
    for p in chain[np.random.default_rng(3).integers(0, len(chain), 400)]:
        n, _, w = expansion("phi", p[0], p[1], p[3:])
        curves.append(np.interp(-np.log1p(zz), n, w))
    q = np.percentile(curves, [5, 95], axis=0)
    ax.fill_between(zz, q[0], q[1], color=BLUE, alpha=0.16, lw=0, label="Scalar field, 90% range")
    for m, color, name in [("phi", BLUE, "Scalar field (best fit)"),
                           ("cpl", ORANGE, "w0–wa (best fit)"),
                           ("lcdm", GREEN, "Cosmological constant")]:
        p = fits[m][0]
        n, _, w = expansion(m, p[0], p[1], p[3:])
        ax.plot(zz, np.interp(-np.log1p(zz), n, w), color=color, lw=2, label=name,
                ls="--" if m == "lcdm" else "-")
    ax.set_xlabel("Redshift z (0 = today; the past is to the right)")
    ax.set_ylabel("w = pressure / density")
    ax.set_xlim(0, 2.5)
    ax.legend(frameon=False, fontsize=9.5, loc="lower left")
    save(plt, fig, "w_of_dark_energy.png")


def chart_bao(fits, data):
    """DESI distances divided by the prediction of the cosmological constant."""
    plt, fig, axes = new_chart(9.2, 4.2, 2)
    bao = data["bao"]
    zz = np.linspace(0.2, 2.45, 120)

    def curve(m, kind, z):
        p = fits[m][0]
        n, e2, _ = expansion(m, p[0], p[1], p[3:])
        dm, dh = distances(n, e2, p[1])
        rd = ruler_bao(p[2], p[0] * p[1] ** 2 - OMEGA_NU)
        return {"DM_over_rs": dm(z), "DH_over_rs": dh(z), "DV_over_rs": (z * dm(z) ** 2 * dh(z)) ** (1 / 3)}[kind] / rd

    err = np.sqrt(np.diag(bao["cov"]))
    for ax, kinds, name in [(axes[0], ["DM_over_rs", "DV_over_rs"], "Transverse distance / prediction with Λ"),
                            (axes[1], ["DH_over_rs"], "Radial distance (c/H) / prediction with Λ")]:
        ax.axhline(1, color=GREEN, lw=2, ls="--", label="Cosmological constant")
        for m, color, lab in [("phi", BLUE, "Scalar field"), ("cpl", ORANGE, "w0–wa")]:
            ax.plot(zz, curve(m, kinds[0], zz) / curve("lcdm", kinds[0], zz), color=color, lw=2, label=lab)
        for t in kinds:
            s = bao["kind"] == t
            base = curve("lcdm", t, bao["z"][s])
            ax.errorbar(bao["z"][s], bao["value"][s] / base, err[s] / base, fmt="o", ms=6, color=INK,
                        mfc="white" if t == "DV_over_rs" else INK, lw=1.3,
                        label="DESI DR2 (average of directions)" if t == "DV_over_rs" else "DESI DR2")
        ax.set_xlabel("Redshift z")
        ax.set_ylabel(name, fontsize=10)
        ax.set_ylim(0.945, 1.045)
    marks, names = axes[0].get_legend_handles_labels()
    fig.legend(marks, names, frameon=False, fontsize=9, loc="upper center", ncol=len(names))
    save(plt, fig, "desi_distances.png", top=0.92)


def lambda_profile(sets, fits, lams):
    """For each fixed lambda, refit everything else and store the difference from lambda = 0."""
    profiles = {}
    for sn, d in sets.items():
        p = np.array(fits[sn]["lcdm"][0])
        q0, curve = fits[sn]["lcdm"][1], []
        for lam in lams:
            r = minimize(lambda x: chi2("phi", [x[0], x[1], x[2], lam], d), p, method="Nelder-Mead",
                         options=dict(initial_simplex=np.vstack([p, p + np.diag([0.004, 0.004, 1e-4])]),
                                      xatol=1e-5, fatol=1e-3))
            p = r.x
            curve.append(r.fun - q0)
        profiles[sn] = curve
    return profiles


def chart_lambda(lams, profiles):
    """How much each data set prefers, or rejects, each value of lambda."""
    plt, fig, ax = new_chart(7.2, 4.4)
    colors = {"dovekie": BLUE, "pantheon": "#f2a600", "union3": "#ec4647", "none": GREY}
    ax.axhline(0, color=GREEN, lw=2, ls="--")
    ax.text(0.01, 0.25, "cosmological constant (λ = 0)", color=GREY, fontsize=9.5)
    fine = np.linspace(lams[0], lams[-1], 200)
    for sn, curve in profiles.items():
        ax.plot(fine, CubicSpline(lams, curve)(fine), color=colors[sn], lw=2.6 if sn == "dovekie" else 2,
                ls=":" if sn == "none" else "-", label=NAMES[sn])
    ax.set_xlim(0, 1.2)
    ax.set_ylim(-6, 8)
    ax.set_xlabel("Steepness of the slope, λ")
    ax.set_ylabel("Chi-square compared with the constant\n(below 0: the field explains more)", fontsize=10)
    ax.legend(frameon=False, fontsize=9.5, loc="upper left", bbox_to_anchor=(0.0, 0.98))
    save(plt, fig, "lambda_by_dataset.png")


def chart_simulations(gains, observed, p_value):
    plt, fig, ax = new_chart(7.2, 3.9)
    g = -gains
    ax.hist(g, bins=np.arange(0, max(g.max(), -observed) + 1, 0.5), color=BLUE, rwidth=0.92)
    ax.axvline(-observed, color=ORANGE, lw=2)
    ax.text(-observed + 0.15, ax.get_ylim()[1] * 0.72,
            "real data: %.2f\n%.1f%% of the simulated universes\nget here by chance" % (-observed, 100 * p_value), fontsize=10)
    ax.set_xlabel("Chi-square improvement when the constant is replaced by the field")
    ax.set_ylabel("Simulated universes")
    save(plt, fig, "simulated_universes.png")


# ----------------------------------------------------------------------------
# 8. MAIN PROGRAM
# ----------------------------------------------------------------------------
def by_hand(lam, share):
    """Approximate formula of Scherrer and Sen (2008) for w today: checks the computer with a calculator."""
    s = math.sqrt(share)
    return -1 + lam ** 2 / 3 * (1 / s - (1 / share - 1) * math.atanh(s)) ** 2


def main():
    arg = argparse.ArgumentParser(description="Dark energy as a scalar field, against real data")
    arg.add_argument("--sn", default="dovekie", choices=list(NAMES), help="supernova catalog used in the MCMC")
    arg.add_argument("--quick", action="store_true", help="table of fits only")
    arg.add_argument("--check", action="store_true", help="repeats calculations already published by DESI")
    arg.add_argument("--all", action="store_true", help="MCMC for every catalog")
    arg.add_argument("--simulate", type=int, default=0, metavar="N", help="simulates N universes with a cosmological constant")
    arg.add_argument("--seed", type=int, default=1)
    op = arg.parse_args()
    os.makedirs(OUT, exist_ok=True)

    print("1) Reading the data")
    bao = read_bao()
    sets = {n: {"bao": bao, "cmb": CMB_MEAN, "sn": read_supernovae(n)} for n in NAMES}

    if op.check:
        print("2) Check: improvement of w0-wa over the constant, against table VI of the DESI paper")
        for name, d, published in [
                ("DESI", {"bao": bao, "cmb": None, "sn": None}, -4.7),
                ("DESI + compressed CMB", sets["none"], -8.0),
                ("DESI + Pantheon+", dict(sets["pantheon"], cmb=None), -4.9),
                ("DESI + Union3", dict(sets["union3"], cmb=None), -10.1)]:
            q0 = fit("lcdm", d)[1]
            q = fit("cpl", d, [[0.33, 0.67, 0.0223, -0.8, -0.7], [0.35, 0.65, 0.0223, -0.5, -1.6]])[1]
            print("   %-22s published %6.1f   here %7.2f" % (name, published, q - q0))
        return

    if op.simulate:
        d = sets[op.sn]
        p0, q0 = fit("lcdm", d)
        print("2) Simulating %d universes with constant dark energy" % op.simulate)
        g = simulate(d, p0, op.simulate, op.seed)
        np.save(os.path.join(OUT, "simulations_%s_%d.npy" % (op.sn, op.seed)), g)
        # joins earlier runs made with other seeds
        g = np.concatenate([np.load(os.path.join(OUT, a)) for a in sorted(os.listdir(OUT))
                            if a.startswith("simulations_%s_" % op.sn)])
        print("   total so far: %d universes" % len(g))
        obs = fit("phi", d)[1] - q0
        print("   real improvement %.2f; share of universes that get there by chance: %.1f%%"
              % (-obs, 100 * np.mean(g <= obs)))
        chart_simulations(g, obs, np.mean(g <= obs))
        return

    print("2) Fitting the three models")
    rows, fits = [], {}
    for sn, d in sets.items():
        n = len(bao["z"]) + 3 + (0 if d["sn"] is None else len(d["sn"]["z"]))
        r = fits[sn] = {m: fit(m, d) for m in ["lcdm", "phi", "cpl"]}
        for m, k in [("lcdm", 0), ("phi", 1), ("cpl", 2)]:
            p, q = r[m]
            dq = q - r["lcdm"][1]
            _, _, w = expansion(m, p[0], p[1], p[3:])
            rows.append([sn, m, n, q, dq, dq + 2 * k, dq + k * math.log(n), p[0], 100 * p[1],
                         p[3] if m == "phi" else "", w[-1], p[4] if m == "cpl" else ""])
            print("   %-9s %-5s chi2 %8.2f  diff %7.2f  dAIC %7.2f  dBIC %7.2f  Om %.3f  H0 %.2f  w today %.3f %s"
                  % (sn, m, q, dq, dq + 2 * k, dq + k * math.log(n), p[0], 100 * p[1], w[-1],
                     "lambda %.3f" % p[3] if m == "phi" else ""))
    with open(os.path.join(OUT, "fits.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow("supernovae model n_data chi2 diff_chi2 diff_AIC diff_BIC omega_m H0 lambda w_today wa".split())
        w.writerows(rows)
    p = fits[op.sn]["phi"][0]
    n, e2, w = expansion("phi", p[0], p[1], p[3:])
    r, _ = matter_and_radiation(p[0], p[1])
    print("   Cross-check: w today = %.4f on the computer and %.4f with the formula by hand"
          % (w[-1], by_hand(p[3], 1 - r[-1])))
    if op.quick:
        return

    print("3) MCMC (a few minutes per catalog)")
    for sn in (list(NAMES) if op.all else [op.sn]):
        chain, rhat = mcmc(sets[sn], [0.309, 0.673, 0.0224, 0.5], seed=op.seed)
        np.savez_compressed(os.path.join(OUT, "chain_%s.npz" % sn), chain=chain, rhat=rhat)
        a, b = shortest_interval(chain[:, 3], 0.68), shortest_interval(chain[:, 3], 0.95)
        print("   %s: lambda between %.2f and %.2f (68%%), between %.2f and %.2f (95%%); Gelman-Rubin %.3f"
              % (NAMES[sn], a[0], a[1], b[0], b[1], rhat.max()))

    print("4) Computing the lambda profile and drawing the charts in", OUT)
    lams = np.arange(0, 1.21, 0.1)
    profiles = lambda_profile(sets, fits, lams)
    with open(os.path.join(OUT, "lambda_profile.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["lambda"] + list(profiles))
        w.writerows([round(l, 2)] + [round(c[i], 3) for c in profiles.values()] for i, l in enumerate(lams))
    chart_w(fits[op.sn], np.load(os.path.join(OUT, "chain_%s.npz" % op.sn))["chain"])
    chart_bao(fits[op.sn], sets[op.sn])
    chart_lambda(lams, profiles)
    print("Done.")


if __name__ == "__main__":
    main()
