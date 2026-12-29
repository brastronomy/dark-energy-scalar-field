# -*- coding: utf-8 -*-
"""Draws the three illustrated figures of the study (figures/*.png).

Run it after dark_energy.py: it reads results/chain_dovekie.npz and results/fits.csv.
  python make_figures.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgba
from matplotlib.patches import FancyBboxPatch
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from scipy.stats import gaussian_kde

import dark_energy as de

FIG = os.path.join(de.HERE, "figures")
NIGHT, BLUE, AMBER, GREEN, LIGHT, MIST = "#0e1424", "#4a86f0", "#cc8626", "#1fae93", "#f3f5fa", "#a3adc2"
INK = "#191919"
W, H = 9.8, 5.3


# ---------------------------------------------------------------- the model, from the past into the future
def background(om, h, a):
    rad = (de.OMEGA_PHOTONS + 2 * de.ONE_NEUTRINO) / h ** 2
    nu = de.ONE_NEUTRINO / h ** 2
    y = (0.3173 * de.Y_NU * a) ** 1.83
    f = (1 + y) ** (1 / 1.83)
    df = f ** (1 - 1.83) * y
    m = (om - de.OMEGA_NU / h ** 2) * a ** -3
    return m + (rad + nu * f) * a ** -4, -3 * m + (-4 * rad + nu * (df - 4 * f)) * a ** -4


def history(om, h, lam, n_max=1.55, points=3000):
    """Solve the field with an independent, adaptive solver. Time is in billions of years; 0 = today."""
    def rhs(x, y, u0):
        p, v = y
        r, dr = background(om, h, np.exp(x))
        shape, steep = de.slope(p, lam)
        e2 = (r + u0 * shape) / (1 - v * v / 6)
        return [v, -(3 + dr / (2 * e2) - v * v / 2) * v - 3 * u0 * steep / e2]

    def miss(u0):
        p, v = solve_ivp(rhs, (-7.02, 0), [0, 0], args=(u0,), rtol=1e-8, atol=1e-11).y[:, -1]
        return (background(om, h, 1.0)[0] + u0 * de.slope(p, lam)[0]) / (1 - v * v / 6) - 1

    u0 = brentq(miss, 0.4, 2.5, xtol=1e-9)
    n = np.linspace(-7.02, n_max, points)
    p, v = solve_ivp(rhs, (-7.02, n_max), [0, 0], args=(u0,), rtol=1e-9, atol=1e-12, t_eval=n).y
    r, _ = background(om, h, np.exp(n))
    e2 = (r + u0 * de.slope(p, lam)[0]) / (1 - v * v / 6)
    integral = CubicSpline(n, 1 / np.sqrt(e2)).antiderivative()
    billion_years = 3.0856775814914e19 / (100 * h) / 3.15576e16
    return {"n": n, "t": (integral(n) - integral(0)) * billion_years, "share": (e2 - r) / e2,
            "strength": (e2 - r) / u0, "e": np.sqrt(e2)}


# ---------------------------------------------------------------- drawing helpers
def night_canvas():
    plt.rcParams.update({"font.family": ["Inter Display", "Inter", "Helvetica", "Arial", "DejaVu Sans"], "font.size": 12.5,
                         "text.color": LIGHT, "axes.labelcolor": MIST, "xtick.color": MIST, "ytick.color": MIST})
    fig = plt.figure(figsize=(W, H), dpi=200)
    fig.patch.set_alpha(0)
    r = 0.018 * W
    fig.add_artist(FancyBboxPatch((r / W, r / H), 1 - 2 * r / W, 1 - 2 * r / H,
                                  boxstyle="round,pad=%f,rounding_size=%f" % (r / W, r / W * 1.3), mutation_aspect=W / H,
                                  transform=fig.transFigure, fc=NIGHT, ec="none", zorder=-10))
    ax = fig.add_axes([0.108, 0.135, 0.852, 0.80])
    ax.set_facecolor("none")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0, pad=8, labelsize=11.5)
    return fig, ax


def gradient(ax, x, y0, y1, color, low, high, extent):
    area = ax.fill_between(x, y0, y1, fc="none", ec="none")
    shades = LinearSegmentedColormap.from_list("g", [to_rgba(color, low), to_rgba(color, high)])
    im = ax.imshow(np.linspace(0, 1, 400)[:, None], extent=extent, origin="lower", aspect="auto", cmap=shades,
                   zorder=1, interpolation="bicubic")
    im.set_clip_path(area.get_paths()[0], transform=ax.transData)


def leader(ax, tip, tail):
    ax.annotate("", tip, xytext=tail, zorder=6,
                arrowprops=dict(arrowstyle="-", color=LIGHT, lw=0.9, alpha=0.75, shrinkB=7, shrinkA=0))


# ---------------------------------------------------------------- figure 1: what the universe is made of
def figure_composition(best):
    s = history(*best)
    age = -s["t"][0]
    t, matter, last = s["t"] + age, 100 * (1 - s["share"]), 30
    q = -1 - CubicSpline(s["n"], np.log(s["e"])).derivative()(s["n"])
    t_acc, t_half = t[np.where(q < 0)[0][0]], np.interp(-50, -matter, t)
    print("  age %.2f, acceleration starts at %.2f, half and half at %.2f billion years" % (age, t_acc, t_half))
    fig, ax = night_canvas()
    ax.set_xlim(0, last); ax.set_ylim(0, 100)
    gradient(ax, t, 0 * matter, matter, AMBER, 0.30, 0.92, (0, last, 0, 100))
    gradient(ax, t, matter, 0 * matter + 100, BLUE, 0.35, 0.92, (0, last, 0, 100))
    ax.axvspan(age, last, color=NIGHT, alpha=0.30, lw=0, zorder=2)
    ax.plot(t, matter, color=NIGHT, lw=5, alpha=0.55, zorder=3)
    ax.plot(t, matter, color=LIGHT, lw=2.2, zorder=5)
    ax.plot([age] * 2, [0, 100], color=LIGHT, lw=1.3, ls=(0, (2, 3)), zorder=4)
    for when, head, text, x, y, ha, tail in [
            (t_acc, "%.1f billion years" % t_acc, "the expansion starts\nto accelerate", 1.0, 45, "left", (5.95, 52.5)),
            (t_half, "%.0f billion years" % t_half, "half of each", 10.0, 86, "center", (t_half, 77.5)),
            (age, "Today", "69% dark energy\n31% matter", 14.75, 56, "left", (15.6, 44.5))]:
        tip = (when, np.interp(when, t, matter))
        ax.plot(*tip, "o", ms=10, color=LIGHT, mec=NIGHT, mew=2.2, zorder=7)
        leader(ax, tip, tail)
        ax.text(x, y, head, ha=ha, va="bottom", fontsize=14.5, weight="semibold", zorder=8)
        ax.text(x, y - 1.6, text, ha=ha, va="top", fontsize=11.6, linespacing=1.12, zorder=8, color="#e2e7f3")
    ax.text(1.0, 12, "MATTER", fontsize=20, weight="light", zorder=8, va="center")
    ax.text(29.3, 80, "DARK ENERGY", fontsize=20, weight="light", zorder=8, va="center", ha="right")
    ax.text(29.3, 70.5, "model projection", fontsize=11, color="#c3cde2", ha="right", zorder=8, style="italic", va="center")
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30])
    ax.set_yticks([0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%"])
    ax.set_xlabel("Billions of years since the beginning of the universe", labelpad=9, fontsize=12)
    ax.set_ylabel("Share of the energy of the universe", labelpad=7, fontsize=12)
    fig.savefig(os.path.join(FIG, "composition.png"), transparent=True)
    plt.close(fig)
    return s, age


# ---------------------------------------------------------------- figure 2: how much dark energy has weakened
def figure_weakening(best_history, age, chain):
    lam = chain[:, 3]
    fit_om, fit_h = np.polyfit(lam ** 2, chain[:, 0], 2), np.polyfit(lam ** 2, chain[:, 1], 2)
    t = np.linspace(-age + 0.05, 12, 500)

    def curve(v):
        d = history(np.polyval(fit_om, v ** 2), np.polyval(fit_h, v ** 2), v, n_max=1.0, points=1200)
        return np.interp(t, d["t"], 100 * d["strength"])

    grid = np.linspace(0, 1.2, 81)
    mid = (grid[1:] + grid[:-1]) / 2
    density = gaussian_kde(np.r_[lam, -lam], bw_method=0.10)(mid)
    density /= density.max()
    curves = np.array([curve(v) for v in grid])
    y = np.linspace(50, 105, 1400)
    img = np.zeros((len(y), len(t), 4))
    img[..., :3] = to_rgba(BLUE)[:3]
    for j in range(len(t)):
        lam_y = np.interp(y, curves[::-1, j], grid[::-1], left=9, right=-9)
        img[:, j, 3] = np.where((lam_y >= 0) & (lam_y <= grid[-1]), 0.80 * np.interp(lam_y, mid, density, right=0), 0)
    lo, hi = de.shortest_interval(lam, 0.95)
    print("  strength today: 95%% range %.1f%% to %.1f%%" % (np.interp(0, t, curve(hi)), np.interp(0, t, curve(lo))))

    fig, ax = night_canvas()
    ax.imshow(img, extent=(t[0], t[-1], 50, 105), origin="lower", aspect="auto", zorder=2, interpolation="bilinear")
    ax.set_xlim(t[0], 12); ax.set_ylim(50, 105)
    best = np.interp(t, best_history["t"], 100 * best_history["strength"])
    ax.plot(t, best, color="#a9c8ff", lw=2.6, zorder=5)
    ax.plot(t, 0 * t + 100, color=GREEN, lw=2.4, ls=(0, (5, 2.5)), zorder=5)
    ax.axvspan(0, 12, color=NIGHT, alpha=0.28, lw=0, zorder=3)
    ax.plot([0, 0], [50, 100], color=LIGHT, lw=1.2, ls=(0, (2, 3)), zorder=4)
    ax.text(11.7, 102.0, "if dark energy is constant", ha="right", color="#5fd6c0", fontsize=12.5, zorder=8)
    now = np.interp(0, t, best)
    ax.plot(0, now, "o", ms=11, color=LIGHT, mec=NIGHT, mew=2.2, zorder=8)
    leader(ax, (0, now), (-3.6, 80.6))
    ax.text(-3.9, 77.0, "%.1f%%" % now, fontsize=27, weight="light", ha="right", va="center", zorder=8)
    ax.text(-3.9, 72.7, "of its original strength, today", fontsize=12, ha="right", va="center", color="#e2e7f3", zorder=8)
    ax.text(t[0] + 0.3, 54.2, "The stronger the color,\nthe more likely the path", fontsize=11.4, color=MIST,
            linespacing=1.15, va="center", zorder=8)
    fig.canvas.draw()
    a, b = ax.transData.transform([(4, np.interp(4, t, best)), (9, np.interp(9, t, best))])
    ax.text(6.5, np.interp(6.5, t, best) + 0.9, "best fit to the data", fontsize=12, ha="center", va="bottom",
            rotation=np.degrees(np.arctan2(b[1] - a[1], b[0] - a[0])), rotation_mode="anchor", zorder=8)
    ax.text(11.7, 51.6, "model projection", fontsize=10.8, color=MIST, ha="right", style="italic", zorder=8)
    for v in (60, 70, 80, 90):
        ax.plot([t[0], 12], [v, v], color=LIGHT, lw=0.6, alpha=0.10, zorder=1)
    ax.set_yticks([60, 70, 80, 90, 100], ["60%", "70%", "80%", "90%", "100%"])
    ax.set_xticks([-10, -5, 0, 5, 10], ["10 ago", "5 ago", "today", "in 5", "in 10"])
    ax.set_xlabel("Billions of years", labelpad=9, fontsize=12)
    ax.set_ylabel("Strength of dark energy (100% = at the start)", labelpad=7, fontsize=12)
    fig.savefig(os.path.join(FIG, "weakening.png"), transparent=True)
    plt.close(fig)


# ---------------------------------------------------------------- figure 3: the ball and the slope (an analogy, not data)
def figure_slope():
    plt.rcParams.update({"font.size": 12, "text.color": INK})
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.0), dpi=200)
    x = np.linspace(0, 10, 300)
    r = 0.42
    for ax, lam, color in [(axes[0], 0, "#00b894"), (axes[1], 0.16, "#257de0")]:
        y = 4.6 * np.exp(-lam * x) if lam else np.full_like(x, 3.0)
        ax.fill_between(x, 0, y, color=color, alpha=0.16, lw=0)
        ax.plot(x, y, color=color, lw=3, solid_capstyle="round")
        for x0, alpha in ([(1.0, 0.16), (2.0, 0.32)] if lam else []) + [(3.0, 1)]:
            y0 = np.interp(x0, x, y)
            m = -lam * y0
            k = np.hypot(1, m)
            cx, cy = x0 - m / k * r, y0 + r / k + 0.03
            ax.add_patch(plt.Circle((cx, cy), r, color=INK, alpha=alpha, lw=0, zorder=5))
        if lam:
            ax.annotate("", xy=(cx + 2.3, cy + m * 2.0), xytext=(cx + 0.75, cy + m * 0.71),
                        arrowprops=dict(arrowstyle="-|>", color=INK, lw=2, mutation_scale=16))
        ax.set_xlim(0, 10); ax.set_ylim(0, 5.75); ax.set_aspect("equal"); ax.axis("off")
    axes[0].text(5, 5.25, "Flat ground (λ = 0)", ha="center", weight="bold")
    axes[1].text(5, 5.25, "Slope (λ greater than 0)", ha="center", weight="bold")
    axes[0].text(5, 1.2, "The ball stays still.\nDark energy never changes.", ha="center", va="center")
    axes[1].text(4.1, 1.0, "The ball rolls down slowly.\nDark energy weakens.", ha="center", va="center", fontsize=11.5)
    fig.tight_layout(w_pad=2)
    fig.savefig(os.path.join(FIG, "ball_and_slope.png"), facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    with open(os.path.join(de.OUT, "fits.csv"), encoding="utf-8") as f:
        row = next(r for r in csv.DictReader(f) if r["supernovae"] == "dovekie" and r["model"] == "phi")
    best_fit = float(row["omega_m"]), float(row["H0"]) / 100, float(row["lambda"])
    chain_ = np.load(os.path.join(de.OUT, "chain_dovekie.npz"))["chain"]
    best_, age_ = figure_composition(best_fit)
    figure_weakening(best_, age_, chain_)
    figure_slope()
    print("Figures saved in", FIG)
