"""Crack growth rate law of this repo against measured full-scale rates.

Data: validation/measured/sun2021_x52_fullscale.csv (Sun, Zhou & Kang 2021, CC BY 4.0).

Covered: the per-cycle rate law da_dN_Chen_Xing with the Newman-Raju deep-point K,
for one constant-amplitude cycle per test period (da/dt = f * da/dN, f = 1/(t1+t2),
as in Sun et al.). Not covered: underload interaction, residual stress, crack shape
evolution, coalescence, hydrogen versus potential.

The paper gives each crack's depth at the start (a0) and end (af) of the whole test,
not per period, so every rate is predicted at both; K rises with depth, so the two
bracket the prediction. Nothing is fitted to these data.

Run: python -m validation.measured_comparison   (prints the table, writes the figure)
"""
import csv
import os

import numpy as np

from src.crack_growth import K_I_deeppoint
from src.microstructure import get_zone_properties
from src.pressure_spectrum import da_dN_Chen_Xing

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "measured", "sun2021_x52_fullscale.csv")
FIGURE = os.path.join(HERE, "measured", "sun2021_x52_fullscale.png")

OD_M, WT_M, SY_MPA = 0.610, 0.0064, 421.0     # test pipes, Sun et al. 2021
DORMANT_FACTOR = 0.10                         # as in crack_growth.integrate_full
ZONES = ("vintage_x52", "base")               # the model's X52 zone; X65 base as sensitivity


def load() -> list:
    with open(DATA, encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return [{k: (v if k in ("crack_id", "period") else float(v)) for k, v in r.items()}
            for r in rows]


def predict(row: dict, a_mm: float, zone: str) -> dict:
    """Model growth rate [mm/s] for one measured row at crack depth a_mm."""
    p = get_zone_properties(zone)
    P_bar = 10.0 * row["smax_over_sy"] * SY_MPA * 2.0 * WT_M / OD_M
    K_max = K_I_deeppoint(a_mm / 1e3, row["length_mm"] / 2e3, P_bar, OD_M, WT_M)
    f_Hz = 1.0 / (60.0 * (row["t1_min"] + row["t2_min"]))
    da_dN = da_dN_Chen_Xing(a_mm / 1e3, K_max, (1.0 - row["R"]) * K_max, f_Hz,
                            p["C_H_bulk"], microstructure_factor=p["da_dt_factor"])
    # Hydrogen half of the dormancy test taken as met (the cracks grew).
    dormant = K_max < p["K_IH"]
    return {"rate": (DORMANT_FACTOR if dormant else 1.0) * da_dN * f_Hz * 1e3,
            "K_max": K_max, "dormant": dormant, "capped": da_dN >= 1e-3}


def stats(ratio) -> dict:
    ratio = np.asarray(ratio, float)
    log = np.log10(ratio)
    return {"n": ratio.size, "mean": ratio.mean(), "median": np.median(ratio),
            "min": ratio.min(), "max": ratio.max(),
            "cov": ratio.std(ddof=1) / ratio.mean(), "sd_log10": log.std(ddof=1),
            "factor2": np.mean(np.abs(log) <= np.log10(2.0))}


def compare(zone: str, depth: str) -> dict:
    """predicted / measured over the 39 rows, model evaluated at depth 'a0_mm' or 'af_mm'."""
    rows = load()
    pred = [predict(r, r[depth], zone) for r in rows]
    ratio = [p["rate"] / (r["rate_1e-8_mm_s"] * 1e-8) for p, r in zip(pred, rows)]
    return {**stats(ratio), "dormant": sum(p["dormant"] for p in pred),
            "capped": sum(p["capped"] for p in pred), "ratio": np.array(ratio),
            "pred": np.array([p["rate"] for p in pred])}


def figure(path: str = FIGURE) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    obs = np.array([r["rate_1e-8_mm_s"] * 1e-8 for r in load()])
    fig, ax = plt.subplots(figsize=(7.5, 6))
    for zone, marker, colour in (("vintage_x52", "o", "#1b3a5c"), ("base", "x", "#c4611a")):
        lo, hi = compare(zone, "a0_mm")["pred"], compare(zone, "af_mm")["pred"]
        ax.vlines(obs, lo, hi, color=colour, lw=0.8, alpha=0.6)
        ax.plot(obs, lo, marker, color=colour, ms=5, ls="none", label=f"{zone} zone, at a0 (bar to af)")
    x = np.array([3e-9, 1e-7])
    ax.plot(x, x, "k-", lw=1, label="predicted = measured")
    ax.plot(x, 2 * x, "k--", lw=0.8, label="factor of 2")
    ax.plot(x, x / 2, "k--", lw=0.8)
    ax.set(xscale="log", yscale="log", xlim=x, xlabel="measured da/dt [mm/s]",
           ylabel="predicted da/dt [mm/s]",
           title="Rate law against 39 full-scale X52 rates (Sun et al. 2021)")
    ax.legend(loc="lower right", fontsize=8)
    ax.grid(True, which="both", alpha=0.2)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(path: str = FIGURE) -> None:
    print("predicted / measured, 39 rates, 21 cracks, 2 pipes")
    print(f"{'zone':<12}{'depth':<6}{'median':>9}{'mean':>9}{'min':>8}{'max':>9}"
          f"{'COV':>6}{'sd log10':>9}{'within x2':>10}{'dormant':>8}{'capped':>7}")
    for zone in ZONES:
        for depth in ("a0_mm", "af_mm"):
            s = compare(zone, depth)
            print(f"{zone:<12}{depth[:2]:<6}{s['median']:9.1f}{s['mean']:9.1f}{s['min']:8.2f}{s['max']:9.1f}"
                  f"{s['cov']:6.2f}{s['sd_log10']:9.2f}{s['factor2']:10.0%}{s['dormant']:8d}{s['capped']:7d}")
    rows, s = load(), compare("vintage_x52", "a0_mm")
    print("\nby loading condition (vintage_x52, at a0)")
    for key in sorted({(r["smax_over_sy"], r["R"]) for r in rows}):
        i = [k for k, r in enumerate(rows) if (r["smax_over_sy"], r["R"]) == key]
        obs = np.median([rows[k]["rate_1e-8_mm_s"] for k in i]) * 1e-8
        print(f"  smax/SY={key[0]:.2f} R={key[1]:.2f} n={len(i):2d}  measured median {obs:.2e} mm/s"
              f"  predicted median {np.median(s['pred'][i]):.2e}  ratio median {np.median(s['ratio'][i]):8.1f}")
    figure(path)
    print(f"\nfigure: {path}")


if __name__ == "__main__":
    main()
