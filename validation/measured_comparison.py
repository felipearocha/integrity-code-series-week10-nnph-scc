"""Crack growth law of this repo against measured full-scale rates.

Data: validation/measured/sun2021_x52_fullscale.csv (Sun, Zhou & Kang 2021, CC BY 4.0).

The law (src/pressure_spectrum.da_dN_Xing_HEDE) is the HEDE component of Xing's
model as printed in that article, Eqs. (6), (7) and Table 4. The article ran it on
these 39 rates and reports observed/predicted mean 1.06 and COV 61.2 % (Table 5),
plus the mean for six other values of D, Omega and c0 (Table 6). Reproducing those
numbers checks the implementation. The evaluation on the data is the article's;
this repo fitted nothing.

The article averages K_max over every depth measured in a test period. It does
not publish those depths, only each crack's depth at the start (a0) and end (af)
of the whole test. Depth rule used here ("reconstructed"): the mean of K_max at
a0 and af, except cracks 1-9-1 and 1-9-2, which grew in period VII, after the
periods used for them, so a0.

Not covered: underload interaction, residual stress, crack shape evolution,
coalescence, dormancy, hydrogen versus potential, steels other than X52.

Run: python -m validation.measured_comparison   (prints the tables, writes the figure)
"""
import csv
import os

import numpy as np

from src.crack_growth import K_I_deeppoint
from src.microstructure import get_zone_properties
from src.pressure_spectrum import da_dN_Xing_HEDE, f_crit

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "measured", "sun2021_x52_fullscale.csv")
FIGURE = os.path.join(HERE, "measured", "sun2021_x52_fullscale.png")

OD_M, WT_M, SY_MPA = 0.610, 0.0064, 421.0     # test pipes, Sun et al. 2021
DORMANT_FACTOR = 0.10                         # as in crack_growth.integrate_full
DEPTHS = ("reconstructed", "a0", "af")

# Table 5 (ZX-HEDE) and Table 6: observed/predicted as printed.
PAPER_MEAN, PAPER_COV = 1.06, 0.612
PAPER_TABLE6 = (({"D": 2.7e-11}, 1.46), ({"D": 2.0e-10}, 1.20),
                ({"omega": 3.818e-30}, 0.29), ({"omega": 4.317e-30}, 0.23),
                ({"c0": 2.0e-6}, 0.74), ({"c0": 5.0e-4}, 0.25))


def load() -> list:
    with open(DATA, encoding="utf-8") as f:
        rows = list(csv.DictReader(line for line in f if not line.startswith("#")))
    return [{k: (v if k in ("crack_id", "period") else float(v)) for k, v in r.items()}
            for r in rows]


def predict(row: dict, depth: str = "reconstructed", zone: str = None, **law) -> dict:
    """
    Predicted rate [mm/s] for one measured row. zone=None is the law alone, as in
    the article; a zone name adds the model's zone factor and dormancy rule.
    law: keyword arguments of da_dN_Xing_HEDE (D, omega, c0, T).
    """
    P_bar = 10.0 * row["smax_over_sy"] * SY_MPA * 2.0 * WT_M / OD_M

    def K(a_mm):
        return K_I_deeppoint(a_mm / 1e3, row["length_mm"] / 2e3, P_bar, OD_M, WT_M)

    if depth == "a0" or (depth == "reconstructed" and row["crack_id"].startswith("1-9")):
        K_max = K(row["a0_mm"])
    elif depth == "af":
        K_max = K(row["af_mm"])
    else:
        K_max = 0.5 * (K(row["a0_mm"]) + K(row["af_mm"]))
    dK = (1.0 - row["R"]) * K_max
    f_Hz = 1.0 / (60.0 * (row["t1_min"] + row["t2_min"]))
    p = get_zone_properties(zone) if zone else {"K_IH": 0.0, "da_dt_factor": 1.0}
    da_dN = da_dN_Xing_HEDE(K_max, dK, f_Hz, sigma_y_MPa=SY_MPA,
                            microstructure_factor=p["da_dt_factor"], **law)
    dormant = K_max < p["K_IH"]               # hydrogen half of the test taken as met
    fc = f_crit(K_max, dK, SY_MPA, **{k: v for k, v in law.items() if k != "c0"})
    return {"rate": (DORMANT_FACTOR if dormant else 1.0) * da_dN * f_Hz * 1e3,
            "K_max": K_max, "dormant": dormant, "below_fcrit": f_Hz <= fc,
            "capped": da_dN >= 1e-3}


def stats(ratio) -> dict:
    ratio = np.asarray(ratio, float)
    log = np.log10(ratio)
    return {"n": ratio.size, "mean": ratio.mean(), "median": np.median(ratio),
            "min": ratio.min(), "max": ratio.max(),
            "cov": ratio.std(ddof=1) / ratio.mean(), "sd_log10": log.std(ddof=1),
            "factor2": np.mean(np.abs(log) <= np.log10(2.0))}


def compare(depth: str = "reconstructed", zone: str = None, **law) -> dict:
    """
    Over the 39 rows: predicted/measured statistics, and in 'z' the
    observed/predicted statistics the article reports.
    """
    rows = load()
    pred = [predict(r, depth, zone, **law) for r in rows]
    ratio = np.array([p["rate"] / (r["rate_1e-8_mm_s"] * 1e-8) for p, r in zip(pred, rows)])
    return {**stats(ratio), "z": stats(1.0 / ratio),
            "dormant": sum(p["dormant"] for p in pred),
            "below_fcrit": sum(p["below_fcrit"] for p in pred),
            "capped": sum(p["capped"] for p in pred), "ratio": ratio,
            "K_max": np.array([p["K_max"] for p in pred]),
            "pred": np.array([p["rate"] for p in pred])}


def figure(path: str = FIGURE) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = load()
    obs = np.array([r["rate_1e-8_mm_s"] * 1e-8 for r in rows])
    s = compare()
    fig, ax = plt.subplots(figsize=(7.5, 6))
    for pipe, marker, colour in (("1", "o", "#1b3a5c"), ("2", "s", "#c4611a")):
        i = [k for k, r in enumerate(rows) if r["crack_id"].startswith(pipe)]
        ax.plot(obs[i], s["pred"][i], marker, color=colour, ms=6, ls="none",
                label=f"pipe {pipe} ({len(i)} rates)")
    x = np.array([3e-9, 1e-7])
    ax.plot(x, x, "k-", lw=1, label="predicted = measured")
    ax.plot(x, 2 * x, "k--", lw=0.8, label="factor of 2")
    ax.plot(x, x / 2, "k--", lw=0.8)
    ax.set(xscale="log", yscale="log", xlim=x, ylim=x, xlabel="measured da/dt [mm/s]",
           ylabel="predicted da/dt [mm/s]",
           title="HEDE component of Xing's model, 39 full-scale X52 rates\n"
                 "(data and model evaluation: Sun et al. 2021)")
    ax.legend(loc="lower right", fontsize=9)
    ax.grid(True, which="both", alpha=0.2)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(path: str = FIGURE) -> None:
    print("observed / predicted, 39 rates, 21 cracks, 2 pipes (law as published)")
    print(f"{'source':<22}{'mean':>6}{'COV %':>7}{'min':>6}{'max':>6}")
    print(f"{'article, Table 5':<22}{PAPER_MEAN:6.2f}{100 * PAPER_COV:7.1f}{0.16:6.2f}{2.49:6.2f}")
    for depth in DEPTHS:
        z = compare(depth)["z"]
        print(f"{'here, ' + depth:<22}{z['mean']:6.2f}{100 * z['cov']:7.1f}{z['min']:6.2f}{z['max']:6.2f}")
    print("\nTable 6 means (article / here, reconstructed depth)")
    for law, mean in PAPER_TABLE6:
        print(f"  {law}  {mean:.2f} / {compare(**law)['z']['mean']:.2f}")
    print("\ntemperature (not printed in the article): mean observed/predicted")
    print("  " + "   ".join(f"{T:.2f} K: {compare(T=T)['z']['mean']:.2f}" for T in (288.15, 293.15, 298.15)))

    print("\npredicted / measured")
    print(f"{'case':<26}{'median':>7}{'mean':>6}{'min':>6}{'max':>6}{'within x2':>10}{'dormant':>8}")
    for label, kw in (("law, reconstructed depth", {}), ("law, a0", {"depth": "a0"}),
                      ("law, af", {"depth": "af"}), ("pipeline, vintage_x52", {"zone": "vintage_x52"}),
                      ("pipeline, base (X65)", {"zone": "base"})):
        s = compare(**kw)
        print(f"{label:<26}{s['median']:7.2f}{s['mean']:6.2f}{s['min']:6.2f}{s['max']:6.2f}"
              f"{s['factor2']:10.0%}{s['dormant']:8d}")

    rows, s = load(), compare()
    print("\nby loading condition (law, reconstructed depth)")
    for key in sorted({(r["smax_over_sy"], r["R"]) for r in rows}):
        i = [k for k, r in enumerate(rows) if (r["smax_over_sy"], r["R"]) == key]
        obs = np.median([rows[k]["rate_1e-8_mm_s"] for k in i]) * 1e-8
        print(f"  smax/SY={key[0]:.2f} R={key[1]:.2f} n={len(i):2d}  measured median {obs:.2e} mm/s"
              f"  predicted median {np.median(s['pred'][i]):.2e}  ratio median {np.median(s['ratio'][i]):5.2f}")
    print("\nby pipe (two specimens): median predicted/measured")
    for pipe in "12":
        i = [k for k, r in enumerate(rows) if r["crack_id"].startswith(pipe)]
        print(f"  pipe {pipe} n={len(i)}  {np.median(s['ratio'][i]):.2f}")
    at = {(r["crack_id"], r["period"]): (r["rate_1e-8_mm_s"], s["pred"][k]) for k, r in enumerate(rows)}
    pairs = [(v[0] / at[c, "II"][0], v[1] / at[c, "II"][1]) for (c, p), v in at.items()
             if c.startswith("2") and p == "III" and (c, "II") in at]
    print(f"pipe 2, same crack and stress, R 0.53 -> 0.80 ({len(pairs)} cracks): median rate ratio "
          f"measured {np.median([m for m, _ in pairs]):.2f}, law {np.median([p for _, p in pairs]):.2f}")
    z = compare("mean")["z"]
    print(f"mean depth for every row, no 1-9 exception: mean {z['mean']:.2f}, COV {100 * z['cov']:.1f} %")
    f = [1.0 / (60.0 * (r["t1_min"] + r["t2_min"])) for r in rows]
    print(f"\ntested envelope: f {min(f):.2e} to {max(f):.2e} Hz, R {min(r['R'] for r in rows)} to "
          f"{max(r['R'] for r in rows)}, K_max {s['K_max'].min():.1f} to {s['K_max'].max():.1f} MPa m^0.5, "
          f"{s['below_fcrit']} of 39 rows at or below f_crit")
    figure(path)
    print(f"\nfigure: {path}")


if __name__ == "__main__":
    main()
