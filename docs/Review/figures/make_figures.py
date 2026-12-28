"""Creates the figures of Revision 1 (review AE2613).

    python make_figures.py            use the stored daily values (daily_evaporation.csv)
    python make_figures.py --refresh  query the daily values from the InfluxDB again

The daily values follow getFormula.ipynb exactly (same functions, days and Kc spline) and
reproduce Table 1 of the paper. The database token is read from the notebook, not stored here.
"""
import io, json, re, sys, zipfile
from datetime import datetime, timedelta
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch
from PIL import Image, ImageDraw
from scipy.interpolate import UnivariateSpline

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CSV = HERE / "daily_evaporation.csv"
SUBMITTED = ROOT / "docs/Paper/Drain-Based Irrigation Scheduling.docx"

# Calibrated weekly support points (getFormula.ipynb, cell 13)
KW = np.array([18, 19, 20, 21, 21.5, 22, 23, 24, 25, 26, 27, 27.5, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39])
KC = np.array([0.5, 1, 1.44, 2.49, 3.5, 5.5, 4.5, 3.8, 3.5, 3, 2.5, 4.62, 3.86, 3.21, 3, 2.5, 2, 4, 5.3, 3.71, 3.56, 2.4, 0.5])

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.3, "axes.axisbelow": True})


def refresh():
    """Read-only export of the daily water balance and the calculated evaporation."""
    import pytz, requests
    nb = json.load(open(ROOT / "data/script/getFormula.ipynb", encoding="utf-8"))
    src = lambda i: "".join(nb["cells"][i]["source"])
    ns = {}
    for code in (src(1), src(11), src(13).split("# Plot")[0], src(15).split("#test evaporation")[0]):
        exec(code, ns)
    token = re.search(r'token = "([^"]+)"', src(1)).group(1)

    def raw(flt):
        q = ('from(bucket:"SensorNodes")|> range(start:2023-05-15T22:00:00Z, stop:2023-09-14T22:00:00Z)'
             f'|> filter(fn:(r)=>{flt})|> keep(columns:["_time","_value","channel"])')
        r = requests.post("http://192.168.8.15:8086/api/v2/query?org=home", data=q, timeout=120, headers={
            "Authorization": "Token " + token, "Content-Type": "application/vnd.flux", "Accept": "application/csv"})
        r.raise_for_status()
        lines = [l for l in r.text.splitlines() if l and not l.startswith("#")]
        d = pd.read_csv(io.StringIO("\n".join(lines[:1] + [l for l in lines if "_time" not in l])))
        d["t"] = pd.to_datetime(d["_time"], utc=True, format="ISO8601")
        return d

    light = raw('r["_measurement"]=="2CF7F1C0449000CD" and r["_field"]=="light_intensity"')
    tz, rows = pytz.timezone("Europe/Berlin"), []
    for cell, days in (("D0", ns["dataD0"]), ("D2", ns["dataD2"])):
        vol = raw(f'r["_measurement"]=="70B3D57ED005C6{cell}" and r["_field"]=="volume"')
        vol["channel"] = vol["channel"].astype(int)
        for m, d in days:
            day = datetime(2023, m, d)
            a, b = tz.localize(day), tz.localize(day + timedelta(days=1))

            def series(x):
                y = x[(x.t >= a) & (x.t < b)].sort_values("t")
                return (y.t - a).dt.total_seconds().to_numpy(), y["_value"].to_numpy()

            t, drain = series(vol[vol.channel == 4])
            drip = np.interp(t, *series(vol[vol.channel == 3]))
            lux = np.interp(t, *series(light))
            i, j = ns["find_daytime"](lux)
            rad = ns["lux_to_megajoule"](t[i:j], lux[i:j])
            calc = float(np.sum(ns["calculate_evaporation_solar"](day, 1.0, 0.16, rad)))
            iso = day.isocalendar()
            week = iso.week + (iso.weekday - 1) / 7
            kc = float(ns["KcSplineFit"](week))
            meas = float(drip[i:j].sum() * 8 - drain[i:j].sum())
            rows.append(dict(cell=cell, date=day.date().isoformat(), calendar_week=round(week, 4),
                             radiation_MJ_m2=float(rad.sum()), measured_L=meas, calculated_L=calc,
                             kc_model=kc, kc_measured=meas / (calc / kc)))
    pd.DataFrame(rows).to_csv(CSV, index=False, float_format="%.6g")


def save(fig, name):
    fig.savefig(HERE / name, dpi=300)
    plt.close(fig)


def figure2(df):
    x = np.linspace(KW.min(), KW.max(), 400)
    fig, ax = plt.subplots(figsize=(6.3, 2.8), layout="constrained")
    ax.plot(df.calendar_week, df.kc_measured, "o", ms=4, color="0.55", alpha=0.75, mew=0,
            label="daily values from measured water balance")
    ax.plot(x, UnivariateSpline(KW, KC, s=0, k=2)(x), "-", color="C0", label="quadratic spline")
    ax.plot(KW, KC, "s", ms=4, color="C0", label="calibrated weekly values")
    ax.set(xlabel="Calendar week", ylabel="Crop coefficient $K_c$ (-)", ylim=(0, None))
    fig.legend(fontsize=7.5, loc="outside upper center", ncols=3, frameon=False)
    save(fig, "figure2_kc.png")


def reward(drain):
    return np.interp(drain, [-0.5, 0.5, 1, 1.5, 2.5], [-1, 0, 1, 0, -1])


def figure4():
    x = np.linspace(-2, 4, 601)
    fig, ax = plt.subplots(figsize=(6.3, 6.3 * 1550670 / 5759450), layout="constrained")
    ax.axhline(0, color="k", alpha=0.3, lw=1)
    ax.axvline(0, color="k", alpha=0.3, lw=1)
    ax.plot(x, reward(x), "b-", lw=1.8)
    ax.set(xlabel=r"$drain_{target}$ in L", ylabel="Reward $r$ (-)")
    save(fig, "figure4_reward.png")


def figure5(df):
    x, y = df.measured_L.to_numpy(), df.calculated_L.to_numpy()
    slope = (x * y).sum() / (x * x).sum()
    end = np.array([0, max(x.max(), y.max())])
    fig, ax = plt.subplots(figsize=(6.3, 3.2), layout="constrained")
    ax.scatter(x, y, marker="D", s=22, color="green", alpha=0.7, label="daily value of a measuring cell")
    ax.plot([0, x.max()], [0, slope * x.max()], "r--", lw=1.6, label=f"linear regression y = {slope:.2f}x")
    ax.plot(end, end, "b-", lw=1.6, label="1:1 line")
    ax.set(xlabel="Measured evaporation per measuring cell in L day$^{-1}$",
           ylabel="Calculated evaporation\nper measuring cell in L day$^{-1}$")
    ax.legend(fontsize=7.5)
    save(fig, "figure5_evaporation.png")
    r2 = np.corrcoef(x, y)[0, 1] ** 2
    rmse = np.sqrt(((x - y) ** 2).mean())
    print(f"n={len(x)} r2={r2:.2f} RMSE={rmse:.2f} RE={100 * rmse / x.mean():.1f} "
          f"MAE={abs(x - y).mean():.2f} MBE={(y - x).mean():.2f}  (Table 1: 0.69 13.21 36.8 9.79 4.15)")


def figure7():
    """Removes only the meaningless y tick label '1' from the submitted violin plots."""
    with zipfile.ZipFile(SUBMITTED) as z:
        for src, dst in (("image10.png", "figure7a_interval.png"), ("image11.png", "figure7b_fullday.png")):
            im = Image.open(io.BytesIO(z.read("word/media/" + src))).convert("RGB")
            draw = ImageDraw.Draw(im)
            for y in (139, 434, 729):          # centre lines of the three rows
                for x0, x1 in ((0, 27), (695, 720)):  # left of the axes frames
                    draw.rectangle((x0, y - 9, x1, y + 9), fill="white")
            im.save(HERE / dst)


def figure3():
    fig = plt.figure(figsize=(6.3, 5.0))
    ax = fig.add_axes([0, 0.55, 1, 0.45]); ax.axis("off"); ax.set(xlim=(0, 100), ylim=(0, 45))

    def box(x, y, w, h, text, color):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1.2", fc=color, ec="0.3", lw=0.9))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=7.5)

    def arrow(p, q):
        ax.annotate("", q, p, arrowprops=dict(arrowstyle="-|>", color="0.25", lw=1.1, shrinkA=0, shrinkB=0))

    blue, green, orange = "#dbe9f6", "#dff0d8", "#fdebd0"
    ax.text(1, 42, "a)", fontsize=10, va="center")
    ax.text(16, 42, "Online RL", fontsize=9, ha="center", va="center", weight="bold")
    ax.text(68, 42, "Offline RL (this study)", fontsize=9, ha="center", va="center", weight="bold")
    box(5, 28, 22, 8, "Agent", orange)
    box(5, 8, 22, 8, "Environment\n(crop or simulator)", green)
    arrow((9, 27.4), (9, 16.8)); arrow((23, 16.8), (23, 27.4))
    ax.text(10, 22, "action", fontsize=7, va="center"); ax.text(22.3, 22, "state,\nreward", fontsize=7, va="center", ha="right")
    ax.text(16, 3, "learns by trial and error", fontsize=7.5, ha="center", style="italic")
    ax.plot([34, 34], [2, 43], color="0.7", lw=0.8)
    box(38, 28, 16, 8, "Weather data,\nET model", green)
    box(60, 28, 16, 8, "Fixed dataset\n$(s, a, s', r)$", blue)
    box(82, 28, 16, 8, "Training\nBCQ, PLAS, IQL", orange)
    box(82, 8, 16, 8, "Learned\npolicy", orange)
    box(49, 8, 27, 8, "Evaluation on simulated\nand measured episodes", green)
    arrow((54.8, 32), (59.2, 32)); arrow((76.8, 32), (81.2, 32)); arrow((90, 27.4), (90, 16.8)); arrow((81.2, 12), (76.8, 12))
    ax.text(68, 3, "no interaction with crop or simulator during training", fontsize=7.5, ha="center", style="italic")

    t = np.linspace(9, 24, 1501)
    rate = np.clip(np.sin(np.pi * (t - 5.5) / 15.5), 0, None) * (t < 21)
    cum = np.concatenate(([0], np.cumsum((rate[1:] + rate[:-1]) / 2 * np.diff(t))))
    starts, step = [0], cum[-1] / 4.45
    while cum[-1] - cum[starts[-1]] > step:
        starts.append(int(np.argmax(cum >= cum[starts[-1]] + step)))
    axes = [fig.add_axes([0.13, 0.305, 0.85, 0.17]), fig.add_axes([0.13, 0.085, 0.85, 0.17])]
    fig.text(0.01, 0.49, "b)", fontsize=10)
    colors = ["#cfe2f3", "#e6f0fa"]
    reset = np.concatenate([cum[a:b] - cum[a] for a, b in zip(starts, starts[1:] + [len(t)])])
    for k, (a, b) in enumerate(zip(starts, starts[1:] + [len(t)])):
        last = b == len(t)
        axes[0].axvspan(t[a], t[b - 1], color="0.9" if last else colors[k % 2], lw=0)
        axes[0].text((t[a] + t[b - 1]) / 2, step * 1.17, "excluded (no irrigation)" if last else f"Episode {k + 1}",
                     ha="center", va="center", fontsize=7)
    axes[1].axvspan(9, 24, color=colors[0], lw=0)
    axes[1].text(21, cum[-1] * 1.17, "one episode per day", ha="center", va="center", fontsize=7)
    for ax, y, name in zip(axes, (reset, cum), ("Irrigation-interval-based", "Full-day-based")):
        ax.plot(t, y, color="C0", lw=1.5)
        for a in starts:
            ax.axvline(t[a], color="C3", ls="--", lw=1)
        ax.set(xlim=(9, 24), ylim=(0, y.max() * 1.35), yticks=[], xticks=range(9, 25, 3))
        ax.set_ylabel("cumulative\nvariable", fontsize=7.5); ax.grid(False); ax.tick_params(labelsize=7.5)
        ax.set_title(name, fontsize=8, loc="left", pad=3)
    axes[0].set_xticklabels([])
    axes[1].set_xlabel("Time of day in h (dashed lines: irrigation events)", fontsize=8)
    save(fig, "figure3_offline_rl.png")


if __name__ == "__main__":
    if "--refresh" in sys.argv or not CSV.exists():
        refresh()
    data = pd.read_csv(CSV)
    figure2(data); figure3(); figure4(); figure5(data); figure7()
