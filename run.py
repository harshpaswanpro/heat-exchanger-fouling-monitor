"""Track heat-exchanger fouling, forecast the cleaning date and catch a drifting sensor."""
import numpy as np
import pandas as pd

from style import *

AREA, U_CLEAN, CP_HOT, CP_COLD = 400., 450., 2300., 2100.    # m2, W/m2K, J/kgK
RF_LIMIT = 5e-4                                            # clean at this fouling resistance, m2K/W
RATE = 3.5e-6                                              # true fouling per day (hidden from the monitor)
CLEAN_DAYS, DRIFT_START, DRIFT = [140, 280], 300, .06      # sensor drift, K per day
FUEL, FURNACE_EFF, CLEAN_COST = 8.0, .85, 45_000           # assumed: $/GJ, -, $ per cleaning


def u_clean(m_hot, m_cold):
    """Clean coefficient falls when flow falls, so flow must be corrected for."""
    return U_CLEAN / (.5 * (50 / m_hot) ** .8 + .5 * (60 / m_cold) ** .8)


def outlet_temps(m_hot, m_cold, th_in, tc_in, u):
    """Counter-current exchanger by the effectiveness-NTU method."""
    ch, cc = m_hot * CP_HOT, m_cold * CP_COLD
    c_min, c_max = np.minimum(ch, cc), np.maximum(ch, cc)
    ntu, r = u * AREA / c_min, c_min / c_max
    e = np.exp(-ntu * (1 - r))
    duty = (1 - e) / (1 - r * e) * c_min * (th_in - tc_in)
    return th_in - duty / ch, tc_in + duty / cc, duty


def make_plant(days=365, seed=9):
    """One reading every 4 hours for a year, with noisy sensors and changing flows."""
    rng = np.random.default_rng(seed)
    n = days * 6
    t = np.arange(n) / 6
    wander = lambda scale: pd.Series(rng.normal(0, 1, n)).ewm(span=60).mean().to_numpy() * scale
    m_hot, m_cold = 50 + wander(25), 60 + wander(30)
    th, tc = 180 + wander(15), 40 + wander(12)
    since = t - np.array([max([0] + [c for c in CLEAN_DAYS if c <= d]) for d in t])
    rf = RATE * since
    hot_out, cold_out, _ = outlet_temps(m_hot, m_cold, th, tc, 1 / (1 / u_clean(m_hot, m_cold) + rf))
    noisy = lambda v, s: v + rng.normal(0, s, n)
    return pd.DataFrame({"day": t, "m_hot": noisy(m_hot, .3), "m_cold": noisy(m_cold, .35), "th_in": noisy(th, .3), "th_out": noisy(hot_out, .3), "tc_in": noisy(tc, .3),
                         "tc_out": noisy(cold_out, .3) + DRIFT * np.maximum(0, t - DRIFT_START), "true_rf": rf})


def fouling(d):
    """Fouling resistance from the hot side and log-mean temperature difference."""
    duty = d.m_hot * CP_HOT * (d.th_in - d.th_out)
    tc_out = d.tc_in + duty / (d.m_cold * CP_COLD)           # from the heat balance, so cold-sensor drift does no harm
    a, b = d.th_in - tc_out, d.th_out - d.tc_in
    lmtd = np.where(np.abs(a - b) < 1e-6, a, (a - b) / np.log(a / b))
    return 1 / (duty / (AREA * lmtd)) - 1 / u_clean(d.m_hot, d.m_cold)


def forecast(day, rf, limit=RF_LIMIT):
    """Straight-line fit; returns the day the limit is expected to be reached."""
    slope, start = np.polyfit(day, rf, 1)
    return (limit - start) / slope if slope > 0 else np.inf


def drift_alarm(d, train_days=100, threshold=8., slack=.5):
    """CUSUM on the difference between measured and heat-balance cold outlet temperature."""
    gap = d.tc_out - (d.tc_in + d.m_hot * CP_HOT * (d.th_in - d.th_out) / (d.m_cold * CP_COLD))
    daily = gap.groupby(d.day.astype(int)).mean()
    z = (daily - daily[:train_days].mean()) / daily[:train_days].std()
    up, path = 0., []
    for v in z:
        up = max(0., up + v - slack); path.append(up)
    path = pd.Series(path, index=daily.index)
    hits = path[path > threshold]
    return (int(hits.index[0]) if len(hits) else None), path


def cleaning_cost_per_day(interval, rate=RATE):
    """Average daily cost of lost heat plus cleaning, for one cleaning cycle."""
    t = np.linspace(0, interval, 300)
    clean = outlet_temps(50., 60., 180., 40., U_CLEAN)[2]
    lost = clean - outlet_temps(50., 60., 180., 40., 1 / (1 / U_CLEAN + rate * t))[2]
    money = lost * 86400 / 1e9 / FURNACE_EFF * FUEL
    return (np.trapezoid(money, t) + CLEAN_COST) / interval


def main():
    d = make_plant()
    d["rf"] = fouling(d)
    daily = d.groupby(d.day.astype(int)).mean()
    daily["smooth"] = np.nan
    for a, b in zip([0] + CLEAN_DAYS, CLEAN_DAYS + [365]):
        daily.loc[a:b - 1, "smooth"] = daily.rf.loc[a:b - 1].rolling(7, min_periods=1).mean()
    true_limit = CLEAN_DAYS[0] + RF_LIMIT / RATE           # second cycle, had it not been cleaned
    predictions = pd.Series({k: forecast(d.day[(d.day >= 140) & (d.day < 140 + k)], d.rf[(d.day >= 140) & (d.day < 140 + k)]) for k in range(10, 131, 3)})

    # 1. Raw temperature against corrected fouling
    fig, axes = plt.subplots(2, 1, figsize=(9, 5.6), sharex=True)
    axes[0].plot(d.day, d.th_out, color=MUTED, lw=.8); axes[0].set(ylabel="Hot outlet (°C)", title="Outlet temperature is noisy; corrected fouling shows a clear trend")
    axes[1].plot(daily.index, 1e4 * daily.rf, ".", color="#9dc8f7", ms=4); axes[1].plot(daily.index, 1e4 * daily.smooth, color=BLUE)
    axes[1].axhline(1e4 * RF_LIMIT, color=ORANGE, ls="--"); axes[1].text(2, 1e4 * RF_LIMIT + .12, "Clean at this level", color=INK)
    for c in CLEAN_DAYS:
        axes[1].text(c + 4, 4.3, "cleaned", color=SECONDARY, fontsize=9)
    axes[1].set(xlabel="Day", ylabel="Fouling (10⁻⁴ m²K/W)", ylim=(-.4, 6))
    save(fig, "1_fouling.png")

    # 2. Sensor drift
    alarm, path = drift_alarm(d)
    fig, ax = plt.subplots(figsize=(8, 3.8))
    ax.plot(path.index, path.clip(upper=60), color=BLUE); ax.axhline(8, color=ORANGE, ls="--"); ax.text(3, 10, "Alarm level", color=INK)
    ax.annotate(f"Alarm on day {alarm}", (alarm, 8), xytext=(alarm - 120, 34), color=INK, fontweight="bold", arrowprops=dict(arrowstyle="-", color=SECONDARY))
    ax.set(title=f"Heat-balance check catches a sensor that starts drifting on day {DRIFT_START}", xlabel="Day", ylabel="Drift score (CUSUM)")
    save(fig, "2_sensor_drift.png")

    # 3. How often to clean
    options = np.arange(30, 366, 5)
    cost = np.array([cleaning_cost_per_day(x) for x in options])
    best = int(options[cost.argmin()])
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(options, cost, color=BLUE); ax.plot(best, cost.min(), "o", color=ORANGE, ms=10)
    ax.annotate(f"Every {best} days: ${cost.min():,.0f} a day", (best, cost.min()), xytext=(0, 30), textcoords="offset points", ha="center", color=INK, fontweight="bold")
    ax.set(title="Cleaning too often or too rarely both cost money", xlabel="Days between cleanings", ylabel="Average cost per day ($)", ylim=(0, cost.max() * 1.05))
    save(fig, "3_cleaning_interval.png")

    # Demo: forecast settling down
    fig, ax = plt.subplots(figsize=(8, 4.2))
    keys = list(predictions.index)

    def frame(i):
        k = keys[min(i, len(keys) - 1)]
        s = daily.rf.loc[140:140 + k - 1]
        fit = np.polyfit(s.index - 139.5, s, 1)
        x = np.array([0, 200])
        ax.clear(); ax.plot(s.index - 139.5, 1e4 * s, ".", color=BLUE, ms=6); ax.plot(x, 1e4 * np.polyval(fit, x), color=ORANGE)
        ax.axhline(1e4 * RF_LIMIT, color=SECONDARY, ls="--", lw=1.2)
        ax.set(xlim=(0, 200), ylim=(-.6, 7), xlabel="Days since cleaning", ylabel="Fouling (10⁻⁴ m²K/W)", title=f"After {k} days: clean around day {predictions[k] - 140:.0f} (true answer: {true_limit - 140:.0f})")
    save_gif(fig, frame, len(keys) + 7, fps=5)

    daily.drop(columns=["day"]).round(7).to_csv(RESULTS / "daily_monitor.csv")
    good = d.day < 365
    save_metrics({"readings": len(d), "rf_error_pct_of_limit": round(100 * (daily.smooth - daily.true_rf).abs()[good.groupby(d.day.astype(int)).first()].mean() / RF_LIMIT, 1),
                  "forecast_60_day": round(predictions[61] - 140), "true_day": round(true_limit - 140), "forecast_error_days": round(abs(predictions[61] - true_limit), 1),
                  "drift_start": DRIFT_START, "drift_alarm_day": alarm, "drift_size_at_alarm_k": round(DRIFT * (alarm - DRIFT_START), 1), "best_interval_days": best,
                  "best_cost_per_day": round(cost.min()), "yearly_cost_per_day": round(cost[-1]), "saving_vs_yearly_usd": round(365 * (cost[-1] - cost.min()), -2)})


if __name__ == "__main__":
    main()
