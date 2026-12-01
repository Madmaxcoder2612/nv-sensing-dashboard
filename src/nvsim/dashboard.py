"""Build the self-contained benchmark dashboard (results/dashboard.html).

The page is one HTML file with its own CSS and JavaScript and the simulated data embedded as JSON.
It loads nothing from the internet (no libraries, fonts, images or requests). All data is SIMULATED.

Usage:  python -m nvsim.dashboard [--out results/dashboard.html] [--runs 300]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .benchmark import (ALPHA, CAL_SAMPLES, FS_HZ, M_OF_N, N, N_WIN, ONSET_S, Fault, Params, T,
                        alarm_state, calibrate, error_budget, evaluate, false_alarm_rate_per_hour,
                        monitor_statistic, observed_false_alarms_per_hour, residual_variance, simulate,
                        threshold)

# id, label, fault, rich calibration, one-line explanation of what to look for
SCENARIOS = [
    ("ok", "No fault (good results)", None, True,
     "Both sensors are healthy and calibrated. The monitor should stay quiet. Any alarm here is a false alarm."),
    ("poor_cal", "No fault, poor calibration", None, False,
     "No fault, but the MEMS was calibrated with too little sensor motion. It still looks fine at first, then the "
     "monitor raises false alarms because the calibration does not generalise."),
    ("offset3", "MEMS offset +3 µT", Fault("offset", 3.0), True,
     "A sudden 3 µT offset on the MEMS x axis at 60 s. Easily larger than the noise: caught within seconds."),
    ("offset1", "MEMS offset +1 µT (marginal)", Fault("offset", 1.0), True,
     "A 1 µT offset is about the size of the residual noise, so it is usually missed. This is the detection limit."),
    ("nvoffset", "NV offset +3 µT (which sensor?)", Fault("offset", 3.0, "nv"), True,
     "The NV sensor is the faulty one. The monitor raises the same alarm as for a MEMS fault: it sees disagreement "
     "but cannot tell which sensor is wrong."),
    ("drift", "MEMS slow drift 0.05 µT/s", Fault("drift", 0.05), True,
     "A slow ramp on the MEMS x axis. The alarm only comes after the drift has grown past the noise, many seconds "
     "after it began."),
    ("gain5", "MEMS gain error 5 %", Fault("gain", 0.05), True,
     "A 5 % scale error only matters when the field is large, so detection is partial and slow."),
    ("stuck", "MEMS stuck at last value", Fault("stuck"), True,
     "The MEMS output freezes. It looks healthy until the real field moves away from the frozen value."),
    ("noise5", "MEMS noise x5", Fault("noise", 5.0), True,
     "The MEMS becomes five times noisier. The statistic is spiky and the alarm comes quickly."),
    ("spike", "MEMS spikes 10 µT (intermittent)", Fault("spike", 10.0), True,
     "Occasional single-sample spikes. The persistence rule (3 of 5 samples) filters most of them, "
     "so many are not reported. That is the price of avoiding false alarms."),
    ("dropout", "MEMS reads zero", Fault("dropout"), True,
     "The MEMS output drops to zero. A gross fault, caught almost immediately."),
    ("common", "Same offset +5 µT on both sensors", Fault("common_offset", 5.0), True,
     "Both outputs shift by the same amount (a common-cause failure). The difference between them does not change, "
     "so the monitor is blind. This needs a different safety measure."),
]


def _series(a: np.ndarray) -> list:
    return np.round(a.T, 2).tolist()          # three lists, one per axis


def build_data(runs: int = 300, seed: int = 7) -> dict:
    alphas = np.logspace(-5, -0.5, 14)
    scen_out, metrics, roc = [], {}, {}
    for idx, (sid, label, fault, rich, note) in enumerate(SCENARIOS):
        d = simulate(fault, runs, seed + idx, rich_calibration=rich)
        cal = calibrate(d)
        s_cal = monitor_statistic(d["nv"], cal)
        s_raw = monitor_statistic(d["nv"], d["mems_raw"], residual_variance(d["nv"], cal))
        ev = evaluate(s_cal)
        # Which of the simulated runs is drawn. Normally the first. For the false-alarm scenario the
        # first run that actually raised an alarm, and the page says so (it is an illustration).
        shown = 0
        shown_note = f"The run drawn is run 1 of {runs}."
        if sid == "poor_cal":
            hits = np.where(alarm_state(s_cal).any(axis=1))[0]
            if len(hits):
                shown = int(hits[0])
                shown_note = (f"The run drawn is run {shown + 1} of {runs}, chosen as the first one in which the "
                              f"monitor raised a false alarm (an illustration, not a typical run).")
        metrics[sid] = {"p_alarm": round(ev["p_alarm_after_onset"], 3),
                        "latency_s": None if ev["median_latency_s"] is None else round(ev["median_latency_s"], 1),
                        "fa_before": round(ev["false_alarm_run_fraction"], 3)}
        roc[sid] = {"alpha": alphas.tolist(),
                    "fa_per_hour": [false_alarm_rate_per_hour(float(a)) for a in alphas],
                    "p_alarm": [evaluate(s_cal, float(a))["p_alarm_after_onset"] for a in alphas]}
        scen_out.append({
            "id": sid, "label": label, "note": note, "has_fault": fault is not None,
            "shown_run": shown, "shown_note": shown_note,
            "truth": _series(d["truth"]), "nv": _series(d["nv"][shown]),
            "mems_cal": _series(cal[shown]), "mems_raw": _series(d["mems_raw"][shown]),
            "s_cal": np.round(s_cal[shown], 2).tolist(), "s_raw": np.round(s_raw[shown], 2).tolist(),
            "alarm_cal": alarm_state(s_cal[shown:shown + 1])[0].astype(int).tolist(),
            "alarm_raw": alarm_state(s_raw[shown:shown + 1])[0].astype(int).tolist(),
        })

    # Larger fault-free runs: observed vs nominal false alarm rate, and the error budget.
    big = simulate(None, 2000, 99, rich_calibration=True)
    big_cal = calibrate(big)
    s_big = monitor_statistic(big["nv"], big_cal)
    poor = simulate(None, 1000, 98, rich_calibration=False)
    s_poor = monitor_statistic(poor["nv"], calibrate(poor))
    budget = error_budget(Params(), big_cal[0])
    budget["MEMS before calibration"] = float(np.sqrt(np.mean(np.sum((big["mems_raw"][0] - big["truth"]) ** 2, axis=-1))))

    return {
        "meta": {"fs": FS_HZ, "n": N, "t": np.round(T, 2).tolist(), "onset_s": ONSET_S,
                 "cal_end_s": CAL_SAMPLES / FS_HZ, "alpha": ALPHA, "m": M_OF_N, "n_win": N_WIN,
                 "threshold": round(threshold(ALPHA), 2), "runs": runs,
                 "nominal_fa_per_hour": round(false_alarm_rate_per_hour(ALPHA), 2),
                 "observed_fa_per_hour": round(observed_false_alarms_per_hour(s_big), 2),
                 "observed_fa_per_hour_poor_cal": round(observed_false_alarms_per_hour(s_poor), 1),
                 "assumptions": {"NV noise (per axis)": "1.0 µT", "MEMS noise (per axis)": "0.4 µT",
                                 "MEMS hard-iron offset": "|(9, -6, 4)| = 11.5 µT",
                                 "MEMS soft-iron distortion": "a few percent", "sample rate": "10 Hz",
                                 "run length": "120 s, fault at 60 s"}},
        "scenarios": scen_out, "metrics": metrics, "roc": roc,
        "budget": {k: round(v, 2) for k, v in budget.items()},
    }


def render(data: dict) -> str:
    return HTML.replace("__DATA__", json.dumps(data, separators=(",", ":")))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/dashboard.html")
    ap.add_argument("--runs", type=int, default=300)
    args = ap.parse_args()
    data = build_data(args.runs)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render(data), encoding="utf-8")
    m = data["meta"]
    print(f"wrote {out} ({out.stat().st_size / 1e6:.2f} MB)")
    print(f"false alarms per hour, fault-free: nominal {m['nominal_fa_per_hour']}, observed {m['observed_fa_per_hour']}, "
          f"poor calibration {m['observed_fa_per_hour_poor_cal']}")
    for s in data["scenarios"]:
        k = data["metrics"][s["id"]]
        print(f"{s['label']:40s} alarm after onset {k['p_alarm']*100:5.1f} %  median latency {k['latency_s']} s")


HTML = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>NV vs MEMS Benchmark</title>
<style>
:root{--bg:#f6f7f9;--fg:#1b1f23;--muted:#56616c;--card:#ffffff;--line:#d5dbe1;--accent:#0b5cad;--warn:#8a5a00;--warnbg:#fff4d6}
@media (prefers-color-scheme: dark){:root{--bg:#14181d;--fg:#e8ecef;--muted:#9aa6b2;--card:#1c2229;--line:#2f3943;--accent:#6fb1ff;--warn:#ffd37a;--warnbg:#3a3014}}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
.wrap{max-width:1180px;margin:0 auto;padding:20px 16px 40px}
h1{font-size:1.45rem;margin:0 0 4px}
h2{font-size:1rem;margin:0 0 2px}
.sub{color:var(--muted);margin:0 0 12px}
.badge{display:inline-block;background:var(--warnbg);color:var(--warn);border:1px solid var(--warn);border-radius:999px;padding:2px 10px;font-size:.8rem;font-weight:600;margin-left:8px;vertical-align:middle}
.controls{display:flex;flex-wrap:wrap;gap:14px;margin:12px 0;padding:12px;background:var(--card);border:1px solid var(--line);border-radius:10px}
label{display:flex;flex-direction:column;font-size:.8rem;color:var(--muted);gap:3px}
select{font:inherit;color:var(--fg);background:var(--bg);border:1px solid var(--line);border-radius:6px;padding:6px 8px;min-width:210px}
.info{background:var(--card);border:1px solid var(--line);border-left:4px solid var(--accent);border-radius:8px;padding:10px 14px;margin-bottom:14px}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:14px}
@media (max-width:860px){.grid{grid-template-columns:1fr}}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px}
.card p{margin:2px 0 8px;color:var(--muted);font-size:.85rem}
canvas{width:100%;height:270px;display:block}
table{border-collapse:collapse;width:100%;font-size:.88rem}
th,td{text-align:left;padding:6px 8px;border-bottom:1px solid var(--line)}
th{color:var(--muted);font-weight:600}
tr.sel td{background:color-mix(in srgb,var(--accent) 14%,transparent)}
tbody tr{cursor:pointer}
.v-caught{color:#1a7f37}.v-partly{color:var(--warn)}.v-missed{color:#c62f3b}.v-quiet{color:#1a7f37}
@media (prefers-color-scheme: dark){.v-caught,.v-quiet{color:#56d364}.v-missed{color:#ff7b86}}
ul{margin:6px 0 0 18px;padding:0}
.full{grid-column:1/-1}
.small{font-size:.82rem;color:var(--muted)}
</style>
</head>
<body>
<div class="wrap">
<h1>NV vs MEMS magnetometer: error benchmark and fault monitor <span class="badge">SIMULATED, no hardware</span></h1>
<p class="sub">How each sensor's errors are generated, how faults are injected, how a cross-check monitor catches them (and when it raises false alarms), and how calibration helps. Every number comes from a simulation with assumed parameters.</p>
<noscript><p class="info">This page needs JavaScript to draw its charts. The data is embedded in the page.</p></noscript>

<div class="controls">
<label>Scenario<select id="scn"></select></label>
<label>Axis shown<select id="axis"><option value="0">x</option><option value="1">y</option><option value="2">z</option></select></label>
<label>MEMS view<select id="view"><option value="cal">Calibrated against the NV sensor</option><option value="raw">Raw, uncalibrated</option></select></label>
</div>
<div class="info" id="info"></div>

<div class="grid">
<div class="card full"><h2>1. What the two sensors report</h2><p>Same field, two sensors. The grey band is the calibration phase (sensor rotated through many orientations); the orange band is the fault, if any.</p><canvas id="c1" role="img" aria-label="Sensor readings over time"></canvas></div>
<div class="card full"><h2>2. What the monitor sees</h2><p>The monitor compares the two sensors. Its statistic should stay below the threshold when all is well. Red bands mark where the alarm is raised (3 of the last 5 samples above the threshold).</p><canvas id="c2" role="img" aria-label="Monitor statistic over time"></canvas></div>
<div class="card"><h2>3. How the errors are generated</h2><p>Typical size of each error source, as an RMS vector error in µT. Calibration removes most of the MEMS systematic errors.</p><canvas id="c3" role="img" aria-label="Error budget bars"></canvas></div>
<div class="card"><h2>4. Catching faults versus false alarms</h2><p>Lowering the threshold catches more faults but raises more false alarms. The dot is the setting used above.</p><canvas id="c4" role="img" aria-label="Detection versus false alarm trade-off"></canvas></div>
<div class="card full"><h2>5. All scenarios</h2><p>Each row is 300 simulated runs. Click a row to show it above.</p>
<table><thead><tr><th>Scenario</th><th>Alarm after fault starts</th><th>Median time to alarm</th><th>Result</th></tr></thead><tbody id="tbl"></tbody></table></div>
<div class="card full"><h2>What this shows, and what it does not</h2>
<ul id="notes"></ul>
<p class="small" id="assump"></p></div>
</div>
</div>
<script id="data" type="application/json">__DATA__</script>
<script>
"use strict";
const D = JSON.parse(document.getElementById("data").textContent);
const $ = id => document.getElementById(id);
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = {truth: "#8791a0", nv: "#0072B2", mems: "#D55E00", raw: "#CC79A7", thr: "#B8860B", alarm: "#D55E00"};
const fmt = (v, d) => (v === null || v === undefined) ? "n/a" : v.toFixed(d);

function setup(cv) {
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = cv.clientHeight;
  cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr);
  const g = cv.getContext("2d"); g.setTransform(dpr, 0, 0, dpr, 0, 0);
  g.clearRect(0, 0, w, h); g.font = "12px system-ui,sans-serif";
  return {g, w, h};
}
function niceStep(raw) { const p = Math.pow(10, Math.floor(Math.log10(raw))), f = raw / p; return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10) * p; }
function ticksLinear(lo, hi, n) { const st = niceStep((hi - lo) / n), out = []; for (let v = Math.ceil(lo / st) * st; v <= hi + 1e-9; v += st) out.push(+v.toPrecision(10)); return out; }
function ticksLog(lo, hi) { const out = []; for (let e = Math.ceil(lo); e <= Math.floor(hi); e++) out.push(e); return out; }

function lineChart(cv, o) {
  const {g, w, h} = setup(cv), mg = {l: 56, r: 14, t: 14, b: 40}, pw = w - mg.l - mg.r, ph = h - mg.t - mg.b;
  const tx = o.xlog ? Math.log10 : v => v, ty = o.ylog ? Math.log10 : v => v;
  const xs = o.x.map(tx).filter(isFinite);
  let x0 = o.xmin != null ? tx(o.xmin) : Math.min(...xs), x1 = o.xmax != null ? tx(o.xmax) : Math.max(...xs);
  const ys = [];
  o.series.forEach(s => s.y.forEach(v => { const t = ty(v); if (isFinite(t)) ys.push(t); }));
  (o.hlines || []).forEach(l => ys.push(ty(l.y)));
  let y0 = o.ymin != null ? ty(o.ymin) : Math.min(...ys), y1 = o.ymax != null ? ty(o.ymax) : Math.max(...ys);
  if (!o.ylog) { const pad = (y1 - y0) * 0.06 || 1; if (o.ymin == null) y0 -= pad; if (o.ymax == null) y1 += pad; }
  const X = v => mg.l + (tx(v) - x0) / (x1 - x0) * pw, Y = v => mg.t + ph - (ty(v) - y0) / (y1 - y0) * ph;
  const fg = css("--fg"), mu = css("--muted"), ln = css("--line");
  g.save(); g.beginPath(); g.rect(mg.l, mg.t, pw, ph); g.clip();
  (o.shades || []).forEach(s => { g.fillStyle = s.c; g.fillRect(X(s.x0), mg.t, Math.max(3, X(s.x1) - X(s.x0)), ph); });
  g.restore();
  g.strokeStyle = ln; g.fillStyle = mu; g.lineWidth = 1; g.textAlign = "right";
  const yt = o.ylog ? ticksLog(y0, y1) : ticksLinear(y0, y1, 5);
  yt.forEach(t => { const yy = o.ylog ? mg.t + ph - (t - y0) / (y1 - y0) * ph : Y(t);
    g.beginPath(); g.moveTo(mg.l, yy); g.lineTo(mg.l + pw, yy); g.stroke();
    g.fillText(o.ylog ? "1e" + t : String(t), mg.l - 6, yy + 4); });
  g.textAlign = "center";
  const xt = o.xlog ? ticksLog(x0, x1) : ticksLinear(x0, x1, 8);
  xt.forEach(t => { const xx = o.xlog ? mg.l + (t - x0) / (x1 - x0) * pw : X(t);
    g.beginPath(); g.moveTo(xx, mg.t + ph); g.lineTo(xx, mg.t + ph + 4); g.stroke();
    g.fillText(o.xlog ? "1e" + t : String(t), xx, mg.t + ph + 16); });
  g.strokeStyle = mu; g.strokeRect(mg.l, mg.t, pw, ph);
  g.fillStyle = mu; g.textAlign = "center"; g.fillText(o.xlabel, mg.l + pw / 2, h - 5);
  g.save(); g.translate(13, mg.t + ph / 2); g.rotate(-Math.PI / 2); g.fillText(o.ylabel, 0, 0); g.restore();
  g.save(); g.beginPath(); g.rect(mg.l, mg.t, pw, ph); g.clip();
  (o.hlines || []).forEach(l => { g.strokeStyle = l.c; g.setLineDash([6, 4]); g.lineWidth = 1.5; g.beginPath(); g.moveTo(mg.l, Y(l.y)); g.lineTo(mg.l + pw, Y(l.y)); g.stroke(); g.setLineDash([]); });
  o.series.forEach(s => { g.strokeStyle = s.c; g.lineWidth = s.w || 1.5; g.beginPath(); let pen = false;
    for (let i = 0; i < o.x.length; i++) { const yv = ty(s.y[i]); if (!isFinite(yv) || !isFinite(tx(o.x[i]))) { pen = false; continue; }
      const xx = X(o.x[i]), yy = Y(s.y[i]); if (pen) g.lineTo(xx, yy); else { g.moveTo(xx, yy); pen = true; } }
    g.stroke(); });
  (o.dots || []).forEach(d => { g.fillStyle = d.c; g.beginPath(); g.arc(X(d.x), Y(d.y), d.r || 5, 0, 7); g.fill(); });
  g.restore();
  let ly = mg.t + 14; g.textAlign = "left"; g.font = "12px system-ui,sans-serif";
  const leg = (o.series.filter(s => s.name).map(s => ({c: s.c, name: s.name}))).concat((o.hlines || []).filter(l => l.name).map(l => ({c: l.c, name: l.name, dash: true})))
    .concat((o.shades || []).filter(s => s.name).map(s => ({c: s.cl || s.c, name: s.name})));
  if (leg.length) { const tw = Math.max(...leg.map(l => g.measureText(l.name).width));
    g.fillStyle = css("--card"); g.globalAlpha = 0.85; g.fillRect(mg.l + 3, mg.t + 3, tw + 38, leg.length * 16 + 6); g.globalAlpha = 1; }
  leg.forEach(l => { g.strokeStyle = l.c; g.lineWidth = 3; g.beginPath(); g.moveTo(mg.l + 8, ly - 4); g.lineTo(mg.l + 26, ly - 4); g.stroke();
    g.fillStyle = fg; g.fillText(l.name, mg.l + 32, ly); ly += 16; });
}

function bars(cv, items) {
  const {g, w, h} = setup(cv), fg = css("--fg"), mu = css("--muted"), lw = 190, rm = 54;
  const mx = Math.max(...items.map(i => i.v)) * 1.05, bh = Math.min(26, (h - 20) / items.length - 8);
  items.forEach((it, k) => { const y = 10 + k * (bh + 9), bw = (w - lw - rm) * it.v / mx;
    g.fillStyle = fg; g.textAlign = "right"; g.fillText(it.name, lw - 8, y + bh * 0.7);
    g.fillStyle = it.c; g.fillRect(lw, y, Math.max(1, bw), bh);
    g.fillStyle = mu; g.textAlign = "left"; g.fillText(it.v.toFixed(2) + " µT", lw + bw + 6, y + bh * 0.7); });
}

function alarmShades(a) { const out = []; let st = null;
  for (let i = 0; i <= a.length; i++) { const on = i < a.length && a[i] === 1;
    if (on && st === null) st = i; if (!on && st !== null) { out.push({x0: D.meta.t[st], x1: D.meta.t[Math.min(i, a.length - 1)], c: "rgba(213,94,0,0.22)"}); st = null; } }
  return out; }

function render() {
  const sc = D.scenarios.find(s => s.id === $("scn").value), ax = +$("axis").value, raw = $("view").value === "raw";
  const k = D.metrics[sc.id], base = D.metrics.ok, t = D.meta.t, m = D.meta;
  const memsArr = raw ? sc.mems_raw[ax] : sc.mems_cal[ax];
  const shades1 = [{x0: 0, x1: m.cal_end_s, c: "rgba(135,145,160,0.22)", name: "calibration phase", cl: "#8791a0"}];
  if (sc.has_fault) shades1.push({x0: m.onset_s, x1: t[t.length - 1], c: "rgba(213,94,0,0.10)", name: "fault injected", cl: "#D55E00"});
  lineChart($("c1"), {x: t, xlabel: "time (s)", ylabel: "field " + "xyz"[ax] + " (µT)",
    series: [{y: sc.truth[ax], c: COL.truth, w: 2, name: "true field"}, {y: sc.nv[ax], c: COL.nv, name: "NV sensor"},
             {y: memsArr, c: raw ? COL.raw : COL.mems, name: raw ? "MEMS raw" : "MEMS calibrated"}], shades: shades1});
  const sArr = (raw ? sc.s_raw : sc.s_cal).map(v => Math.max(v, 0.05));
  const al = raw ? sc.alarm_raw : sc.alarm_cal;
  lineChart($("c2"), {x: t, xlabel: "time (s)", ylabel: "monitor statistic (log)", ylog: true, ymin: 0.1,
    series: [{y: sArr, c: COL.nv, w: 1.2, name: "difference between sensors (normalised)"}],
    hlines: [{y: m.threshold, c: COL.thr, name: "threshold (1 % per sample)"}],
    shades: alarmShades(al).concat(sc.has_fault ? [{x0: m.onset_s, x1: t[t.length - 1], c: "rgba(213,94,0,0.07)"}] : [])});
  const B = D.budget;
  bars($("c3"), [{name: "MEMS hard-iron offset", v: B["MEMS hard-iron offset"], c: COL.mems}, {name: "MEMS soft-iron distortion", v: B["MEMS soft-iron distortion"], c: COL.mems},
    {name: "MEMS drift (normal)", v: B["MEMS drift"], c: COL.mems}, {name: "MEMS noise", v: B["MEMS noise"], c: COL.mems},
    {name: "MEMS total before calibration", v: B["MEMS before calibration"], c: COL.raw}, {name: "MEMS after calibration", v: B["MEMS after calibration"], c: "#009E73"},
    {name: "NV noise (reference)", v: B["NV noise"], c: COL.nv}]);
  const r = D.roc[sc.id], opIdx = r.alpha.reduce((b, a, i) => Math.abs(Math.log(a / m.alpha)) < Math.abs(Math.log(r.alpha[b] / m.alpha)) ? i : b, 0);
  lineChart($("c4"), {x: r.fa_per_hour, xlog: true, xmin: 1e-4, xlabel: "false alarms per hour (nominal)", ylabel: sc.has_fault ? "chance of alarm after fault" : "chance of alarm in window",
    ymin: 0, ymax: 1.05, series: [{y: r.p_alarm, c: COL.nv, w: 2}], dots: [{x: r.fa_per_hour[opIdx], y: r.p_alarm[opIdx], c: COL.alarm, r: 6}]});
  const lat = latencyOk(sc) ? "median time to first alarm " + k.latency_s + " s" : "too few alarms to give a meaningful delay";
  $("info").innerHTML = "<strong>" + sc.label + ".</strong> " + sc.note + "<br><span class='small'>" + (sc.has_fault
    ? "In " + m.runs + " runs an alarm followed the fault in " + (k.p_alarm * 100).toFixed(1) + " % (" + lat + "). With no fault, the same window alarms in " + (base.p_alarm * 100).toFixed(1) + " % of runs."
    : "In " + m.runs + " runs without any fault, " + (k.p_alarm * 100).toFixed(1) + " % raised an alarm in the second half.") +
    " " + sc.shown_note + (raw ? " <strong>Raw view:</strong> the percentages above are for the calibrated setup. Here the raw MEMS is judged against the calibrated noise level, so the alarm is on almost all the time: the sensors only agree after calibration." : "") + "</span>";
  document.querySelectorAll("#tbl tr").forEach(tr => tr.classList.toggle("sel", tr.dataset.id === sc.id));
}

function latencyOk(s) { const k = D.metrics[s.id]; return s.has_fault && k.p_alarm >= 0.2 && k.latency_s !== null; }

function verdict(s) { const k = D.metrics[s.id];
  if (!s.has_fault) return k.p_alarm < 0.05 ? ["quiet: no false alarms", "v-quiet"] : ["false alarms", "v-missed"];
  return k.p_alarm >= 0.95 ? ["caught", "v-caught"] : k.p_alarm >= 0.2 ? ["partly caught", "v-partly"] : ["missed", "v-missed"]; }

function init() {
  D.scenarios.forEach(s => { const o = document.createElement("option"); o.value = s.id; o.textContent = s.label; $("scn").appendChild(o); });
  D.scenarios.forEach(s => { const k = D.metrics[s.id], v = verdict(s), tr = document.createElement("tr"); tr.dataset.id = s.id;
    tr.innerHTML = "<td>" + s.label + "</td><td>" + (k.p_alarm * 100).toFixed(1) + " %</td><td>" + (latencyOk(s) ? k.latency_s + " s" : "n/a") + "</td><td class='" + v[1] + "'>" + v[0] + "</td>";
    tr.addEventListener("click", () => { $("scn").value = s.id; render(); }); $("tbl").appendChild(tr); });
  const m = D.meta;
  [["The monitor only compares two sensors. A fault that hits both the same way (last scenario) is invisible to it, and it cannot say which sensor is wrong, so a third check or a safe-state rule is needed.",
    "Nominal false alarm rate is " + m.nominal_fa_per_hour + " per hour for ideal white noise. In fault-free simulation it was " + m.observed_fa_per_hour + " per hour, because calibration and noise estimates are not perfect. With a poor calibration motion it was " + m.observed_fa_per_hour_poor_cal + " per hour.",
    "Small faults (a 1 µT offset, a 2 % gain error, the first seconds of a slow drift) are below what the noise allows the monitor to see. Detecting them sooner means accepting more false alarms (chart 4).",
    "The NV sensor is treated as the reference with no systematic error. Its noise (1 µT) is an assumption informed by the field-fitting study in this repository. Nothing here comes from hardware, and none of it is validated for safety or medical use."]
  ].forEach(list => list.forEach(t => { const li = document.createElement("li"); li.textContent = t; $("notes").appendChild(li); }));
  $("assump").textContent = "Simulation settings: " + Object.entries(m.assumptions).map(e => e[0] + " " + e[1]).join("; ") + ". Alarm rule: " + m.m + " of the last " + m.n_win + " samples above the threshold.";
  const q = new URLSearchParams(window.location.search);   // optional: ?scenario=offset3&axis=0&view=cal
  if (D.scenarios.some(s => s.id === q.get("scenario"))) $("scn").value = q.get("scenario");
  if (["0", "1", "2"].includes(q.get("axis"))) $("axis").value = q.get("axis");
  if (["cal", "raw"].includes(q.get("view"))) $("view").value = q.get("view");
  ["scn", "axis", "view"].forEach(id => $(id).addEventListener("change", render));
  window.addEventListener("resize", render);
  window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", render);
  render();
}
init();
</script>
</body>
</html>
"""


if __name__ == "__main__":
    main()
