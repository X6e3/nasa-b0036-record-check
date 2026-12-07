#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Can Koç
"""Model-free consistency checks on the NASA PCoE battery file B0036.mat.

Reads B0036.mat and, for comparison, B0033.mat, B0034.mat (same test run) and
B0005.mat (2 A reference from an earlier campaign). Uses only numpy and scipy.
Writes a JSON summary, per-discharge CSV tables and an SVG figure.

Indices printed by this script are MATLAB-style and 1-based:
  cycle_index   = k in B0036.cycle(k)
  discharge_no  = n-th record with type 'discharge'

Usage:
  python3 check_b0036.py --b0036 B0036.mat --b0033 B0033.mat --b0034 B0034.mat \
      --b0005 B0005.mat --out results/
Exit status 0 if every check passes, 1 otherwise.
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import math
import os
import sys

import numpy as np
import scipy.io as sio

# SHA-256 of the files used for the note (as unpacked from the PCoE archives).
REF_SHA256 = {
    "B0036": "40511cccf0262d61b8345fdfe6c4e0a67ccc42e7f5e869ec32c7f33619e7dc15",
    "B0033": "3f6b44d7e123b9e9e4a26c3651acd0b9f38ca4d21aac3930bd9197ccf8b04426",
    "B0034": "d8cd5faff49f0d5672736327c5cd16913e0a0f08fb2817f672f52a67184cb885",
    "B0005": "0eae4585baf3f200c09fe24c5ab884f1889679fc75206ca1aa19da704104f0b0",
}

_trapz = getattr(np, "trapezoid", None) or np.trapz
I_ON = 0.5  # A; a sample counts as "load on" when |Current_measured| exceeds this


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def datevec(v):
    v = [float(x) for x in np.atleast_1d(v)]
    sec = v[5]
    whole = int(math.floor(sec))
    return dt.datetime(int(v[0]), int(v[1]), int(v[2]), int(v[3]), int(v[4]), whole,
                       int(round((sec - whole) * 1e6)) % 1000000)


def arr(d, name):
    return np.asarray(getattr(d, name), dtype=float).ravel()


def load(path, name):
    m = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    return list(np.atleast_1d(m[name].cycle))


def rewarm(t, T, V):
    """Charge records: temperature rise during the constant-current phase.

    The CC phase ends when Voltage_measured first reaches 4.195 V. Within [0, t_cc] take the
    lowest temperature and report the highest temperature after it, minus that minimum.
    """
    ok = np.isfinite(t) & np.isfinite(T) & np.isfinite(V)
    t, T, V = t[ok], T[ok], V[ok]
    hit = np.where(V >= 4.195)[0]
    if hit.size == 0:
        return float("nan")
    cc = np.where(t <= t[hit[0]])[0]
    m = cc[int(np.argmin(T[cc]))]
    return float(np.max(T[m:cc[-1] + 1]) - T[m])


def summarize(cycles):
    """Per-record summaries for discharge and charge records."""
    dis, chg = [], []
    n_dis = n_chg = 0
    prev_type = None
    for k, c in enumerate(cycles, start=1):
        typ = str(c.type)
        before, prev_type = prev_type, typ
        if typ not in ("discharge", "charge"):
            continue
        d = c.data
        t = arr(d, "Time")
        V = arr(d, "Voltage_measured")
        I = arr(d, "Current_measured")
        T = arr(d, "Temperature_measured")
        start = datevec(c.time)
        nan_count = int(sum(np.isnan(x).sum() for x in (t, V, I, T)))
        row = {
            "cycle_index": k,
            "start": start.isoformat(timespec="seconds"),
            "_start": start,
            "ambient_c": float(c.ambient_temperature),
            "n_samples": int(t.size),
            "nan_count": nan_count,
        }
        if typ == "discharge":
            n_dis += 1
            on = np.where(np.abs(I) > I_ON)[0]
            cap = np.atleast_1d(getattr(d, "Capacity", np.nan)).astype(float)
            row.update({
                "discharge_no": n_dis,
                "duration_s": float(t[-1] - t[0]),
                "T0_c": float(T[0]),
                "Tmax_c": float(np.nanmax(T)),
                "dT_c": float(np.nanmax(T) - T[0]),
                "Vmax_v": float(np.nanmax(V)),
                "V_first_v": float(V[0]),
                "I_first_a": float(I[0]),
                "Vmin_v": float(np.nanmin(V)),
                "capacity_ah": float(cap[0]) if cap.size else float("nan"),
                "integrated_ah": float(_trapz(np.clip(-I, 0, None), t) / 3600.0),
                "dT_end_c": float(T[-1] - T[0]),
            })
            if on.size >= 2:
                a, b = on[0], on[-1]
                Ton = T[a:b + 1]
                p = a + int(np.nanargmax(Ton))
                if a >= 1:
                    dI = abs(I[a]) - abs(I[a - 1])
                    row["dV_on_v"] = float(V[a - 1] - V[a])
                    row["R_on_ohm"] = float((V[a - 1] - V[a]) / dI) if dI > 0 else float("nan")
                row.update({
                    "t_peak_s": float(t[int(np.nanargmax(T))]),
                    "t_cut_s": float(t[b]),
                    "load_on_s": float(t[b] - t[a]),
                    "peak_fraction": float((t[p] - t[a]) / (t[b] - t[a])),
                    "drop_before_cutoff_c": float(T[p] - T[b]),
                    "samples_before_cut": int(b - p),
                })
            dis.append(row)
        else:
            n_chg += 1
            row.update({
                "charge_no": n_chg,
                "after_discharge_no": n_dis,
                "previous_type": before,
                "nan_other": int(sum(np.isnan(arr(d, f)).sum() for f in ("Time", "Voltage_charge", "Current_charge"))),
                "rewarm_c": rewarm(t, T, V),
                "duration_s": float(np.nanmax(t) - np.nanmin(t)),
                "nan_V": int(np.isnan(V).sum()), "nan_I": int(np.isnan(I).sum()), "nan_T": int(np.isnan(T).sum()),
                "nan_positions": [int(i) + 1 for i in np.where(np.isnan(V) | np.isnan(I) | np.isnan(T))[0]],
                "last_t": float(np.nanmax(t)),
                "Vmax_v": float(np.nanmax(V)) if np.isfinite(V).any() else float("nan"),
            })
            chg.append(row)
    return dis, chg


def check(results, name, ok, detail):
    results.append({"check": name, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)


# ---------------------------------------------------------------- figure (SVG)
OKABE = {"B0036": "#0072B2", "B0033": "#E69F00", "B0034": "#009E73", "B0005": "#7f7f7f"}
MARK = {"B0036": "circle", "B0033": "square", "B0034": "triangle", "B0005": "diamond"}
LABEL = {"B0036": "B0036 (2 A)", "B0033": "B0033 (4 A)", "B0034": "B0034 (4 A)",
         "B0005": "B0005 (2 A, 2008 run)"}


def marker(kind, x, y, color, r=2.6, fill=None):
    fill = color if fill is None else fill
    if kind == "circle":
        return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{fill}" stroke="{color}" stroke-width="0.8"/>'
    if kind == "square":
        return (f'<rect x="{x - r:.1f}" y="{y - r:.1f}" width="{2 * r}" height="{2 * r}" '
                f'fill="{fill}" stroke="{color}" stroke-width="0.8"/>')
    if kind == "triangle":
        return (f'<polygon points="{x:.1f},{y - r * 1.2:.1f} {x - r * 1.1:.1f},{y + r * 0.8:.1f} '
                f'{x + r * 1.1:.1f},{y + r * 0.8:.1f}" fill="{fill}" stroke="{color}" stroke-width="0.8"/>')
    return (f'<polygon points="{x:.1f},{y - r * 1.3:.1f} {x + r * 1.1:.1f},{y:.1f} {x:.1f},{y + r * 1.3:.1f} '
            f'{x - r * 1.1:.1f},{y:.1f}" fill="{fill}" stroke="{color}" stroke-width="0.8"/>')


class Panel:
    def __init__(self, x0, y0, w, h, xr, yr, title, xlabel, ylabel, xticks, yticks):
        self.x0, self.y0, self.w, self.h, self.xr, self.yr = x0, y0, w, h, xr, yr
        self.out = []
        ink, mute = "#222", "#666"
        self.out.append(f'<text x="{x0}" y="{y0 - 10}" font-size="12" font-weight="bold" fill="{ink}">{title}</text>')
        for v in yticks:
            y = self.Y(v)
            self.out.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{x0 + w}" y2="{y:.1f}" stroke="#e3e3e3" stroke-width="0.6"/>')
            self.out.append(f'<text x="{x0 - 6}" y="{y + 3.5:.1f}" font-size="10" text-anchor="end" fill="{mute}">{v:g}</text>')
        for v in xticks:
            x = self.X(v)
            self.out.append(f'<text x="{x:.1f}" y="{y0 + h + 14}" font-size="10" text-anchor="middle" fill="{mute}">{v:g}</text>')
        self.out.append(f'<line x1="{x0}" y1="{y0 + h}" x2="{x0 + w}" y2="{y0 + h}" stroke="#999" stroke-width="0.8"/>')
        self.out.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y0 + h}" stroke="#999" stroke-width="0.8"/>')
        self.out.append(f'<text x="{x0 + w / 2}" y="{y0 + h + 30}" font-size="10.5" text-anchor="middle" fill="{ink}">{xlabel}</text>')
        self.out.append(f'<text x="{x0 - 38}" y="{y0 + h / 2}" font-size="10.5" text-anchor="middle" fill="{ink}" '
                        f'transform="rotate(-90 {x0 - 38} {y0 + h / 2})">{ylabel}</text>')

    def X(self, v):
        return self.x0 + (v - self.xr[0]) / (self.xr[1] - self.xr[0]) * self.w

    def Y(self, v):
        return self.y0 + self.h - (v - self.yr[0]) / (self.yr[1] - self.yr[0]) * self.h

    def clip(self, v, lo, hi):
        return min(max(v, lo), hi)


def figure(tables, traces, path):
    W, H = 900, 590
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
         f'font-family="Helvetica, Arial, sans-serif">', f'<rect width="{W}" height="{H}" fill="white"/>']
    LX, RX, TY, BY, PW, PH = 75, 530, 40, 315, 330, 190

    def step_line(p, y_lab):
        xs = p.X(21.5)
        p.out.append(f'<line x1="{xs:.1f}" y1="{p.y0}" x2="{xs:.1f}" y2="{p.y0 + p.h}" stroke="#222" '
                     f'stroke-width="0.8" stroke-dasharray="3,3"/>')
        p.out.append(f'<text x="{xs + 4:.1f}" y="{p.Y(y_lab):.1f}" font-size="9.5" fill="#222">21 | 22</text>')

    def dots(p, cell, key, lo, hi, rows=None):
        hollow = cell != "B0036"
        for r in (rows if rows is not None else tables[cell]):
            if key not in r:
                continue
            p.out.append(marker(MARK[cell], p.X(r["discharge_no"]), p.Y(p.clip(r[key], lo, hi)), OKABE[cell],
                                r=1.9 if hollow else 2.1, fill="white" if hollow else None))

    # (a) temperature rise per discharge
    pa = Panel(LX, TY, PW, PH, (0, 200), (0, 40), "(a) Temperature rise per discharge",
               "discharge number", "max T − T at start (°C)", [0, 50, 100, 150, 200], [0, 10, 20, 30, 40])
    for cell in ("B0005", "B0033", "B0034", "B0036"):
        dots(pa, cell, "dT_c", 0, 40)
    step_line(pa, 5.5)
    s += pa.out

    # (b) B0036 traces on both sides of the step
    pb = Panel(RX, TY, PW, PH, (0, 3300), (-1, 14), "(b) B0036 temperature during discharge",
               "time since load on (s)", "T − T at load on (°C)", [0, 1000, 2000, 3000], [0, 4, 8, 12])
    for n, col, lab, ly in ((21, "#56B4E9", "discharge 21", 2.6), (22, "#0072B2", "discharge 22", 10.4)):
        t, dT = traces[n]
        pts = " ".join(f"{pb.X(x):.1f},{pb.Y(pb.clip(y, -1, 14)):.1f}" for x, y in zip(t, dT))
        dash = ' stroke-dasharray="5,3"' if n == 21 else ""
        pb.out.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="1.8"{dash}/>')
        pb.out.append(f'<text x="{pb.X(1200):.1f}" y="{pb.Y(ly):.1f}" font-size="9.5" fill="#222">{lab}</text>')
    s += pb.out

    # (c) first-sample (rest) voltage per discharge
    pc = Panel(LX, BY, PW, PH, (0, 200), (3.6, 4.6), "(c) Voltage before load, each discharge",
               "discharge number", "first-sample V (V)", [0, 50, 100, 150, 200], [3.6, 3.8, 4.0, 4.2, 4.4, 4.6])
    for cell in ("B0033", "B0034", "B0036"):
        dots(pc, cell, "V_first_v", 3.6, 4.6)
    y42 = pc.Y(4.2)
    pc.out.append(f'<line x1="{pc.x0}" y1="{y42:.1f}" x2="{pc.x0 + pc.w}" y2="{y42:.1f}" stroke="#222" '
                  f'stroke-width="0.9" stroke-dasharray="3,3"/>')
    pc.out.append(f'<text x="{pc.X(196):.1f}" y="{pc.Y(4.25):.1f}" font-size="9" text-anchor="end" fill="#222">4.2 V</text>')
    for n in (46, 114):
        top = max(r["V_first_v"] for c in ("B0033", "B0034", "B0036") for r in tables[c] if r["discharge_no"] == n)
        pc.out.append(f'<text x="{pc.X(n) + 6:.1f}" y="{pc.Y(top) + 3:.1f}" font-size="9" fill="#222">{n}</text>')
    s += pc.out

    # (d) B0036 peak time minus B0034 peak time
    pd = Panel(RX, BY, PW, PH, (0, 200), (-500, 3000), "(d) B0036 peak time − B0034 peak time",
               "discharge number", "difference (s)", [0, 50, 100, 150, 200], [0, 1000, 2000, 3000])
    y0 = pd.Y(0)
    pd.out.append(f'<line x1="{pd.x0}" y1="{y0:.1f}" x2="{pd.x0 + pd.w}" y2="{y0:.1f}" stroke="#999" stroke-width="0.8"/>')
    dots(pd, "B0036", "lag_vs_B0034_s", -500, 3000)
    step_line(pd, 2600)
    s += pd.out

    # legend
    lx, ly = LX, H - 18
    for cell in ("B0036", "B0033", "B0034", "B0005"):
        hollow = cell != "B0036"
        s.append(marker(MARK[cell], lx, ly - 3.5, OKABE[cell], r=3, fill="white" if hollow else None))
        lab = LABEL[cell] + (" — panel (a) only" if cell == "B0005" else "")
        s.append(f'<text x="{lx + 8}" y="{ly}" font-size="10" fill="#222">{lab}</text>')
        lx += 165
    s.append("</svg>")
    with open(path, "w") as f:
        f.write("\n".join(s))


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    for c in ("b0036", "b0033", "b0034", "b0005"):
        ap.add_argument("--" + c, required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    paths = {"B0036": a.b0036, "B0033": a.b0033, "B0034": a.b0034, "B0005": a.b0005}
    res, summary = [], {"script": "check_b0036.py", "inputs": {}}

    for cell, p in paths.items():
        h = sha256(p)
        summary["inputs"][cell] = {"file": os.path.basename(p), "sha256": h}
        check(res, f"sha256 {cell}", h == REF_SHA256[cell], h)

    tables, charges, cycles = {}, {}, {}
    for cell, p in paths.items():
        cycles[cell] = load(p, cell)
        tables[cell], charges[cell] = summarize(cycles[cell])

    ops = {c: [(str(x.type), datevec(x.time)) for x in cycles[c]] for c in ("B0033", "B0034", "B0036")}
    same_ops = ops["B0033"] == ops["B0036"] and ops["B0034"] == ops["B0036"]
    same_t = all(np.array_equal(arr(cycles[c][r["cycle_index"] - 1].data, "Time"),
                                arr(cycles["B0036"][r["cycle_index"] - 1].data, "Time"))
                 for c in ("B0033", "B0034") for r in tables["B0036"])
    check(res, "sync: B0033/B0034/B0036 share every operation type and start time, and discharge time vectors",
          same_ops and same_t, f"{len(ops['B0036'])} operations; identical types/starts {same_ops}; "
                                f"identical discharge Time vectors {same_t}")

    D = tables["B0036"]
    dT = np.array([r["dT_c"] for r in D])
    n = len(D)
    check(res, "B0036 discharge count", n == 197, f"{n} discharge records")
    amb = sorted({r["ambient_c"] for r in D} | {r["ambient_c"] for r in charges["B0036"]})
    check(res, "B0036 ambient field constant", amb == [24.0], f"ambient_temperature values: {amb}")

    # 1. the step
    early, late = dT[:21], dT[21:]
    check(res, "step: discharges 1-21 vs 22-197 do not overlap",
          early.max() < late.min(),
          f"dT 1-21 in [{early.min():.2f}, {early.max():.2f}] C; dT 22-197 in [{late.min():.2f}, {late.max():.2f}] C")
    jumps = np.diff(dT)
    jmax = int(np.argmax(np.abs(jumps)))
    second = np.sort(np.abs(jumps))[-2]
    check(res, "step: largest change between consecutive discharges is 21 -> 22",
          jmax == 20, f"largest |change| {abs(jumps[jmax]):.2f} C between {jmax + 1} and {jmax + 2}; "
                      f"next largest {second:.2f} C")
    summary["step"] = {
        "early_dT_range_c": [round(float(early.min()), 2), round(float(early.max()), 2)],
        "late_dT_range_c": [round(float(late.min()), 2), round(float(late.max()), 2)],
        "change_21_to_22_c": round(float(jumps[20]), 2),
        "next_largest_change_c": round(float(second), 2),
        "end_minus_start_21_22_c": [round(D[20]["dT_end_c"], 2), round(D[21]["dT_end_c"], 2)],
        "discharge_21": {k: D[20][k] for k in ("cycle_index", "start", "dT_c")},
        "discharge_22": {k: D[21][k] for k in ("cycle_index", "start", "dT_c")},
    }

    # 2. shape: where the temperature peaks within the load-on span
    pf = np.array([r["peak_fraction"] for r in D])
    drop = np.array([r["drop_before_cutoff_c"] for r in D])
    e_pf, l_pf = pf[1:21], pf[21:]
    check(res, "shape: discharges 2-21 peak before cut-off, 22-197 at cut-off",
          e_pf.max() < 0.95 and l_pf.min() >= 0.95,
          f"peak position 2-21 in [{e_pf.min():.2f}, {e_pf.max():.2f}] of load-on time, "
          f"fall before cut-off [{drop[1:21].min():.2f}, {drop[1:21].max():.2f}] C; "
          f"22-197 in [{l_pf.min():.2f}, {l_pf.max():.2f}]; discharge 1 (partial: {D[0]['load_on_s']:.0f} s, "
          f"{D[0]['capacity_ah']:.3f} Ah, starts at {D[0]['V_first_v']:.3f} V) not used, its value {pf[0]:.3f}")
    summary["shape"] = {
        "peak_fraction_2_21": [round(float(e_pf.min()), 3), round(float(e_pf.max()), 3)],
        "fall_before_cutoff_2_21_c": [round(float(drop[1:21].min()), 2), round(float(drop[1:21].max()), 2)],
        "peak_fraction_22_197": [round(float(l_pf.min()), 3), round(float(l_pf.max()), 3)],
        "discharge_1_partial_peak_fraction": round(float(pf[0]), 3),
    }

    # 2b. charge records: re-warming during charge, and the records inside the 21 -> 22 pause
    C = charges["B0036"]
    rw_e = np.array([r["rewarm_c"] for r in C if r["after_discharge_no"] <= 21 and np.isfinite(r["rewarm_c"])])
    rw_l = np.array([r["rewarm_c"] for r in C if r["after_discharge_no"] >= 22 and np.isfinite(r["rewarm_c"])])
    # Reported, not asserted: under this definition the two groups overlap.
    n_l_low = int((rw_l <= rw_e.max()).sum())
    n_e_high = int((rw_e >= rw_l.min()).sum())
    print(f"INFO charges: CC-phase warming after discharges 1-21 in [{rw_e.min():.2f}, {rw_e.max():.2f}] C "
          f"(median {np.median(rw_e):.2f}); after 22-197 in [{rw_l.min():.2f}, {rw_l.max():.2f}] C "
          f"(median {np.median(rw_l):.2f}); overlap: {n_e_high} early >= {rw_l.min():.2f}, "
          f"{n_l_low} later <= {rw_e.max():.2f}")
    strata = {}
    for prev in ("discharge", "impedance"):
        e_ = np.array([r["rewarm_c"] for r in C if r["previous_type"] == prev and r["after_discharge_no"] <= 21])
        l_ = np.array([r["rewarm_c"] for r in C if r["previous_type"] == prev and r["after_discharge_no"] >= 22])
        strata[prev] = {"n_early": int(e_.size), "n_later": int(l_.size),
                        "early_c": [round(float(e_.min()), 3), round(float(e_.max()), 3)],
                        "later_c": [round(float(l_.min()), 3), round(float(l_.max()), 3)]}
        print(f"INFO charges whose previous record is {prev} (split chosen after seeing the pooled overlap): "
              f"after discharges 1-21 [{e_.min():.3f}, {e_.max():.3f}] C (n={e_.size}); "
              f"after 22-197 [{l_.min():.3f}, {l_.max():.3f}] C (n={l_.size})")
    between = []
    for k in range(D[20]["cycle_index"] + 1, D[21]["cycle_index"]):
        c = cycles["B0036"][k - 1]
        e = {"cycle_index": k, "type": str(c.type), "start": datevec(c.time).isoformat(timespec="seconds")}
        if str(c.type) == "charge":
            e["rewarm_c"] = round(next(r["rewarm_c"] for r in C if r["cycle_index"] == k), 2)
        between.append(e)
    summary["charges"] = {"definition": "CC phase ends when Voltage_measured first reaches 4.195 V; rise after the "
                                         "lowest temperature within the CC phase; reported, not asserted",
                          "rewarm_median_1_21_c": round(float(np.median(rw_e)), 2),
                          "rewarm_median_22_197_c": round(float(np.median(rw_l)), 2),
                          "overlap_counts": {"early_at_or_above_later_min": n_e_high,
                                             "later_at_or_below_early_max": n_l_low},
                          "rewarm_after_1_21_c": [round(float(rw_e.min()), 2), round(float(rw_e.max()), 2)],
                          "rewarm_after_22_197_c": [round(float(rw_l.min()), 2), round(float(rw_l.max()), 2)],
                          "split_by_previous_record_post_hoc": strata,
                          "records_between_21_and_22": between}
    print("     records between discharges 21 and 22: " + "; ".join(
        f"cycle({e['cycle_index']}) {e['type']} {e['start']}" + (f" rewarm {e['rewarm_c']} C" if "rewarm_c" in e else "")
        for e in between))
    k_last, k_next = between[-1]["cycle_index"], D[21]["cycle_index"]
    gap_h = (datevec(cycles["B0036"][k_next - 1].time) - datevec(cycles["B0036"][k_last - 1].time)).total_seconds() / 3600
    print(f"     impedance records have no Time vector; start of cycle({k_last}) to start of cycle({k_next}): "
          f"{gap_h:.2f} h")
    summary["charges"]["gap_last_record_to_22_h"] = round(gap_h, 2)

    # 3. siblings recorded on the same clock show no step
    for cell in ("B0033", "B0034"):
        S = tables[cell]
        dts = max(abs((S[i]["_start"] - D[i]["_start"]).total_seconds()) for i in range(n))
        sj = S[21]["dT_c"] - S[20]["dT_c"]
        check(res, f"{cell}: same start times as B0036, no step at 21 -> 22",
              len(S) == n and dts == 0 and abs(sj) < 1.0,
              f"{len(S)} discharges, max start-time difference {dts:.0f} s, dT change 21->22 {sj:+.2f} C")
        summary.setdefault("siblings", {})[cell] = {"max_start_diff_s": dts, "change_21_to_22_c": round(sj, 2),
                                                     "dT_range_c": [round(min(r["dT_c"] for r in S), 2),
                                                                    round(max(r["dT_c"] for r in S), 2)]}
    # 3b. timing against the 4 A cells on the shared clock
    lags, rtail, amp = [], [], []
    for i in range(1, n):
        t = arr(cycles["B0036"][D[i]["cycle_index"] - 1].data, "Time")
        T36 = arr(cycles["B0036"][D[i]["cycle_index"] - 1].data, "Temperature_measured")
        sib = {c: arr(cycles[c][D[i]["cycle_index"] - 1].data, "Temperature_measured") for c in ("B0033", "B0034")}
        lag = D[i]["t_peak_s"] - tables["B0034"][i]["t_peak_s"]
        D[i]["lag_vs_B0034_s"] = lag
        w = (t > max(tables["B0033"][i]["t_cut_s"], tables["B0034"][i]["t_cut_s"])) & (t <= D[i]["t_cut_s"])
        r = [float(np.corrcoef(T36[w], sib[c][w])[0, 1]) for c in ("B0033", "B0034")]
        lags.append(lag)
        rtail.append(r)
        amp.append(D[i]["dT_c"] / tables["B0034"][i]["dT_c"])
    lags, rtail = np.array(lags), np.array(rtail)
    le, ll, re_, rl = lags[:20], lags[20:], rtail[:20], rtail[20:]
    p34 = np.array([tables["B0034"][i]["t_peak_s"] for i in range(1, 21)])
    p36 = np.array([D[i]["t_peak_s"] for i in range(1, 21)])
    check(res, "timing: B0036 peak near the B0034 peak in 2-21, long after it in 22-197; tail moves with the "
               "4 A cells in 2-21, against them in 22-197",
          le.max() < ll.min() and re_.min() > 0 and rl.max() < 0,
          f"peak(B0036) - peak(B0034) 2-21 in [{le.min():.0f}, {le.max():.0f}] s (median {np.median(le):.0f}), "
          f"22-197 in [{ll.min():.0f}, {ll.max():.0f}] s; correlation with B0033/B0034 after both stop and while "
          f"B0036 is still on load: 2-21 in [{re_.min():+.3f}, {re_.max():+.3f}], 22-197 in [{rl.min():+.3f}, {rl.max():+.3f}]")
    print(f"     B0034 peak time in 2-21 spans only {p34.min():.0f}-{p34.max():.0f} s; correlation of B0036 and B0034 "
          f"peak times across 2-21: {np.corrcoef(p36, p34)[0, 1]:.2f}; |lag| <= 30 s in {(np.abs(le) <= 30).sum()} of 20; "
          f"B0036 rise / B0034 rise, median over 2-21: {np.median(amp[:20]):.3f}")
    summary["timing_vs_4A_cells"] = {
        "lag_2_21_s": [round(float(le.min()), 1), round(float(le.max()), 1)], "lag_median_2_21_s": round(float(np.median(le)), 1),
        "lag_22_197_s": [round(float(ll.min()), 1), round(float(ll.max()), 1)],
        "tail_corr_2_21": [round(float(re_.min()), 3), round(float(re_.max()), 3)],
        "tail_corr_22_197": [round(float(rl.min()), 3), round(float(rl.max()), 3)],
        "b0034_peak_2_21_s": [round(float(p34.min()), 1), round(float(p34.max()), 1)],
        "peak_time_corr_2_21": round(float(np.corrcoef(p36, p34)[0, 1]), 3),
        "rise_ratio_b0036_b0034_median_2_21": round(float(np.median(amp[:20])), 3)}

    R = tables["B0005"]
    r_dT = np.array([r["dT_c"] for r in R])
    r_pf = np.array([r["peak_fraction"] for r in R])
    r_sb = np.array([r["samples_before_cut"] for r in R])
    r_dr = np.array([r["drop_before_cutoff_c"] for r in R])
    off = r_sb > 0
    check(res, "B0005 2 A reference: every discharge rises more than B0036 discharges 1-21 and peaks at cut-off "
               "or one sample before it",
          r_dT.min() > early.max() and r_sb.max() <= 1 and r_dr.max() < 0.1,
          f"B0005 dT in [{r_dT.min():.2f}, {r_dT.max():.2f}] C over {len(R)} discharges; maximum under load at "
          f"cut-off in {int((~off).sum())} of {len(R)}; in discharges "
          f"{[R[i]['discharge_no'] for i in np.where(off)[0]]} one sample earlier, "
          f"{r_dr[off].min():.3f}-{r_dr[off].max():.3f} C above the cut-off value "
          f"(peak position {r_pf[off].min():.4f}-{r_pf[off].max():.4f} of load-on time)")
    summary["b0005_peak"] = {"at_cutoff": int((~off).sum()), "n": len(R),
                             "one_sample_before": [R[i]["discharge_no"] for i in np.where(off)[0]],
                             "drop_c": [round(float(r_dr[off].min()), 3), round(float(r_dr[off].max()), 3)]}
    summary["b0005_dT_range_c"] = [round(float(r_dT.min()), 2), round(float(r_dT.max()), 2)]

    # 4. gaps between discharges: the 21 -> 22 gap is not the longest
    gaps = [((D[i + 1]["_start"] - D[i]["_start"]).total_seconds() / 86400, i + 1, i + 2, float(jumps[i]))
            for i in range(n - 1)]
    top = sorted(gaps, reverse=True)[:5]
    rank = 1 + sum(g[0] > gaps[20][0] for g in gaps)
    others = [abs(g[3]) for g in top if g[1] != 21]
    check(res, "gaps: 21 -> 22 is not the longest pause, and no longer pause shows a step",
          rank > 1 and max(others) < 2.0,
          "; ".join(f"{g[1]}->{g[2]}: {g[0]:.2f} d, dT change {g[3]:+.2f} C" for g in top))
    summary["longest_gaps"] = [{"from": g[1], "to": g[2], "days": round(g[0], 2), "dT_change_c": round(g[3], 2)}
                               for g in top]

    # 5. charge records with NaN, and discharges starting above 4.2 V
    flags = {}
    for cell in ("B0033", "B0034", "B0036"):
        nan_ci = [r["cycle_index"] for r in charges[cell] if r["nan_count"] > 0]
        ranked = sorted(tables[cell], key=lambda r: r["V_first_v"], reverse=True)
        hiV = sorted(ranked[:2], key=lambda r: r["discharge_no"])
        rest = ranked[2]["V_first_v"]
        prev_is_nan = []
        for r in hiV:
            k = r["cycle_index"] - 1
            while k >= 1 and str(cycles[cell][k - 1].type) != "charge":
                k -= 1
            prev_is_nan.append(k in nan_ci)
        flags[cell] = {"nan_charge_cycle_index": nan_ci,
                       "two_highest_first_sample_v": [{"discharge_no": r["discharge_no"], "cycle_index": r["cycle_index"],
                                                  "Vmax_v": round(r["Vmax_v"], 3),
                                                  "capacity_ah": round(r["capacity_ah"], 3),
                                                  "duration_s": round(r["duration_s"], 1)} for r in hiV],
                       "previous_charge_has_nan": prev_is_nan}
        first_is_max = all(r["Vmax_v"] - r["V_first_v"] < 1e-3 and abs(r["I_first_a"]) < 0.05 for r in hiV)
        cd = sorted(charges[cell], key=lambda r: r["duration_s"])
        nan_rows = [r for r in charges[cell] if r["nan_count"] > 0]
        shortest_two = sorted(r["cycle_index"] for r in cd[:2]) == sorted(nan_ci)
        one_each = all(r["nan_V"] == 1 and r["nan_I"] == 1 and r["nan_T"] == 1 and r["nan_other"] == 0
                       for r in nan_rows)
        flags[cell]["nan_charges"] = [{"cycle_index": r["cycle_index"], "duration_s": round(r["duration_s"], 1),
                                       "n_samples": r["n_samples"], "nan_positions": r["nan_positions"]}
                                      for r in nan_rows]
        flags[cell]["other_charge_duration_range_s"] = [round(cd[2]["duration_s"], 1), round(cd[-1]["duration_s"], 1)]
        flags[cell]["highest_other_first_sample_v"] = round(rest, 3)
        check(res, f"{cell}: the two highest voltages before load are discharges 46 and 114, each right after a charge with NaN",
              [r["discharge_no"] for r in hiV] == [46, 114] and all(prev_is_nan) and first_is_max,
              f"first sample V: {[(r['discharge_no'], round(r['V_first_v'], 3)) for r in hiV]}, next highest {rest:.3f} V "
              f"(first sample within 1 mV of the record max, "
              f"near-zero current: {first_is_max}); charge records with NaN at cycle index {nan_ci}")
        check(res, f"{cell}: the two charges with NaN are the two shortest; one NaN in each measured channel, none in "
                   f"Time or the charger-side channels",
              shortest_two and one_each,
              "; ".join(f"cycle({r['cycle_index']}) {r['duration_s']:.0f} s, NaN at sample {r['nan_positions']} of "
                        f"{r['n_samples']}" for r in nan_rows) +
              f"; other charges {cd[2]['duration_s']:.0f}-{cd[-1]['duration_s']:.0f} s")
    caps = np.array([r["capacity_ah"] for r in D])
    rc = sorted(D, key=lambda r: r["capacity_ah"], reverse=True)
    over = [(r["discharge_no"], round(r["capacity_ah"], 3)) for r in rc[:2]]
    fresh = float(np.max(caps[1:6]))
    check(res, "B0036: the two highest recorded Capacity values are discharges 114 and 46",
          sorted(o[0] for o in over) == [46, 114],
          f"{over}; next highest {rc[2]['capacity_ah']:.3f} Ah (discharge {rc[2]['discharge_no']}); "
          f"highest of discharges 2-6: {fresh:.3f} Ah")
    d114 = D[113]
    check(res, "B0036 discharge 114: recorded Capacity equals integrated measured current",
          abs(d114["integrated_ah"] - d114["capacity_ah"]) < 5e-4,
          f"recorded {d114['capacity_ah']:.4f} Ah, integral {d114['integrated_ah']:.4f} Ah, "
          f"record {d114['duration_s']:.1f} s")
    summary["flags"] = flags
    summary["b0036_two_highest_capacity"] = over
    summary["b0036_capacity_max_2_6_ah"] = round(fresh, 3)

    # 4.1 the average temperature of a discharge record, a feature used in published work
    for cell in paths:
        for r in tables[cell]:
            T = arr(cycles[cell][r["cycle_index"] - 1].data, "Temperature_measured")
            r["T_mean_c"] = float(np.mean(T[np.isfinite(T)]))
    m36 = np.array([r["T_mean_c"] for r in D])
    e_av, l_av = m36[:21], m36[21:]
    j_av = m36[21] - m36[20]
    check(res, "average temperature: B0036 discharges 1-21 vs 22-197 do not overlap, and the 21 -> 22 change "
               "exceeds the whole range of 22-197",
          e_av.max() < l_av.min() and abs(j_av) > l_av.max() - l_av.min(),
          f"1-21 in [{e_av.min():.2f}, {e_av.max():.2f}] C; 22-197 in [{l_av.min():.2f}, {l_av.max():.2f}] C; "
          f"21 -> 22 {j_av:+.2f} C = {abs(j_av) / (l_av.max() - l_av.min()):.2f} x the range of 22-197")
    m05 = np.array([r["T_mean_c"] for r in tables["B0005"]])
    check(res, "average temperature: every B0036 discharge 1-21 is below every B0005 discharge",
          e_av.max() < m05.min(),
          f"B0036 1-21 at most {e_av.max():.2f} C; B0005 in [{m05.min():.2f}, {m05.max():.2f}] C")
    dec = {}
    for cell in ("B0036", "B0033", "B0034"):
        r21, r22 = tables[cell][20], tables[cell][21]
        d_avg = r22["T_mean_c"] - r21["T_mean_c"]
        d_first = r22["T0_c"] - r21["T0_c"]
        dec[cell] = {"average_21_22_c": [round(r21["T_mean_c"], 2), round(r22["T_mean_c"], 2)],
                     "average_change_c": round(d_avg, 2), "first_sample_change_c": round(d_first, 2),
                     "average_minus_first_change_c": round(d_avg - d_first, 2)}
        print(f"INFO average temperature 21 -> 22, {cell}: {r21['T_mean_c']:.2f} -> {r22['T_mean_c']:.2f} C "
              f"({d_avg:+.2f}); first sample {r21['T0_c']:.2f} -> {r22['T0_c']:.2f} C ({d_first:+.2f}); "
              f"average minus first sample {d_avg - d_first:+.2f} C")
    c_late = float(np.corrcoef(m36[21:], caps[21:])[0, 1])
    c_all = float(np.corrcoef(m36, caps)[0, 1])
    print(f"INFO B0036 correlation of average temperature with recorded Capacity: discharges 22-197 {c_late:+.3f}, "
          f"all 197 {c_all:+.3f}")
    keep = ~np.isin(np.array([r["discharge_no"] for r in D]), [46, 114])
    c_late_x = float(np.corrcoef(m36[21:][keep[21:]], caps[21:][keep[21:]])[0, 1])
    c_all_x = float(np.corrcoef(m36[keep], caps[keep])[0, 1])
    print(f"INFO same without discharges 46 and 114: discharges 22-197 {c_late_x:+.3f}, all {c_all_x:+.3f}")
    tw = []
    for r in D:
        cd = cycles["B0036"][r["cycle_index"] - 1].data
        tt, TT = arr(cd, "Time"), arr(cd, "Temperature_measured")
        tw.append(float(_trapz(TT, tt) / (tt[-1] - tt[0])))
    tw = np.array(tw)
    d_tw = tw[21] - tw[20]
    print(f"INFO B0036 time-weighted average temperature: 1-21 in [{tw[:21].min():.2f}, {tw[:21].max():.2f}] C, "
          f"22-197 in [{tw[21:].min():.2f}, {tw[21:].max():.2f}] C, 21 -> 22 {d_tw:+.2f} C, minus first sample "
          f"{d_tw - (D[21]['T0_c'] - D[20]['T0_c']):+.2f} C; largest difference from the sample average "
          f"{np.max(np.abs(tw - m36)):.3f} C")
    summary["average_temperature"] = {
        "B0036_1_21_c": [round(float(e_av.min()), 2), round(float(e_av.max()), 2)],
        "B0036_22_197_c": [round(float(l_av.min()), 2), round(float(l_av.max()), 2)],
        "B0036_change_21_22_c": round(float(j_av), 2),
        "B0036_change_over_range_22_197": round(float(abs(j_av) / (l_av.max() - l_av.min())), 2),
        "B0005_c": [round(float(m05.min()), 2), round(float(m05.max()), 2)],
        "decomposition_21_22": dec,
        "B0036_corr_with_capacity": {"22_197": round(c_late, 3), "all": round(c_all, 3),
                                     "22_197_without_46_114": round(c_late_x, 3),
                                     "all_without_46_114": round(c_all_x, 3)},
        "B0036_time_weighted": {"1_21_c": [round(float(tw[:21].min()), 2), round(float(tw[:21].max()), 2)],
                                "22_197_c": [round(float(tw[21:].min()), 2), round(float(tw[21:].max()), 2)],
                                "change_21_22_c": round(float(d_tw), 2),
                                "max_abs_diff_from_sample_average_c": round(float(np.max(np.abs(tw - m36))), 3)},
    }

    # capacity relative to the median of the nine discharges centred on it (version 2)
    excur, third = {}, []
    for cell in ("B0033", "B0034", "B0036"):
        cp = np.array([r["capacity_ah"] for r in tables[cell]])
        med = np.array([np.median(cp[max(0, i - 4):i + 5]) for i in range(cp.size)])
        rel = 100.0 * (cp / med - 1.0)
        order = np.argsort(-rel, kind="stable")
        excur[cell] = {"finite": bool(np.isfinite(rel).all()),
                       "top2": sorted(int(i) + 1 for i in order[:2]),
                       "46": round(float(rel[45]), 1), "114": round(float(rel[113]), 1),
                       "third": [int(order[2]) + 1, round(float(rel[order[2]]), 1)]}
        third.append((float(rel[order[2]]), cell, int(order[2]) + 1))
    nxt = max(third)
    check(res, "Capacity relative to the median of the nine discharges centred on it (fewer at the ends): in each of "
               "B0033, B0034 and B0036 the two largest values belong to discharges 46 and 114",
          all(v["finite"] and v["top2"] == [46, 114] for v in excur.values()),
          "; ".join(f"{c} 46 {v['46']:+.1f} %, 114 {v['114']:+.1f} %" for c, v in excur.items()) +
          f"; next largest {nxt[0]:+.1f} % ({nxt[1]}, discharge {nxt[2]})")
    summary["capacity_relative_to_rolling_median_pct"] = excur

    # other channels across 21 -> 22 (reported, not asserted)
    other = {}
    for key, unit, scale in (("dV_on_v", "mV", 1e3), ("R_on_ohm", "mOhm", 1e3), ("Vmin_v", "mV", 1e3),
                             ("load_on_s", "s", 1.0), ("capacity_ah", "mAh", 1e3)):
        v = np.array([r.get(key, np.nan) for r in D[1:]])          # discharges 2-197
        ch = np.diff(v)                                              # changes 2->3, ..., 196->197
        c2122 = D[21][key] - D[20][key]
        rank = int(1 + np.sum(np.abs(ch) > abs(c2122)))
        other[key] = {"change_21_22": round(c2122 * scale, 3), "unit": unit,
                      "rank_of_abs_change": rank, "n_changes": int(ch.size)}
        print(f"INFO 21->22 change in {key}: {c2122 * scale:+.2f} {unit}, rank {rank} of {ch.size} "
              f"consecutive changes by size")
    imp = [(k, cy) for k, cy in enumerate(cycles["B0036"], 1) if str(cy.type) == "impedance"]
    k22 = D[21]["cycle_index"]
    re_b = [float(np.atleast_1d(cy.data.Re)[0]) for k, cy in imp if k < k22][-10:]
    re_a = [float(np.atleast_1d(cy.data.Re)[0]) for k, cy in imp if k > k22][:10]
    rct_b = [float(np.atleast_1d(cy.data.Rct)[0]) for k, cy in imp if k < k22][-10:]
    rct_a = [float(np.atleast_1d(cy.data.Rct)[0]) for k, cy in imp if k > k22][:10]
    print(f"INFO impedance Re median of the 10 records before / after cycle({k22}): {np.median(re_b):.5f} / "
          f"{np.median(re_a):.5f} Ohm; Rct {np.median(rct_b):.5f} / {np.median(rct_a):.5f} Ohm")
    other["impedance_10_before_after"] = {"Re_ohm": [round(float(np.median(re_b)), 5), round(float(np.median(re_a)), 5)],
                                          "Rct_ohm": [round(float(np.median(rct_b)), 5), round(float(np.median(rct_a)), 5)]}
    summary["other_channels_21_22"] = other

    # other values quoted in the note (reported, not asserted)
    quoted = {}
    starts = [datevec(x.time) for x in cycles["B0036"]]
    print(f"INFO run span (record starts): {min(starts):%Y-%m-%d %H:%M} to {max(starts):%Y-%m-%d %H:%M}")
    quoted["run_span"] = [f"{min(starts):%Y-%m-%d %H:%M}", f"{max(starts):%Y-%m-%d %H:%M}"]
    lo = {c: np.array([r["load_on_s"] for r in tables[c][1:]]) for c in ("B0036", "B0034", "B0033")}
    print(f"INFO time under load, discharges 2-197: B0036 {lo['B0036'].min():.1f}-{lo['B0036'].max():.1f} s "
          f"(median {np.median(lo['B0036']):.1f} s); B0034 {lo['B0034'].min():.1f}-{lo['B0034'].max():.1f} s; "
          f"B0033 up to {lo['B0033'].max():.1f} s")
    quoted["load_on_2_197_s"] = {c: [round(float(v.min()), 1), round(float(v.max()), 1), round(float(np.median(v)), 1)]
                                 for c, v in lo.items()}

    def shape(thr):
        global I_ON
        keep, I_ON = I_ON, thr
        try:
            Dt = summarize(cycles["B0036"])[0]
        finally:
            I_ON = keep
        pf_t = np.array([r["peak_fraction"] for r in Dt])
        dr_t = np.array([r["drop_before_cutoff_c"] for r in Dt])
        lo_t = np.array([r["load_on_s"] for r in Dt])
        return (round(float(pf_t[1:21].min()), 2), round(float(pf_t[1:21].max()), 2),
                round(float(dr_t[1:21].min()), 2), round(float(dr_t[1:21].max()), 2),
                round(float(pf_t[21:].min()), 4), round(float(lo_t[1:].min())), round(float(lo_t[1:].max())),
                round(float(np.median(lo_t[1:]))), round(float(lo_t[0])))
    base = shape(I_ON)
    alt = {thr: shape(thr) for thr in (0.2, 1.0)}
    print(f"INFO load-on threshold: B0036 peak position 2-21, drop 2-21, min peak position 22-197, time under load "
          f"2-197 (min, max, median) and discharge 1 at 0.5 A: {base}; same at 0.2 A and 1.0 A: "
          f"{all(v == base for v in alt.values())}")
    quoted["threshold_same_0p2_1p0"] = all(v == base for v in alt.values())
    vm = np.array([r["Vmin_v"] for r in D])
    print(f"INFO Vmin: discharge 21 {vm[20]:.3f} V, discharge 22 {vm[21]:.3f} V, discharges 2-197 "
          f"{vm[1:].min():.3f}-{vm[1:].max():.3f} V (highest at discharge {2 + int(np.argmax(vm[1:]))})")
    quoted["vmin_v"] = {"d21": round(float(vm[20]), 3), "d22": round(float(vm[21]), 3),
                        "range_2_197": [round(float(vm[1:].min()), 3), round(float(vm[1:].max()), 3)]}
    cap = {c: np.array([r["capacity_ah"] for r in tables[c]]) for c in ("B0036", "B0033", "B0034")}
    quoted["capacity_change_mah"] = {"B0036_66_67": round(float(cap["B0036"][66] - cap["B0036"][65]) * 1e3, 1),
                                     "B0033_21_22": round(float(cap["B0033"][21] - cap["B0033"][20]) * 1e3, 1),
                                     "B0034_21_22": round(float(cap["B0034"][21] - cap["B0034"][20]) * 1e3, 1)}
    print(f"INFO Capacity change: B0036 66->67 {(cap['B0036'][66] - cap['B0036'][65]) * 1e3:+.1f} mAh; "
          f"21->22 B0033 {(cap['B0033'][21] - cap['B0033'][20]) * 1e3:+.1f} mAh, "
          f"B0034 {(cap['B0034'][21] - cap['B0034'][20]) * 1e3:+.1f} mAh")
    lab = []
    for kk in (5, 17, 25, 37, 47):
        r = next(x for x in D if x["cycle_index"] == kk)
        Tk = arr(cycles["B0036"][kk - 1].data, "Temperature_measured")
        lab.append((kk, r["discharge_no"], round(float(Tk[0]), 2), round(float(np.nanmax(Tk)), 2), round(float(Tk[-1]), 2)))
    print(f"INFO B0036 cycle(k) -> discharge number, start / max / end temperature (C): {lab}")
    quoted["cycle_labels"] = lab
    t0 = {}
    for name, sel in (("before 22", [r for r in charges["B0036"] if r["cycle_index"] < k22]),
                      ("after 22", [r for r in charges["B0036"] if r["cycle_index"] > k22])):
        v = []
        for r in sel:
            Tk = arr(cycles["B0036"][r["cycle_index"] - 1].data, "Temperature_measured")
            v.append(float(Tk[np.isfinite(Tk)][0]))
        t0[name] = (len(v), round(min(v), 2), round(max(v), 2), round(float(np.median(v)), 2))
    print(f"INFO B0036 first temperature of charge records (n, min, max, median, C): {t0}")
    quoted["charge_first_T"] = t0
    short = [r for r in tables["B0033"] if r["load_on_s"] < 900]
    rest = [r["load_on_s"] for r in tables["B0033"] if r["load_on_s"] >= 900]
    print(f"INFO B0033 discharges under load for less than 900 s: {[r['discharge_no'] for r in short]}, "
          f"{min(r['load_on_s'] for r in short):.1f}-{max(r['load_on_s'] for r in short):.1f} s, rise "
          f"{min(r['dT_c'] for r in short):.2f}-{max(r['dT_c'] for r in short):.2f} C; all other B0033 discharges "
          f"{min(rest):.1f} s or longer")
    quoted["b0033_short"] = {"discharges": [r["discharge_no"] for r in short],
                             "load_on_s": [round(min(r["load_on_s"] for r in short), 1),
                                           round(max(r["load_on_s"] for r in short), 1)],
                             "others_min_load_on_s": round(min(rest), 1)}
    summary["quoted_values"] = quoted

    # flags for users of the files
    flag_rows = []
    for r in D[:21]:
        flag_rows.append(("B0036", "discharge", r["cycle_index"], r["discharge_no"], "temperature_early_regime",
                          "rise 1.25-2.16 C, peak before cut-off; differs from discharges 22-197"))
    for r in charges["B0036"]:
        if r["cycle_index"] < k22:
            flag_rows.append(("B0036", "charge", r["cycle_index"], "", "temperature_same_period",
                              "recorded before discharge 22; temperature not checked separately"))
    for cell in ("B0033", "B0034", "B0036"):
        for r in charges[cell]:
            if r["nan_count"] > 0:
                flag_rows.append((cell, "charge", r["cycle_index"], "", "short_charge_with_nan",
                                  f"{r['duration_s']:.0f} s; one NaN in each measured channel"))
        for r in tables[cell]:
            if r["discharge_no"] in (46, 114):
                flag_rows.append((cell, "discharge", r["cycle_index"], r["discharge_no"], "high_voltage_before_load",
                                  f"{r['V_first_v']:.3f} V before load; follows a short charge with NaN; "
                                  f"Capacity {r['capacity_ah']:.3f} Ah"))
    with open(os.path.join(a.out, "b0036_flags.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell", "record_type", "cycle_index", "discharge_no", "flag", "note"])
        w.writerows(sorted(flag_rows, key=lambda x: (x[0], x[2])))
    print(f"     wrote {len(flag_rows)} flag rows")

    # tables
    keys = ["discharge_no", "cycle_index", "start", "ambient_c", "duration_s", "load_on_s", "T0_c", "Tmax_c", "dT_c",
            "dT_end_c", "T_mean_c", "peak_fraction", "drop_before_cutoff_c", "V_first_v", "Vmax_v", "Vmin_v", "dV_on_v", "R_on_ohm", "capacity_ah",
            "integrated_ah", "nan_count"]
    for cell in paths:
        with open(os.path.join(a.out, f"{cell}_discharges.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(keys)
            for r in tables[cell]:
                w.writerow([(f"{r.get(k):.6g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in keys])

    # traces for panel (b)
    traces = {}
    for nn in (21, 22):
        c = cycles["B0036"][D[nn - 1]["cycle_index"] - 1].data
        t, T, I = arr(c, "Time"), arr(c, "Temperature_measured"), arr(c, "Current_measured")
        on = np.where(np.abs(I) > I_ON)[0]
        t0 = t[on[0]]
        sel = slice(on[0], on[-1] + 1)
        traces[nn] = (list(t[sel] - t0), list(T[sel] - T[on[0]]))
    figure(tables, traces, os.path.join(a.out, "b0036_check.svg"))

    summary["checks"] = res
    summary["all_pass"] = all(r["pass"] for r in res)
    with open(os.path.join(a.out, "summary.json"), "w") as f:
        json.dump(summary, f, indent=1, default=str)
    print("ALL PASS" if summary["all_pass"] else "SOME CHECKS FAILED")
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
