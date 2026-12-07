#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Can Koç
"""Optional: trace B0036 records in four published data releases back to the raw NASA file.

Inputs (not included; fetch them from the sources named in the note, Section 4):
  --b0036     B0036.mat, the same file check_b0036.py reads
  --frontiers the CSV linked in the data availability statement of Tamizharasi and Rajini (2026)
  --islek     the directory unpacked from the evidence archive of Islek and Pekgor (Zenodo, v0.3.1-evidence-v3)
  --kaggle    the cleaned_dataset directory of the Kaggle "NASA Battery Dataset" (version 2), unpacked
  --mendeley  "SoH Data with Temp.xlsx" of Mendeley Data doi:10.17632/sxtrrxkbmm.1

Each input is identified by its SHA-256 (the archive by the SHA-256 of the five files read, the Kaggle copy by that
of its metadata.csv; its B0036 files are compared with B0036.mat). The script fits no model and runs no code from
the releases. Exit status 0 if every check passes.

  python3 check_exposure.py --b0036 B0036.mat --frontiers battery_dataset_with_RUL.csv --islek DIR \
      --kaggle DIR/cleaned_dataset --mendeley "SoH Data with Temp.xlsx" --out OUT
"""
import argparse
import csv
import hashlib
import json
import os
import re
import sys
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import scipy.io as sio

REF_SHA256 = {
    "B0036": "40511cccf0262d61b8345fdfe6c4e0a67ccc42e7f5e869ec32c7f33619e7dc15",
    "frontiers": "76785aebcc55665c33a858916d432af1211eae44934d60314ae1a5e5dd1adf2d",
    "kaggle metadata.csv": "182fcf36be0899db30ec0f7b04ed32e11fdf1cbd308241b22ea2a2722f5bc4f8",
    "mendeley": "0f489f3c8aa21b906facfd08aea797e82ff50712d421e87331e51eaa16d98b70",
}
ISLEK = {  # files read from the unpacked archive; each SHA-256 is also in the archive's release/FINAL_RELEASE_MANIFEST_SHA256.csv
    "prov": ("results/frozen_core/f5_raw_provenance/online_cycle_raw_provenance_v2.csv",
             "612141fc19597c079e48fb4758fe7232542239ea08cf3cb208c64c4ac1213934"),
    "pred": ("results/frozen_core/f1_temperature_ood/temperature_condition_cycle_predictions.csv",
             "c7f64196198d2199935339226d71c7b7a6a89c1689131fa88742142e4fc5960c"),
    "npz": ("deployment/esp32_c6/canonical_deployment/final_online_rf20x7/final_online_training_features.npz",
            "1faf11802ab082e470b26257c8e34a9eb33c50a70ebea8ff385c4043e2f30acd"),
    "order": ("deployment/esp32_c6/canonical_deployment/final_online_rf20x7/feature_order.csv",
              "afc3cb83a911e51e2f08f9258d9addbe056d636331d07a2e6760eab56f88ef0b"),
    "manifest": ("deployment/esp32_c6/canonical_deployment/final_online_rf20x7/final_online_training_manifest.csv",
                 "812947545535dd87e33137a4e1efee10ebd67ab4c63bfb80c010ac37b465b762"),
}
TOL = 1e-7  # agreement of a released value with the mean of raw samples, in the channel's unit


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def arr(d, name):
    return np.asarray(getattr(d, name), dtype=float).ravel()


def check(results, name, ok, detail):
    results.append({"name": name, "pass": bool(ok), "detail": detail})
    print(("PASS " if ok else "FAIL ") + name + ": " + detail)


def read_xlsx(path):
    """Cell values of every sheet of an .xlsx file, read with the standard library (no formula is evaluated)."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
          "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", ns):
            shared.append("".join(t.text or "" for t in si.iter("{%s}t" % ns["m"])))
    target = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    sheets = {}
    for sh in ET.fromstring(z.read("xl/workbook.xml")).find("m:sheets", ns):
        part = "xl/" + target[sh.get("{%s}id" % ns["r"])].lstrip("/").replace("xl/", "")
        rows = []
        for row in ET.fromstring(z.read(part)).iter("{%s}row" % ns["m"]):
            vals = {}
            for c in row.findall("m:c", ns):
                v = c.find("m:v", ns)
                col = 0
                for ch in re.match(r"[A-Z]+", c.get("r")).group(0):
                    col = col * 26 + ord(ch) - 64
                if c.get("t") == "s" and v is not None:
                    vals[col - 1] = shared[int(v.text)]
                elif c.get("t") == "inlineStr":
                    vals[col - 1] = "".join(x.text or "" for x in c.iter("{%s}t" % ns["m"]))
                else:
                    vals[col - 1] = v.text if v is not None else ""
            rows.append([vals.get(i, "") for i in range(max(vals) + 1)] if vals else [])
        sheets[sh.get("name")] = rows
    return sheets


def main():
    ap = argparse.ArgumentParser()
    for k in ("b0036", "frontiers", "islek", "kaggle", "mendeley", "out"):
        ap.add_argument("--" + k, required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    res, summary = [], {"script": "check_exposure.py", "inputs": {}}

    kag = a.kaggle if os.path.exists(os.path.join(a.kaggle, "metadata.csv")) else os.path.join(a.kaggle, "cleaned_dataset")
    for k, p in (("B0036", a.b0036), ("frontiers", a.frontiers), ("kaggle metadata.csv", os.path.join(kag, "metadata.csv")),
                 ("mendeley", a.mendeley)):
        h = sha256(p)
        summary["inputs"][k] = h
        check(res, f"sha256 {k}", h == REF_SHA256[k], h)
    root = a.islek
    if not os.path.exists(os.path.join(root, ISLEK["prov"][0])):
        subs = [d for d in os.listdir(root) if os.path.isdir(os.path.join(root, d))]
        root = os.path.join(root, subs[0]) if len(subs) == 1 else root
    P = {k: os.path.join(root, rel) for k, (rel, _) in ISLEK.items()}
    bad = [rel for k, (rel, h) in ISLEK.items() if sha256(P[k]) != h]
    summary["inputs"]["islek"] = {rel: h for rel, h in ISLEK.values()}
    check(res, "sha256 of the five archive files read", not bad, f"mismatch: {bad}" if bad else "all five match")

    m = sio.loadmat(a.b0036, squeeze_me=True, struct_as_record=False)
    raw = list(np.atleast_1d(m["B0036"].cycle))
    dis, rec, k = {}, {}, 0
    for op, c in enumerate(raw, start=1):
        if str(c.type) == "discharge":
            k += 1
            dis[k] = (op, arr(c.data, "Voltage_measured"), arr(c.data, "Current_measured"),
                      arr(c.data, "Temperature_measured"))
            rec[op] = (arr(c.data, "Time"), arr(c.data, "Temperature_measured"))
    op2dis = {v[0]: n for n, v in dis.items()}

    # 1. the Frontiers CSV: every B0036 row against contiguous raw-sample means
    rows = {}
    with open(a.frontiers, newline="") as f:
        for r in csv.DictReader(f):
            if r["battery_id"] == "B0036":
                rows.setdefault(int(r["cycle_number"]), []).append(
                    (float(r["Voltage_measured"]), float(r["Current_measured"]), float(r["Temperature_measured"])))
    total = sum(len(v) for v in rows.values())
    matched, worst, tails = 0, 0.0, set()
    for cn, rr in rows.items():
        _, V, I, T = dis[cn]
        cV, cI, cT = (np.concatenate([[0.0], np.cumsum(x)]) for x in (V, I, T))
        s = 0
        for (v, i, t) in rr:
            e = np.arange(s + 1, len(V) + 1)
            n = e - s
            dev = np.maximum.reduce([np.abs((cV[e] - cV[s]) / n - v), np.abs((cI[e] - cI[s]) / n - i),
                                     np.abs((cT[e] - cT[s]) / n - t)])
            hit = np.where(dev < TOL)[0]
            if hit.size != 1:  # no group, or more than one, agrees with the row
                break
            worst, s, matched = max(worst, float(dev[hit[0]])), int(e[hit[0]]), matched + 1
        tails.add(len(V) - s)
    early = sum(len(rows[c]) for c in rows if 2 <= c <= 21)
    check(res, "Frontiers CSV: 3920 B0036 rows, 20 for each of discharges 2-197",
          total == 3920 and sorted(rows) == list(range(2, 198)) and {len(v) for v in rows.values()} == {20},
          f"{total} rows; discharges {min(rows)}-{max(rows)} ({len(rows)}); rows per discharge "
          f"{sorted({len(v) for v in rows.values()})}")
    check(res, "Frontiers CSV: the voltage, current and temperature of every B0036 row are the means of the next contiguous "
               "raw samples of the discharge it names, and exactly one group agrees",
          matched == total, f"{matched} of {total} rows, starting at sample 1; largest difference {worst:.1e}; "
                            f"samples left at the end of a record: {sorted(tails)}")
    print(f"INFO Frontiers CSV B0036 rows: discharges {min(rows)}-{max(rows)}, rows per discharge "
          f"{sorted({len(v) for v in rows.values()})}; from discharges 2-21: {early}; from 46: {len(rows.get(46, []))}; "
          f"from 114: {len(rows.get(114, []))}")
    summary["frontiers"] = {"rows": total, "matched": matched, "early_rows_2_21": early,
                            "rows_46": len(rows.get(46, [])), "rows_114": len(rows.get(114, [])),
                            "discharges": [min(rows), max(rows)], "max_abs_difference": worst}

    # the SoH column of the Frontiers CSV, and the interquartile-range rule of the article on it (version 2)
    with open(a.frontiers, newline="") as f:
        allrows = [(r["battery_id"], int(r["cycle_number"]), float(r["SoH"])) for r in csv.DictReader(f)]
    soh = np.array([r[2] for r in allrows])
    by = {}
    for b, cn, v in allrows:
        if b == "B0036":
            by.setdefault(cn, set()).add(v)
    one = all(len(v) == 1 for v in by.values())
    s36 = {cn: next(iter(v)) for cn, v in by.items()}
    other = max(v for cn, v in s36.items() if cn != 114)
    rest = max(v for cn, v in s36.items() if cn not in (46, 114))
    q1, q3 = np.percentile(soh, [25, 75])
    iqr = q3 - q1
    dist = np.maximum((q1 - soh) / iqr, (soh - q3) / iqr)  # a row is flagged for every factor below its value
    is114 = np.array([b == "B0036" and cn == 114 for b, cn, _ in allrows])
    early_r = np.array([b == "B0036" and 2 <= cn <= 21 for b, cn, _ in allrows])
    flag15 = dist > 1.5
    check(res, "Frontiers CSV: SoH is the same in all rows of a B0036 discharge; 122.01 in discharge 114, 99.11 in "
               "discharge 46 and lower in every other B0036 discharge; on the SoH column of the whole file the "
               "interquartile-range rule with factor 1.5 flags exactly the 20 rows of discharge 114",
          one and round(s36[114], 2) == 122.01 and round(s36[46], 2) == 99.11 and rest < s36[46] and
          flag15.sum() == 20 and flag15[is114].all(),
          f"discharge 114 {s36[114]:.4f}; discharge 46 {s36[46]:.4f}; largest other {rest:.4f} (discharge "
          f"{max((v, cn) for cn, v in s36.items() if cn not in (46, 114))[1]}); {len(allrows)} rows in the file, "
          f"flagged at 1.5: {int(flag15.sum())}")
    print(f"INFO Frontiers CSV SoH: quartiles {q1:.4f} and {q3:.4f}; the rule flags exactly the 20 rows of discharge "
          f"114 for every factor from {dist[~is114].max():.4f} up to {dist[is114].min():.4f}; a row of discharges 2-21 "
          f"is flagged only for a factor below {dist[early_r].max():.4f}")
    summary["frontiers"]["soh"] = {"discharge_114": round(s36[114], 4), "discharge_46": round(s36[46], 4),
                                   "largest_other": round(rest, 4),
                                   "iqr_factor_range_only_114": [round(float(dist[~is114].max()), 4),
                                                                 round(float(dist[is114].min()), 4)],
                                   "early_flagged_below_factor": round(float(dist[early_r].max()), 4)}

    # 2. the Islek-Pekgor archive: B0036 feature vectors, their raw provenance and frozen predictions
    prov = [r for r in csv.DictReader(open(P["prov"], encoding="utf-8-sig"))
            if r["battery_id"] == "B0036"]
    same = all(op2dis.get(int(r["raw_cycle_array_index"]) + 1) == int(r["discharge_sequence_index"]) + 1
               and r["raw_source_sha256"] == REF_SHA256["B0036"] for r in prov)
    dn = sorted(int(r["discharge_sequence_index"]) + 1 for r in prov)
    check(res, "Islek-Pekgor archive: every B0036 vector names this raw file and the discharge at its record index; "
               "there are 195, one for each of discharges 2-197 except 114",
          same and len(prov) == 195 and dn == sorted(set(range(2, 198)) - {114}), f"{len(prov)} vectors")
    pred = [r for r in csv.DictReader(open(P["pred"], encoding="utf-8-sig"))
            if r["battery_id"] == "B0036"]
    models = sorted({r["model"] for r in pred})
    every = all(sum(r["cycle_uid"] == p["cycle_uid"] for r in pred) == len(models) for p in prov)
    check(res, "Islek-Pekgor archive: every B0036 vector has a frozen prediction from each of two models",
          every and len(models) == 2 and len(pred) == 2 * len(prov), f"{len(pred)} prediction rows, models {models}, held out {sorted({r['held_out_temperature'] for r in pred})}")
    X = np.load(P["npz"])["X_features"]
    names = [r["feature_name"] for r in csv.DictReader(open(P["order"], encoding="utf-8-sig"))]
    man = list(csv.DictReader(open(P["manifest"], encoding="utf-8-sig")))
    j = names.index("temperature_rise_c")
    rows_x = [int(r["manifest_row"]) for r in prov]
    uid_ok = all(man[i]["cycle_uid"] == r["cycle_uid"] for i, r in zip(rows_x, prov))
    n_hash = sum(hashlib.sha256(X[i].astype("<f4").tobytes()).hexdigest() == r["feature_sha256_float32_le"]
                 for i, r in zip(rows_x, prov))
    check(res, "Islek-Pekgor archive: every B0036 provenance row points to the manifest row of the same cycle, and the "
               "feature vector there has the recorded SHA-256",
          uid_ok and n_hash == len(prov), f"cycle ids agree {uid_ok}; feature hashes {n_hash} of {len(prov)}")
    dev_t = []
    for i, r in zip(rows_x, prov):
        tt, TT = rec[int(r["raw_cycle_array_index"]) + 1]
        w0, w1 = float(r["window_start_s"]), float(r["window_end_s"])
        dev_t.append(abs((np.interp(w1, tt, TT) - np.interp(w0, tt, TT)) - float(X[i, j])))
    check(res, "Islek-Pekgor archive: temperature_rise_c of every B0036 vector is the temperature at the end of its "
               "window minus that at the start, interpolated in B0036.mat",
          max(dev_t) < 1e-5, f"largest difference {max(dev_t):.1e} C; window starts "
                             f"{min(float(r['window_start_s']) for r in prov):.1f}-"
                             f"{max(float(r['window_start_s']) for r in prov):.1f} s into the record")
    tr = {int(r["discharge_sequence_index"]) + 1: float(X[i, j]) for i, r in zip(rows_x, prov)}
    e = [v for d, v in tr.items() if 2 <= d <= 21]
    l = [v for d, v in tr.items() if d >= 22]
    print(f"INFO Islek-Pekgor B0036 vectors: from discharges 2-21: {sum(2 <= d <= 21 for d in dn)}; discharge 1 "
          f"{'present' if 1 in dn else 'absent'}, 46 {'present' if 46 in dn else 'absent'}, 114 "
          f"{'present' if 114 in dn else 'absent'}; temperature_rise_c median {np.median(e):.4f} C in 2-21 (n={len(e)}), "
          f"{np.median(l):.4f} C in 22-197 (n={len(l)}); interquartile range "
          f"{np.percentile(e, 25):.4f}-{np.percentile(e, 75):.4f} and {np.percentile(l, 25):.4f}-{np.percentile(l, 75):.4f} C")
    summary["islek"] = {"vectors": len(prov), "early_2_21": sum(2 <= d <= 21 for d in dn),
                        "has_1": 1 in dn, "has_46": 46 in dn, "has_114": 114 in dn, "prediction_rows": len(pred),
                        "models": models, "temperature_rise_median_c": [round(float(np.median(e)), 5),
                                                                       round(float(np.median(l)), 5)],
                        "temperature_rise_iqr_c": [[round(float(np.percentile(e, q)), 4) for q in (25, 75)],
                                                   [round(float(np.percentile(l, q)), 4) for q in (25, 75)]],
                        "max_interpolation_difference_c": float(max(dev_t))}

    # the Kaggle copy: one CSV per record, listed in metadata.csv (version 2)
    meta = [r for r in csv.DictReader(open(os.path.join(kag, "metadata.csv"), newline=""))
            if r["battery_id"] == "B0036"]
    meta.sort(key=lambda r: int(r["test_id"]))
    order_ok = ([int(r["test_id"]) for r in meta] == list(range(len(raw))) and
                [r["type"] for r in meta] == [str(c.type) for c in raw])
    check(res, "Kaggle copy: metadata.csv lists the 486 B0036 records in the raw order, each with its raw type",
          order_ok and len(meta) == 486,
          f"{len(meta)} records: " + ", ".join(f"{t} {sum(r['type'] == t for r in meta)}"
                                               for t in ("charge", "discharge", "impedance")))
    n_eq, n_cmp, cap_eq, first = 0, 0, 0, {}
    for r in meta:
        if r["type"] not in ("charge", "discharge"):
            continue
        n_cmp += 1
        fn = os.path.join(kag, "data", r["filename"])
        with open(fn, newline="") as f:
            hdr = f.readline().strip().split(",")
        x = np.genfromtxt(fn, delimiter=",", skip_header=1, ndmin=2)
        d = raw[int(r["test_id"])].data
        if set(hdr) == set(d._fieldnames) - {"Capacity"}:
            y = np.column_stack([arr(d, h) for h in hdr])
            n_eq += int(x.shape == y.shape and np.array_equal(x, y, equal_nan=True))
        if r["type"] == "discharge":
            cap_eq += int(float(r["Capacity"]) == float(np.atleast_1d(getattr(d, "Capacity", np.nan))[0]))
            first.setdefault("discharge 1", r["filename"])
            if op2dis.get(int(r["test_id"]) + 1) == 21:
                first["discharge 21"] = r["filename"]
    check(res, "Kaggle copy: each of the 197 discharge and 197 charge files of B0036 equals the raw record in every "
               "channel and sample, and the Capacity of each discharge in metadata.csv equals the recorded value",
          n_cmp == 394 and n_eq == 394 and cap_eq == 197,
          f"{n_eq} of {n_cmp} files equal; Capacity equal in {cap_eq} of 197; discharge 1 is "
          f"{first.get('discharge 1')}, discharge 21 is {first.get('discharge 21')}")
    summary["kaggle"] = {"records": len(meta), "files_equal": n_eq, "files_compared": n_cmp,
                         "capacity_equal": cap_eq}

    # the Mendeley workbook: one row per discharge (version 2)
    wb = read_xlsx(a.mendeley)
    vmin = {n: float(np.min(v[1])) for n, v in dis.items()}
    amb = {float(c.ambient_temperature) for c in raw}
    out_m, soh_s, ah_dev = {}, {"Sheet1": {}, "Sheet2": {}}, 0.0
    for name in ("Sheet1", "Sheet2"):
        rows_m = wb[name]
        h = rows_m[0]
        cur, b36 = None, []
        for r in rows_m[1:]:
            if r and r[0].strip():
                cur = r[0].strip()
            if cur == "36" and len(r) > h.index("Discharge Ah") and r[h.index("Discharge Ah")].strip():
                b36.append(r)
        found, lab_ok = [], True
        for r in b36:
            hit = [n for n, v in vmin.items() if abs(v - float(r[h.index("Vmin")])) <= 1e-12]
            found.append(hit[0] if len(hit) == 1 else None)
            if name == "Sheet1" and len(hit) == 1:
                lab_ok &= int(float(r[h.index("Discharge Cycle")])) == dis[hit[0]][0]
            if len(hit) == 1:
                ah_dev = max(ah_dev, abs(float(r[h.index("Discharge Ah")]) - float(np.atleast_1d(
                    raw[dis[hit[0]][0] - 1].data.Capacity)[0])))
                soh_s[name][hit[0]] = float(r[h.index("Soh")])
        temps = {float(r[h.index("Temp")]) for r in b36}
        out_m[name] = {"rows": len(b36), "discharges": found, "labels": lab_ok, "temps": sorted(temps)}
    ok1 = (out_m["Sheet1"]["discharges"] == list(range(1, 198)) and out_m["Sheet1"]["labels"] and
           out_m["Sheet2"]["discharges"] == list(range(2, 198)))
    check(res, "Mendeley workbook: battery 36 has one row for each of discharges 1-197 in Sheet1 and 2-197 in Sheet2, in "
               "order; the Vmin of each row equals the minimum Voltage_measured of that discharge and of no other "
               "(within 1e-12 V), and the Discharge Cycle of each Sheet1 row is the record index of that discharge",
          ok1, f"Sheet1 {out_m['Sheet1']['rows']} rows, Sheet2 {out_m['Sheet2']['rows']} rows")
    check(res, "Mendeley workbook: Temp is 24 in every battery-36 row of both sheets, the ambient_temperature of every "
               "B0036 record",
          out_m["Sheet1"]["temps"] == [24.0] and out_m["Sheet2"]["temps"] == [24.0] and amb == {24.0},
          f"Temp values {out_m['Sheet1']['temps']}, {out_m['Sheet2']['temps']}; ambient_temperature {sorted(amb)}")
    soh_ok = all(round(soh_s[k].get(114, float("nan")), 2) == 135.07 and round(soh_s[k].get(46, float("nan")), 2) ==
                 109.78 for k in ("Sheet1", "Sheet2"))
    check(res, "Mendeley workbook: Soh is 135.07 for discharge 114 and 109.78 for discharge 46 in both sheets",
          soh_ok, "; ".join(f"{k} {soh_s[k].get(114, float('nan')):.4f} and {soh_s[k].get(46, float('nan')):.4f}"
                            for k in ("Sheet1", "Sheet2")))
    soh_m = soh_s["Sheet1"]
    print(f"INFO Mendeley workbook Sheet1 battery 36: Soh {soh_m.get(1, float('nan')):.2f} for discharge 1, "
          f"{soh_m.get(46, float('nan')):.2f} for 46, {soh_m.get(114, float('nan')):.2f} for 114; largest difference "
          f"between Discharge Ah and the recorded Capacity {ah_dev:.4f} Ah")
    summary["mendeley"] = {k: {"rows": v["rows"], "temp_values": v["temps"]} for k, v in out_m.items()}
    summary["mendeley"]["soh_1_46_114"] = [round(soh_m.get(n, float("nan")), 2) for n in (1, 46, 114)]

    summary["checks"] = res
    summary["all_pass"] = all(r["pass"] for r in res)
    with open(os.path.join(a.out, "exposure_summary.json"), "w") as f:
        json.dump(summary, f, indent=1)
    print("ALL PASS" if summary["all_pass"] else "SOME CHECKS FAILED")
    return 0 if summary["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
