# B0036 record check

Check package for the note "NASA PCoE battery data: a change in B0036's recorded temperature and two shared
pre-load voltage anomalies" (Can Koç, 2026), version 2: https://doi.org/10.5281/zenodo.24950262. Version 1:
https://doi.org/10.5281/zenodo.24892543.

`scripts/check_b0036.py` reads the NASA PCoE battery files B0036.mat, B0033.mat, B0034.mat (same test run) and
B0005.mat (2 A reference, 2008 run) and checks a fixed list of statements about the raw records. It fits no
model. It needs Python 3 with numpy and scipy only.

## Data

The input files come from the NASA Prognostics Data Repository, "Battery Data Set" (B. Saha and K. Goebel, 2007,
NASA Ames Research Center, Moffett Field, CA). They are not included here. The repository download
https://phm-datasets.s3.amazonaws.com/NASA/5.+Battery+Data+Set.zip contains one archive per test run:

- `3. BatteryAgingARC_25-44.zip`: B0033.mat, B0034.mat, B0036.mat and README_33_34_36.txt (the test description).
- `1. BatteryAgingARC-FY08Q4.zip`: B0005.mat.

Before any other check the script compares the SHA-256 of each input file with these values:

| File | SHA-256 |
|---|---|
| B0033.mat | 3f6b44d7e123b9e9e4a26c3651acd0b9f38ca4d21aac3930bd9197ccf8b04426 |
| B0034.mat | d8cd5faff49f0d5672736327c5cd16913e0a0f08fb2817f672f52a67184cb885 |
| B0036.mat | 40511cccf0262d61b8345fdfe6c4e0a67ccc42e7f5e869ec32c7f33619e7dc15 |
| B0005.mat | 0eae4585baf3f200c09fe24c5ab884f1889679fc75206ca1aa19da704104f0b0 |

## Running

```
python3 scripts/check_b0036.py --b0036 B0036.mat --b0033 B0033.mat --b0034 B0034.mat --b0005 B0005.mat \
    --out results/ | tee results/check_output.txt
rsvg-convert -f pdf -o results/b0036_check.pdf results/b0036_check.svg
rsvg-convert -z 2 -o results/b0036_check.png results/b0036_check.svg
```

Exit status 0 means every check passed. The files in `results/` were produced with Python 3.12.13, numpy 2.5.5,
scipy 1.18.1 and rsvg-convert 2.63.4. The PDF written by rsvg-convert contains its creation date, so a new run
differs from `results/b0036_check.pdf` in that field only.

## Indices
- `discharge_no`: n-th record of type `discharge`, counted from 1.
- `cycle_index`: k in `cycle(k)`, MATLAB indexing, all record types counted.
- Discharge 21 is `cycle(49)`, discharge 22 is `cycle(53)`, discharge 46 is `cycle(113)`, discharge 114 is `cycle(279)`.

## Definitions
- Temperature rise: `max(Temperature_measured)` minus the first `Temperature_measured` sample of the discharge record. The
  end-minus-start value is also written (`dT_end_c`).
- Load on: samples with `|Current_measured| > 0.5 A` (0.2 A and 1.0 A give the same B0036 results). Peak
  position is the time of the temperature maximum within the load-on span, as a fraction of that span.
- Voltage before load: the first `Voltage_measured` sample of the discharge record (current near zero).
- Peak time (check 5): the time of the temperature maximum over the whole record.
- Voltage drop at load-on (`dV_on_v`): voltage of the last sample before the load minus that of the first sample
  under load. Load-on step resistance (`R_on_ohm`): that drop divided by the change in current between the same
  two samples.
- Discharge 1 is a partial discharge (1800 s under load, 1.002 Ah, starting at 3.848 V) and is left out of the
  shape and timing checks; its values are printed.

## Checks (26 pass on the files with the SHA-256 values in the script)
1. All three cells of the 2009 run share every record type, every start time (486 records) and every discharge
   time vector.
2. B0036 temperature rise: discharges 1-21 lie in 1.25-2.16 C, discharges 22-197 in 10.92-13.10 C. The change
   from 21 to 22 (+10.16 C) is the largest between consecutive discharges; the next largest is 1.56 C.
3. In discharges 2-21 the B0036 temperature peaks at 0.38-0.49 of the load-on time and falls 0.44-1.30 C
   before cut-off while the 2 A load continues. From discharge 22 on it peaks at cut-off.
4. B0033 and B0034 change by +0.58 C and +0.71 C from discharge 21 to 22.
5. Timing against the 4 A cells on the shared clock. B0036 peak time minus B0034 peak time: -268 to +20 s in
   discharges 2-21 (median -21 s), +1536 to +2755 s in 22-197. After both 4 A cells have stopped and while
   B0036 is still under load, B0036 temperature correlates with theirs at +0.90 to +0.99 in 2-21 and at -0.97
   to -0.68 in 22-197. Limits: the B0034 peak time varies only between 1408 and 1597 s in 2-21, the peak times
   correlate at 0.64, and |difference| <= 30 s holds in 11 of 20 discharges; in a window where both series are
   nearly monotone the correlation mostly reports the sign of the B0036 slope.
6. Every B0005 discharge at 2 A rises 13.74-17.31 C.
7. Three pauses between discharges are longer than the 3.46-day pause before discharge 22; none of them comes
   with a change above 0.7 C.
8. In each cell the two highest voltages before load are discharges 46 and 114 (B0036: 4.290 and 4.519 V; next
   highest 4.187 V; B0033 next highest 4.202 V). Each follows the charge record `cycle(112)` or `cycle(278)`.
   These are the two shortest charges (4952 s and 3380 s; others 10181-10819 s) and the only ones with NaN:
   one NaN in each measured channel (`Voltage_measured`, `Current_measured`, `Temperature_measured`), none in
   `Time` or in the charger-side channels.
9. The two highest recorded B0036 `Capacity` values are discharge 114 (2.444 Ah) and discharge 46 (1.985 Ah);
   the next highest is 1.804 Ah. Discharge 114's value equals the integral of the measured current (2.4441 Ah).
10. Average of `Temperature_measured` over each discharge record (version 2): B0036 discharges 1-21 lie in
    24.83-27.25 C, 22-197 in 30.07-34.70 C; the change from 21 to 22 (+7.81 C) is 1.69 times the whole range of
    22-197. Every B0036 discharge 1-21 lies below every B0005 discharge (31.33-34.31 C).
11. Recorded `Capacity` relative to the median of the nine discharges centred on it, fewer at the ends of the series
    (version 2): in each of B0033, B0034 and B0036 the two largest values belong to discharges 46 and 114 (B0033
    +16.1 and +29.3 %, B0034 +18.7 and +29.2 %, B0036 +12.7 and +45.6 %); the next largest is +9.9 % (B0034,
    discharge 22).

## Reported, not asserted
- Average temperature from discharge 21 to 22 (version 2). First sample: B0036 +2.00 C, B0033 +1.75 C, B0034
  +1.97 C. Average: +7.81, +2.63, +2.89 C. Average minus first sample: +5.81, +0.88, +0.91 C. Correlation of the
  B0036 average temperature with its recorded `Capacity`: +0.352 over discharges 22-197, -0.035 over all 197;
  without discharges 46 and 114, +0.211 and -0.154. Weighted by time instead of by sample, the B0036 average
  differs by at most 0.042 C and rises 7.84 C from 21 to 22.
- Temperature rise during the constant-current phase of each B0036 charge (CC phase ends when
  `Voltage_measured` first reaches 4.195 V). Pooled, the groups overlap: 0.00-0.69 C after discharges 1-21,
  0.32-2.81 C after 22-197. Split by the type of the preceding record, they do not overlap (after a discharge:
  0.000-0.102 vs 0.318-0.885 C; after an impedance record: 0.156-0.692 vs 2.076-2.814 C). The split was chosen
  after the pooled overlap was seen.
- Records between discharge 21 (`cycle(49)`, 23 Jun 2009 04:27) and discharge 22 (`cycle(53)`, 26 Jun 15:29):
  impedance `cycle(50)` 05:25, charge `cycle(51)` 05:57 (CC-phase warming 0.22 C, inside the early range of its
  stratum), impedance `cycle(52)` 09:02. Impedance records carry no time vector, so the end of `cycle(52)` is
  not recorded. Start of `cycle(52)` to start of `cycle(53)`: 78.45 h.

The records show these patterns. They do not show the cause. Sensor placement or thermal contact, a sensor
reading air or fixture warmed by the neighbouring 4 A cells, a change in the set-up during the pause, or an
unrecorded operation are all consistent with them.

## Optional: four published data releases (version 2)

`scripts/check_exposure.py` traces B0036 records in four releases back to B0036.mat. It reads:

- the CSV linked in the data availability statement of G. Tamizharasi and G. K. Rajini (2026), Frontiers in
  Artificial Intelligence 9, 1924449 (`battery_dataset_with_RUL.csv`, SHA-256
  76785aebcc55665c33a858916d432af1211eae44934d60314ae1a5e5dd1adf2d);
- the unpacked evidence archive of K. Islek and M. Pekgor (2026), Batteries 12(11) 490, at
  https://doi.org/10.5281/zenodo.23282115 (version v0.3.1-evidence-v3; the five files read are identified by SHA-256
  in the script and are listed in the archive's own release manifest);
- the `cleaned_dataset` directory of the Kaggle "NASA Battery Dataset", version 2
  (https://www.kaggle.com/datasets/patrickfleith/nasa-battery-dataset; `metadata.csv` SHA-256
  182fcf36be0899db30ec0f7b04ed32e11fdf1cbd308241b22ea2a2722f5bc4f8; download needs a Kaggle account);
- `SoH Data with Temp.xlsx` of V. Veeramsetty and Keerthi Sri G.V. (2026), Mendeley Data,
  https://doi.org/10.17632/sxtrrxkbmm.1 (SHA-256 0f489f3c8aa21b906facfd08aea797e82ff50712d421e87331e51eaa16d98b70).

The releases are not included here. It runs no code from them, evaluates no spreadsheet formula and fits no model.

    python3 scripts/check_exposure.py --b0036 B0036.mat --frontiers battery_dataset_with_RUL.csv \
        --islek UNPACKED_ARCHIVE_DIR --kaggle cleaned_dataset --mendeley "SoH Data with Temp.xlsx" --out out/

17 checks pass:

- the SHA-256 of B0036.mat, of the CSV, of the Kaggle `metadata.csv`, of the workbook and of the five archive files
  read;
- the CSV has 3,920 B0036 rows, 20 for each of discharges 2-197, and in every row voltage, current and temperature
  are the means of exactly one contiguous group of raw samples of the discharge it names, the groups following each
  other from sample 1 (400 rows from discharges 2-21, 20 each from 46 and 114);
- the CSV's `SoH` is the same in all rows of a B0036 discharge, 122.01 in discharge 114, 99.11 in discharge 46 and
  lower in every other; on the `SoH` column of the whole file the interquartile-range rule with factor 1.5 flags
  exactly the 20 rows of discharge 114 (it does so for every factor from 1.11 to 2.81; a row of discharges 2-21 is
  flagged only for a factor below 0.16);
- the archive has 195 B0036 feature vectors, one for each of discharges 2-197 except 114; each names B0036.mat and
  the discharge at its record index, points to the manifest row of the same cycle, has the recorded SHA-256 and a
  frozen prediction from each of two models, and its `temperature_rise_c` equals the temperature at the end of its
  10 s window minus that at the start, interpolated in B0036.mat (within 1.7e-6 C);
- the Kaggle `metadata.csv` lists the 486 B0036 records in the raw order with the raw type of each, and each of the
  197 discharge and 197 charge files equals the raw record in every channel and sample (Capacity in `metadata.csv`
  equal as well);
- the workbook has one battery-36 row for each of discharges 1-197 in Sheet1 and 2-197 in Sheet2, in order, each
  identified by its `Vmin` (the minimum `Voltage_measured` of that discharge and of no other, within 1e-12 V; in
  Sheet1 also by its `Discharge Cycle`), and `Temp` is 24, the ambient temperature of the records, in every row;
  `Soh` is 135.07 for discharge 114 and 109.78 for discharge 46 in both sheets.

## Outputs

- `results/summary.json`: the checked and reported values.
- `results/<cell>_discharges.csv`: one row per discharge of each cell; `discharge_no` and `cycle_index` as above.
- `results/b0036_flags.csv`: the 54 records named in the suggestions of the note.
- `results/b0036_check.svg`, `.pdf`, `.png`: Figure 1 of the note.
- `results/check_output.txt`: the printed output of the run.
- `results/exposure_output.txt`, `results/exposure_summary.json`: the output of `check_exposure.py`.
- `SHA256SUMS.txt`: SHA-256 of every other file in this package.

## License

`scripts/check_b0036.py` and `scripts/check_exposure.py` are released under the Apache License 2.0 (`LICENSE`). This README, the files in
`results/` and the figure are released under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). The input
data belong to the NASA Prognostics Data Repository; cite them as above.
