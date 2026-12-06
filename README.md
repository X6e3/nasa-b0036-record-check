# B0036 record check

Check package for the note "NASA PCoE battery data: a change in B0036's recorded temperature and two shared
pre-load voltage anomalies" (Can Koç, 2026, https://doi.org/10.5281/zenodo.24892543).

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
scipy 1.18.1 and rsvg-convert 2.63.4.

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

## Checks (23 pass on the files with the SHA-256 values in the script)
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

## Reported, not asserted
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

## Outputs

- `results/summary.json`: the checked and reported values.
- `results/<cell>_discharges.csv`: one row per discharge of each cell; `discharge_no` and `cycle_index` as above.
- `results/b0036_flags.csv`: the 54 records named in the suggestions of the note.
- `results/b0036_check.svg`, `.pdf`, `.png`: Figure 1 of the note.
- `results/check_output.txt`: the printed output of the run.
- `SHA256SUMS.txt`: SHA-256 of every other file in this package.

## License

`scripts/check_b0036.py` is released under the Apache License 2.0 (`LICENSE`). This README, the files in
`results/` and the figure are released under CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/). The input
data belong to the NASA Prognostics Data Repository; cite them as above.
