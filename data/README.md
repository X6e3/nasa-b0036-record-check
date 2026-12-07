# Input data

The four files in this folder are the inputs of `scripts/check_b0036.py`, copied unchanged from the NASA
Prognostics Data Repository, "Battery Data Set" (B. Saha and K. Goebel, 2007, NASA Ames Research Center,
Moffett Field, CA). They are added here because the repository download
https://phm-datasets.s3.amazonaws.com/NASA/5.+Battery+Data+Set.zip returned HTTP 403 on 4 and 6 December 2026.
They are not part of the archived packages (https://doi.org/10.5281/zenodo.24892542, all versions).

| File | Taken from | Size (bytes) | SHA-256 |
|---|---|---|---|
| B0033.mat | `3. BatteryAgingARC_25-44.zip` | 11057919 | 3f6b44d7e123b9e9e4a26c3651acd0b9f38ca4d21aac3930bd9197ccf8b04426 |
| B0034.mat | `3. BatteryAgingARC_25-44.zip` | 11091182 | d8cd5faff49f0d5672736327c5cd16913e0a0f08fb2817f672f52a67184cb885 |
| B0036.mat | `3. BatteryAgingARC_25-44.zip` | 11404549 | 40511cccf0262d61b8345fdfe6c4e0a67ccc42e7f5e869ec32c7f33619e7dc15 |
| B0005.mat | `1. BatteryAgingARC-FY08Q4.zip` | 15956874 | 0eae4585baf3f200c09fe24c5ab884f1889679fc75206ca1aa19da704104f0b0 |

The script checks these SHA-256 values before anything else, so a copy from any other source can be used in
place of these files if its values match.

These files are NASA's data. The licenses of this repository (Apache-2.0 for the script, CC BY 4.0 for the note
and outputs) do not cover them. If you use them, please cite the data set as above.
