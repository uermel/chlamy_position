# Do the ChlamyAnnotations picks fit the superseded or the current EMPIAR-11830 tomograms?

In February 2025, EMPIAR-11830 replaced its cryo-CARE bin-4 tomograms numbered 1–712. They had been reconstructed
with outdated tilt-series alignments. Some pick sets in the
[ChlamyAnnotations](https://github.com/Chromatin-Structure-Rhythms-Lab/ChlamyAnnotations) repository line up with the
superseded tomograms, not the current ones. This repository also has those sets **realigned to the current
tomograms** ([below](#realigned-pick-lists)).

The page [`docs/index.html`](https://uermel.github.io/chlamy_position/) shows this for six tomograms. For each one it
shows:
- the average of all picks in the superseded and the current version, and of the realigned picks in the current one;
- sections through both versions with the picks drawn on them, and through the current version with the realigned
  picks;
- 80S ribosome picks from the same repository as a control.

`chlamy_position.py` makes the page from scratch.

## Repeat it

1. Install the three Python packages: `pip install numpy scipy pillow`.
   Or run the script with `uv run chlamy_position.py`, which installs them itself.
2. Download the six superseded tomograms from **[Google Drive](https://drive.google.com/drive/folders/11xgO_aDBLiDtDK77W50SY8zuPm9bqN7E)** and put them in `data/superseded/`.
   They are `433.mrc`, `160.mrc`, `272.mrc`, `455.mrc`, `679.mrc` and `348.mrc`, 537 MB each. EMPIAR no longer serves
   them.
3. Run `python chlamy_position.py`.

The script then does five things in order:
1. downloads the STAR files from GitHub at a fixed commit (33 MB);
2. downloads the current tomograms from EMPIAR (6 × 2.1 GB);
3. checks all twelve tomograms against the SHA-256 checksums in the script;
4. computes the averages and sections, also with the realigned picks from `realigned/rigid/` in this repository;
5. writes `docs/index.html`.

EBI is slow, often about 1 MB/s per connection, so the download can take a few hours. Run the script again after an
interruption and the download continues where it stopped. With all files present, the rest takes about two minutes.

## All sets

[`docs/all_sets.html`](https://uermel.github.io/chlamy_position/all_sets.html) shows the same oriented averages for all
12 pick sets in ChlamyAnnotations. It covers every replaced tomogram that has picks of a set: 419 set–tomogram pairs on
249 tomograms, without sections. Each pair has four averages: the original picks in the superseded and in the current
volume, and the picks mapped to the current volume with the rigid and with the non-rigid transform.

It was made with the same averaging, but it needs the superseded versions of all 249 tomograms (127 GB, from the same
2024-04-10 copy). Those aren't distributed here, so `chlamy_position.py` can't rebuild this page.

## Realigned pick lists

Nine of the 12 sets fit the superseded tomograms. For these, `realigned/` has the picks mapped to the current
tomograms. The other three (80S ribosome, clathrin, nucleosome) fit the current tomograms and are not realigned.

| paper | set | rows | rows mapped | tomograms mapped |
|---|---|---|---|---|
| Mol Cell ([10.1101/2024.12.28.630444](https://doi.org/10.1101/2024.12.28.630444)) | `atp.star` | 88,697 | 31,894 | 57 |
| | `microtubule.star` | 14,835 | 297 | 2 |
| | `ps2.star` | 3,111 | 2,132 | 12 |
| | `rubisco.star` | 13,946 | 9,690 | 9 |
| Science ([10.1126/science.ads8738](https://doi.org/10.1126/science.ads8738)) | `atpase.star` | 933 | 933 | 1 |
| | `hsp60.star` | 27 | 27 | 1 |
| | `mitoribosome.star` | 228 | 71 | 11 |
| | `putative_prohibitin.star` | 279 | 279 | 33 |
| | `respirasome.star` | 14,393 | 7,707 | 50 |

**Method.** For each of the 249 replaced tomograms with picks, the superseded volume was registered to the current one
(both bin 4, 7.84 Å per voxel):
1. Cut 64³-voxel blocks of the superseded volume on a grid (48 voxels apart in x and y, 32 in z).
2. Find each block in the current volume by band-passed phase correlation, to a fraction of a voxel.
3. Fit a rigid transform (rotation and translation) to the block positions, weighted by match quality, rejecting
   outliers.

The picks were then mapped with that transform, in unbinned pixels as in the STAR files:
`X_current = R · X_superseded + t`. Their orientations were rotated by the same rotation, `A_current = R · A_superseded`,
where A is RELION's rotation matrix of (`rlnAngleRot`, `rlnAngleTilt`, `rlnAnglePsi`).

**What changed.**
- 162 of the 249 tomograms did not change: the transform moves no point of the volume by more than 0.063 voxel. Rows on
  these tomograms, and on tomograms above 712, are copied unchanged. A row is mapped only if the transform moves some
  point of its volume by more than 0.25 voxel.
- In the other 87 tomograms, the transform moves the volume's corners by up to 85 voxels (66 nm; median 16 voxels).
  The rotation is at most 3.0°. In 39 of the 55 tomograms rotated by more than 0.5°, its axis is within 25° of y, the
  tilt axis.
- After the rigid fit, the block positions of these 87 tomograms differ from the model by 0.27 voxel (median of the
  per-tomogram medians). The worst fits are tomograms 252, 312, 265 and 627, with medians of 1.8–2.6 voxels.
- All other columns, and all other lines of the files, are copied unchanged.

**Evidence.** The per-tomogram averages in [`all_sets.html`](https://uermel.github.io/chlamy_position/all_sets.html) and
in the third column of [`index.html`](https://uermel.github.io/chlamy_position/). The realigned lists were **not**
checked by high-resolution subtomogram averaging.

**Files.**
- `realigned/rigid/<paper>/<set>.star`: the realigned lists. These are the ones used for the CryoET Data Portal.
- `realigned/nonrigid/<paper>/<set>.star`: the same, mapped with the rigid transform plus a smooth deformation field
  fitted to the remaining block offsets. Orientations are rotated by the field's local rotation. For comparison only.
- `realigned/transforms_rigid.tsv`: one row per replaced tomogram with picks. Columns: EMPIAR-11830 number (`tomo`),
  run name, `volume_changed`, the largest shift (`max_displacement_bin4`, bin-4 voxels), the rotation angle, `R00`–`R22`,
  `tx`, `ty`, `tz` (unbinned pixels), and the median residual of the block positions (bin-4 voxels).
- `realign_picks.py`: applies `transforms_rigid.tsv` to a STAR file. For the original lists, it reproduces the files in
  `realigned/rigid/` to within 1e-4 pixel and 1e-5°:
  ```
  python realign_picks.py ChlamyAnnotations/10.1101-2024.12.28.630444/star/atp.star atp_realigned.star
  ```

The registration itself needs the superseded versions of all 249 tomograms, which aren't distributed here.
`transforms_rigid.tsv` holds its result.

## The six tomograms

| EMPIAR-11830 tomogram | run (`rlnTomoMdocName`) | pick set | picks | 80S ribosome picks |
|---|---|---|---|---|
| 433 | 12052022_BrnoKrios_Arctis_grid_newGISc_Position_22 | ATP synthase (`atp.star`) | 901 | 168 |
| 160 | 14042022_BrnoKrios_Arctis_grid5_Position_1 | ATP synthase (`atp.star`) | 1274 | 227 |
| 272 | 15042022_BrnoKrios_Arctis_grid9_Position_76 | ATP synthase (`atp.star`) | 407 | 200 |
| 455 | 12052022_BrnoKrios_Arctis_grid_newGISc_Position_43 | ATP synthase (`atp.star`) | 590 | 120 |
| 679 | 17072022_BrnoKrios_Arctis_p3ar_grid_Position_68 | Photosystem II (`ps2.star`) | 220 | none |
| 348 | 27042022_BrnoKrios_Arctis_grid9_hGIS_Position_9 | Rubisco (`rubisco.star`) | 819 | none |

## Data

- **Current tomograms:** `https://ftp.ebi.ac.uk/empiar/world_availability/11830/data/cryocare_bin4/<n>.mrc`
  (32-bit floats, 1024 × 1024 × 512, 7.84 Å per voxel).
- **Superseded tomograms:** the same files as EMPIAR served them before February 2025, in the depositors' 8-bit
  format (MRC mode 0), from a copy made on 2024-04-10.
- **Picks:** STAR files of the Mol Cell paper
  ([doi 10.1101/2024.12.28.630444](https://doi.org/10.1101/2024.12.28.630444)) in
  `10.1101-2024.12.28.630444/star/` of ChlamyAnnotations, commit `1a1a57648219232216cc2662921dc3ea3f57bdfb`.
  The script selects the picks of tomogram 433 by `rlnTomoName = tomo_0433`. Coordinates are in unbinned pixels
  (1.96 Å); the script divides them by 4.

## How the averages are made

For every pick, the script cuts a 48-voxel box (38 nm) out of the tomogram. It rotates the box into a common frame
with the pick's Euler angles (`rlnAngleRot`, `rlnAngleTilt`, `rlnAnglePsi`) and averages all boxes.

The rotation follows RELION's convention: the particle is the reference rotated by A = R(rot, tilt, psi) (ZYZ). So
the reference point r lies at `pick + A·r` in the tomogram.

Each box's grey levels are scaled by the mean and standard deviation of the whole tomogram. The page shows the central
5 planes of the average as XY (top) and XZ (side) views. Picks that sit on their particles average to the particle;
picks that miss average to a blur.
