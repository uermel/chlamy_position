# Do the ChlamyAnnotations picks fit the superseded or the current EMPIAR-11830 tomograms?

In February 2025, EMPIAR-11830 replaced its cryo-CARE bin-4 tomograms numbered 1–712. They had been reconstructed
with outdated tilt-series alignments. Some pick sets in the
[ChlamyAnnotations](https://github.com/Chromatin-Structure-Rhythms-Lab/ChlamyAnnotations) repository line up with the
superseded tomograms, not the current ones.

The page [`docs/index.html`](docs/index.html) shows this for six tomograms. For each one it shows:
- the average of all picks in both versions;
- sections through both versions with the picks drawn on them;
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
4. computes the averages and sections;
5. writes `docs/index.html`.

EBI is slow, often about 1 MB/s per connection, so the download can take a few hours. Run the script again after an
interruption and the download continues where it stopped. With all files present, the rest takes about two minutes.

## All sets

[`docs/all_sets.html`](docs/all_sets.html) shows the same oriented averages for all 12 pick sets in ChlamyAnnotations.
It covers every replaced tomogram that has picks of a set: 419 set–tomogram pairs on 249 tomograms, superseded vs
current, without sections.

It was made with the same averaging, but it needs the superseded versions of all 249 tomograms (127 GB, from the same
2024-04-10 copy). Those aren't distributed here, so `chlamy_position.py` can't rebuild this page.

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
