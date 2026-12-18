#!/usr/bin/env python3
# /// script
# requires-python = ">=3.9"
# dependencies = ["numpy", "scipy", "pillow"]
# ///
"""
Do the ChlamyAnnotations picks fit the superseded or the current EMPIAR-11830 tomograms?

In February 2025, EMPIAR-11830 replaced its cryo-CARE bin-4 tomograms numbered 1-712, because they had been
reconstructed with outdated tilt-series alignments. Some pick sets in the ChlamyAnnotations GitHub repository line
up with the old (superseded) tomograms, not the current ones. This script shows it for six tomograms:

  1. download the pick lists (STAR files) from GitHub, at a fixed commit;
  2. download the current tomograms from EMPIAR-11830 (EBI);
  3. check all tomograms against their checksums. EMPIAR no longer serves the superseded tomograms, so download
     them from Google Drive (SUPERSEDED_URL below) and put them in data/superseded/;
  4. for each tomogram, average the picked particles in both versions and cut a few sections through both. The page
     also shows the picks realigned to the current tomograms (realigned/rigid/ in this repository, made with
     realign_picks.py), averaged and drawn on the current tomogram;
  5. write everything into one self-contained web page, docs/index.html.

Picks that sit on their particles average to a clear particle; picks that miss average to a blur.

Usage:
    pip install numpy scipy pillow
    python chlamy_position.py                    # data in ./data, page in ./docs/index.html
    python chlamy_position.py --data /scratch/chlamy

The current tomograms are 2.1 GB each (13 GB in total). EBI is slow, often about 1 MB/s per connection, so the
download can take a few hours. It resumes where it stopped if interrupted.
"""

import argparse
import base64
import datetime
import hashlib
import html
import http.client
import io
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
from PIL import Image
from scipy.ndimage import map_coordinates

from realign_picks import read_transforms

# ----------------------------------------------------------------------------------------------------------------------
# Settings
# ----------------------------------------------------------------------------------------------------------------------

# Pick lists: STAR files of the Mol Cell paper (doi 10.1101/2024.12.28.630444) in the ChlamyAnnotations repository.
GITHUB_REPO = "Chromatin-Structure-Rhythms-Lab/ChlamyAnnotations"
GITHUB_COMMIT = "1a1a57648219232216cc2662921dc3ea3f57bdfb"
STAR_FOLDER = "10.1101-2024.12.28.630444/star"

# The same picks, realigned to the current tomograms, and the rigid transform of each replaced tomogram (this repository).
HERE = Path(__file__).resolve().parent
REALIGNED_FOLDER = HERE / "realigned" / "rigid" / "10.1101-2024.12.28.630444"
TRANSFORMS = HERE / "realigned" / "transforms_rigid.tsv"

# Superseded tomograms: EMPIAR no longer serves them. Download them from this Google Drive folder into data/superseded/.
SUPERSEDED_URL = "https://drive.google.com/drive/folders/11xgO_aDBLiDtDK77W50SY8zuPm9bqN7E"

# Current tomograms: EMPIAR-11830 cryo-CARE bin 4 (7.84 A per voxel, 1024 x 1024 x 512, 32-bit floats).
EMPIAR_URL = "https://ftp.ebi.ac.uk/empiar/world_availability/11830/data/cryocare_bin4/{number}.mrc"

# STAR coordinates are in unbinned pixels (1.96 A); the tomograms are binned by 4.
BINNING = 4

# The particles. "radius" is the circle size on the sections, in bin-4 voxels.
PARTICLES = {
    "atp": {"name": "ATP synthase", "star": "atp.star", "radius": 6},
    "ps2": {"name": "Photosystem II", "star": "ps2.star", "radius": 8},
    "rubisco": {"name": "Rubisco", "star": "rubisco.star", "radius": 7},
    "ribosome80s": {"name": "80S ribosome", "star": "ribosome80s.star", "radius": 14},
}

# The 80S ribosome picks line up with the current tomograms. They are the control: their averages behave the
# opposite way.
CONTROL = "ribosome80s"

# The six tomograms (EMPIAR number) and the pick set shown on each.
TOMOGRAMS = [(433, "atp"), (160, "atp"), (272, "atp"), (455, "atp"), (679, "ps2"), (348, "rubisco")]

# SHA-256 of the tomograms used for the published page (checked on 2026-12-15).
SHA256 = {
    "current": {
        433: "a06281d2bdf50c25ec5e4506c44a5967706a420170afbf5d36c9f807910c2081",
        160: "8c4994f0cd764fc2068908f7617d99436a3706b4913a31e7145b08caa6090ddb",
        272: "dbeac5029e7645509962435ca2c17a14a5232738ebd61925e610aa10fe6d6aff",
        455: "eec0f0912a10ffedeaf9a3d579421a1a1cac9502b22cb33924c1058d290660b1",
        679: "44fb0c1212aa27f70926a0a14dcc03d45c8674c0389b04833cd44f97735c29ea",
        348: "6033a97b500f33e8fbb6da95885aa0bc2514e68d5d6d0ff1623b23465beb38b1",
    },
    "superseded": {
        433: "cbc9bebf4aec9683d03a70bd0f463341bf3788dfe414d6c71b0c3c07d05c0fa3",
        160: "8071221534bf5dfa536102752c355caf3c106f3555078628362aa52e36b25456",
        272: "fe470b5895d126d16fbe471a21c84355a050642fa526d0a6fee9d66b16805f0b",
        455: "3c13fec14b7c7777c0de7a4a9bbb255e44cbc33bd0e0b3067f61df077ef4da47",
        679: "613defd78a2f4a1f45b340d73070158826e400f92ec2f75aa8c1ad32cada3830",
        348: "c37f987594419b0c2dc5dcf24d3169ff17a7920421c8683831cbe716c98407f7",
    },
}

BOX = 48  # edge of the averaged subvolumes, in voxels (38 nm)
CROP = 256  # edge of the section crops, in voxels (200 nm)
SECTION_SLICES = 3  # each section is the mean of this many slices
USER_AGENT = "chlamy-position/1.0"
REPO_URL = "https://github.com/uermel/chlamy_position"


# ----------------------------------------------------------------------------------------------------------------------
# Steps 1 and 2: downloads
# ----------------------------------------------------------------------------------------------------------------------


def download_star(name, folder):
    """Download one STAR file from GitHub (at GITHUB_COMMIT) into folder, unless it is already there."""
    path = folder / name
    if path.exists():
        return
    url = f"https://raw.githubusercontent.com/{GITHUB_REPO}/{GITHUB_COMMIT}/{STAR_FOLDER}/{name}"
    with urlopen(Request(url, headers={"User-Agent": USER_AGENT}), timeout=120) as response:
        data = response.read()
    if len(data) != int(response.headers["Content-Length"]):
        raise RuntimeError(f"incomplete download of {url}; run again")
    folder.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    print(f"  {name}: {len(data) / 1e6:.1f} MB")


def download_tomogram(number, folder):
    """Download one current tomogram from EBI into folder, unless it is already there.

    EBI drops long downloads now and then, so the file is fetched into <number>.mrc.part and every new attempt
    continues where the previous one stopped (an HTTP "Range" request)."""
    path = folder / f"{number}.mrc"
    if path.exists():
        return
    folder.mkdir(parents=True, exist_ok=True)
    url = EMPIAR_URL.format(number=number)
    part = folder / f"{number}.mrc.part"
    total = None  # file size; the server tells us with its first answer
    for attempt in range(1, 61):
        have = part.stat().st_size if part.exists() else 0
        if have == total:
            break
        try:
            request = Request(url, headers={"User-Agent": USER_AGENT, "Range": f"bytes={have}-"})
            with urlopen(request, timeout=120) as response:
                # The answer starts with a header like "Content-Range: bytes 1000-2147484671/2147484672".
                first, total = content_range(response.headers.get("Content-Range"))
                if first != have:
                    raise OSError(f"server sent data from byte {first}, not {have}")
                next_report = have + 500_000_000  # print progress every 0.5 GB
                with open(part, "ab") as out:
                    while chunk := response.read(1 << 20):
                        # On a broken connection EBI sometimes sends an error message instead of data.
                        if b"<Error>" in chunk:
                            raise OSError("server sent an error message instead of data")
                        out.write(chunk)
                        if out.tell() >= next_report:
                            print(f"  {number}.mrc: {out.tell() / 1e9:.1f} of {total / 1e9:.1f} GB")
                            next_report += 500_000_000
        except HTTPError as error:
            if error.code == 416 and have > 0:  # "range not satisfiable": the .part file is already complete
                total = have
                break
            print(f"  {number}.mrc: HTTP error {error.code}, trying again")
            time.sleep(min(10 * attempt, 60))
        except (OSError, http.client.HTTPException) as error:
            print(f"  {number}.mrc: connection dropped ({error}), continuing")
            time.sleep(min(10 * attempt, 60))
    else:
        raise RuntimeError(f"could not download {url}; run again to continue")
    part.rename(path)
    print(f"  {number}.mrc: done")


def content_range(header):
    """(first byte, file size) from a Content-Range header such as 'bytes 1000-1999/2000'."""
    if not header or not header.startswith("bytes "):
        raise OSError("server did not answer with part of the file")
    span, size = header[len("bytes ") :].split("/")
    return int(span.split("-")[0]), int(size)


# ----------------------------------------------------------------------------------------------------------------------
# Step 3: checksums
# ----------------------------------------------------------------------------------------------------------------------


def sha256_of(path):
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(8 << 20):
            digest.update(chunk)
    return digest.hexdigest()


def check_tomograms(data):
    """Compare every tomogram with the checksum of the version used for the published page."""
    missing = [n for n, _ in TOMOGRAMS if not (data / "superseded" / f"{n}.mrc").exists()]
    if missing:
        sys.exit(
            f"Missing superseded tomograms: {', '.join(f'{n}.mrc' for n in missing)}.\n"
            f"EMPIAR no longer serves them. Download them from {SUPERSEDED_URL}\n"
            f"and put them in {data / 'superseded'}/."
        )
    for version in ("superseded", "current"):
        for number, _ in TOMOGRAMS:
            path = data / version / f"{number}.mrc"
            if sha256_of(path) == SHA256[version][number]:
                print(f"  {version} {number}.mrc: OK")
            elif version == "superseded":
                sys.exit(f"{path} is not the expected file (SHA-256 differs).")
            else:
                print(
                    f"  WARNING: {path} differs from the file used on 2026-12-15. Either EMPIAR changed it since, "
                    f"or the download is damaged (delete it and run again)."
                )


# ----------------------------------------------------------------------------------------------------------------------
# Step 4: reading the data, averaging, sections
# ----------------------------------------------------------------------------------------------------------------------


def read_mrc(path):
    """Open an MRC file as an array volume[z, y, x], read from disk only where it is used."""
    header = np.fromfile(path, dtype="<i4", count=256)
    nx, ny, nz, mode = (int(v) for v in header[:4])
    extended_header = int(header[23])
    dtype = {0: np.int8, 2: np.float32}[mode]  # superseded files: 8-bit (mode 0); current files: 32-bit (mode 2)
    return np.memmap(path, dtype=dtype, mode="r", offset=1024 + extended_header, shape=(nz, ny, nx))


def read_star(path):
    """The rows of a STAR file as a list of dicts {column name: value}."""
    columns, rows = [], []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line.startswith("_rln"):
            columns.append(line.split()[0][1:])  # "_rlnCoordinateX #1" -> "rlnCoordinateX"
        elif line and columns and not line.startswith(("#", "data_", "loop_")):
            rows.append(dict(zip(columns, line.split())))
    return rows


def picks_on(rows, number):
    """Positions (x, y, z in bin-4 voxels), angles (rot, tilt, psi in degrees) and run names of the picks on one
    tomogram. In the STAR files, tomogram 433 is called tomo_0433."""
    rows = [r for r in rows if r["rlnTomoName"] == f"tomo_{number:04d}"]
    positions = np.array([[float(r[f"rlnCoordinate{c}"]) / BINNING for c in "XYZ"] for r in rows]).reshape(-1, 3)
    angles = np.array([[float(r[f"rlnAngle{a}"]) for a in ("Rot", "Tilt", "Psi")] for r in rows]).reshape(-1, 3)
    return positions, angles, sorted({r["rlnTomoMdocName"] for r in rows})


def rotation_matrix(rot, tilt, psi):
    """RELION's rotation matrix A for the Euler angles (rot, tilt, psi) in degrees (ZYZ convention).

    RELION's convention: the particle is the reference rotated by A. A point r of the reference (an x, y, z vector
    from the particle centre) lies at  centre + A @ r  in the tomogram."""
    a, b, g = np.radians([rot, tilt, psi])
    ca, sa, cb, sb, cg, sg = np.cos(a), np.sin(a), np.cos(b), np.sin(b), np.cos(g), np.sin(g)
    return np.array(
        [
            [cg * cb * ca - sg * sa, cg * cb * sa + sg * ca, -cg * sb],
            [-sg * cb * ca - cg * sa, -sg * cb * sa + cg * ca, sg * sb],
            [sb * ca, sb * sa, cb],
        ]
    )


def average_picks(volume, positions, angles):
    """Average BOX^3 subvolumes at the picks, each rotated into the reference frame with its STAR angles.

    Returns the average (indexed z, y, x) and the number of picks used. Picks too close to the edge of the
    tomogram are left out."""
    sample = np.asarray(volume[::8, ::8, ::8], dtype=np.float32)  # every 8th voxel, to normalise the grey levels
    mean, std = sample.mean(), sample.std()
    half = BOX // 2
    # The reference points r: a BOX^3 grid around the particle centre, as rows x, y, z.
    z, y, x = np.mgrid[-half:half, -half:half, -half:half]
    grid = np.stack([x.ravel(), y.ravel(), z.ravel()])
    # Cut out a cube around each pick that is big enough for the rotated box.
    reach = int(np.ceil(half * np.sqrt(3))) + 2
    width = 2 * reach + 2
    depth, height, length = volume.shape
    total, used = np.zeros(BOX**3), 0
    for (cx, cy, cz), (rot, tilt, psi) in zip(positions, angles):
        x0, y0, z0 = int(cx) - reach, int(cy) - reach, int(cz) - reach
        if min(x0, y0, z0) < 0 or x0 + width > length or y0 + width > height or z0 + width > depth:
            continue
        cube = (np.asarray(volume[z0 : z0 + width, y0 : y0 + width, x0 : x0 + width], dtype=np.float32) - mean) / std
        # Where each reference point lies, in coordinates of the cube:
        points = rotation_matrix(rot, tilt, psi) @ grid + np.array([[cx - x0], [cy - y0], [cz - z0]])
        # Read the cube at those points (linear interpolation). The cube is indexed z, y, x, hence points[::-1].
        total += map_coordinates(cube, points[::-1], order=1, mode="nearest")
        used += 1
    return (total / max(used, 1)).reshape(BOX, BOX, BOX), used


def central_views(average):
    """Top view (XY) and side view (XZ) of an average: the mean of its 5 central planes, with y or z pointing up."""
    c = BOX // 2
    top = average[c - 2 : c + 3].mean(axis=0)[::-1]
    side = average[:, c - 2 : c + 3, :].mean(axis=1)[::-1]
    return top, side


def busiest_sections(positions, radius, depth, how_many):
    """The z sections with the most picks (centres within 0.6 radius), at least 40 sections apart."""
    counts = np.array([np.sum(np.abs(positions[:, 2] - z) <= 0.6 * radius) for z in range(depth)])
    chosen = []
    for z in np.argsort(-counts, kind="stable"):
        if all(abs(int(z) - other) >= 40 for other in chosen):
            chosen.append(int(z))
        if len(chosen) == how_many:
            break
    return chosen


def busiest_crop(positions, z, radius, length, height):
    """Lower-left corner (x0, y0) of a CROP x CROP window around the pick with the most neighbours near section z."""
    near = positions[np.abs(positions[:, 2] - z) <= radius]
    if len(near) == 0:
        return (length - CROP) // 2, (height - CROP) // 2
    reach = CROP * 0.4
    neighbours = [np.sum((np.abs(near[:, 0] - x) < reach) & (np.abs(near[:, 1] - y) < reach)) for x, y, _ in near]
    x, y, _ = near[int(np.argmax(neighbours))]
    return int(np.clip(x - CROP / 2, 0, length - CROP)), int(np.clip(y - CROP / 2, 0, height - CROP))


def section(volume, z):
    """Mean of SECTION_SLICES slices centred on z."""
    z0 = int(np.clip(z - SECTION_SLICES // 2, 0, volume.shape[0] - SECTION_SLICES))
    return np.asarray(volume[z0 : z0 + SECTION_SLICES], dtype=np.float32).mean(axis=0)


# ----------------------------------------------------------------------------------------------------------------------
# Step 5: images and the web page
# ----------------------------------------------------------------------------------------------------------------------


def to_uint8(image, clip):
    """Grey levels 0-255, with clip percent of the pixels saturated at either end."""
    low, high = np.percentile(image, [clip, 100 - clip])
    return np.clip((image - low) / (high - low + 1e-9) * 255, 0, 255).astype(np.uint8)


def embedded_image(image, scale, fmt, clip):
    """The image, enlarged by scale, as a data: URL for an <img> tag."""
    picture = Image.fromarray(to_uint8(image, clip))
    picture = picture.resize((image.shape[1] * scale, image.shape[0] * scale), Image.LANCZOS)
    buffer = io.BytesIO()
    if fmt == "jpeg":
        picture.save(buffer, "JPEG", quality=88)
    else:
        picture.save(buffer, "PNG", optimize=True)
    return f"data:image/{fmt};base64," + base64.b64encode(buffer.getvalue()).decode()


def circles_svg(positions, radius, z, x0, y0, css_class):
    """SVG circles for the picks within radius of section z, in the coordinates of the crop at (x0, y0).
    A pick further from the section gets a smaller circle (the particle's cross-section)."""
    svg = []
    for x, y, pz in positions:
        dz = abs(pz - z)
        if dz > radius:
            continue
        r = max(2.0, np.sqrt(radius**2 - dz**2))
        cx, cy = x - x0 + 0.5, (y0 + CROP - 1 - y) + 0.5  # the crop is shown with y pointing up
        if -r < cx < CROP + r and -r < cy < CROP + r:
            svg.append(f'<circle class="{css_class}" cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}"/>')
    return "".join(svg)


def label(key):
    """Particle name with the colour underline of its circles."""
    css_class = "ctrl" if key == CONTROL else "set"
    prefix = "control: " if key == CONTROL else ""
    return f'<span class="k {css_class}">{prefix}{html.escape(PARTICLES[key]["name"])}</span>'


def average_row(key, versions):
    """HTML: the average of the picks of one set in each version, top and side view.
    versions: a list of (title, volume, positions, angles)."""
    groups, counts = [], []
    for title, volume, positions, angles in versions:
        average, used = average_picks(volume, positions, angles)
        counts.append(str(used))
        top, side = central_views(average)
        cells = "".join(
            f'<figure class="avg"><img src="{embedded_image(view, 4, "png", 0.5)}" alt="{name}">'
            f"<figcaption>{name}</figcaption></figure>"
            for view, name in ((top, "XY"), (side, "XZ"))
        )
        groups.append(f'<div class="avggrp"><div class="avglab">{title}</div>{cells}</div>')
    used = counts[0] if len(set(counts)) == 1 else " / ".join(counts)  # picks near the edge are left out
    return (
        f'<div class="avgrow"><div class="pairhead">{label(key)}, average of {used} picks</div>{"".join(groups)}</div>'
    )


def section_pair(key, panels):
    """HTML: sections through the tomograms, with the picks as circles.
    panels: a list of (title, volume, z, x0, y0, overlay); the first one names the place in the heading."""
    _, _, z, x0, y0, _ = panels[0]
    where = f"section {z} (average of {SECTION_SLICES}), x {x0}–{x0 + CROP - 1}, y {y0}–{y0 + CROP - 1}"
    figures = []
    for title, volume, pz, px, py, overlay in panels:
        crop = section(volume, pz)[py : py + CROP, px : px + CROP][::-1]  # y pointing up, as in 3dmod
        place = (
            ""
            if (pz, px, py) == (z, x0, y0)
            else f'<br><span class="muted">section {pz}, x {px}–{px + CROP - 1}, y {py}–{py + CROP - 1}</span>'
        )
        figures.append(
            f'<figure><div class="im"><img src="{embedded_image(crop, 2, "jpeg", 1.0)}" alt="{title}">'
            f'<svg viewBox="0 0 {CROP} {CROP}" preserveAspectRatio="none">{overlay}</svg></div>'
            f"<figcaption><b>{title}</b>{place}</figcaption></figure>"
        )
    return f'<div class="pair"><div class="pairhead">{label(key)} picks · <span class="muted">{where}</span></div>{"".join(figures)}</div>'


def mapped_crop(transform, z, x0, y0, depth, height, length):
    """Section and crop corner in the current tomogram that show the place of crop (z, x0, y0) of the superseded one.
    The transform maps unbinned pixels; the crop centre is mapped and the crop is kept inside the volume."""
    R, t = transform
    centre = (R @ (np.array([x0 + CROP / 2, y0 + CROP / 2, z]) * BINNING) + t) / BINNING
    return (
        int(np.clip(round(centre[2]), 0, depth - 1)),
        int(np.clip(round(centre[0] - CROP / 2), 0, length - CROP)),
        int(np.clip(round(centre[1] - CROP / 2), 0, height - CROP)),
    )


def tomogram_section(number, key, data, stars, realigned, transforms):
    """HTML for one tomogram: averages of its picks and the control picks, and three sections.
    Each shows the superseded tomogram, the current one, and the current one with the realigned picks."""
    old, new = (read_mrc(data / version / f"{number}.mrc") for version in ("superseded", "current"))
    depth, height, length = new.shape
    positions, angles, runs = picks_on(stars[key], number)
    new_positions, new_angles, _ = picks_on(realigned[key], number)
    control_positions, control_angles, _ = picks_on(stars[CONTROL], number)
    radius, control_radius = PARTICLES[key]["radius"], PARTICLES[CONTROL]["radius"]
    now, fixed = "current (EMPIAR now)", "current, realigned picks"

    parts = [
        average_row(
            key,
            [
                ("superseded", old, positions, angles),
                (now, new, positions, angles),
                (fixed, new, new_positions, new_angles),
            ],
        )
    ]
    if len(control_positions):  # the control picks fit the current tomograms and are not realigned
        parts.append(
            average_row(
                CONTROL,
                [("superseded", old, control_positions, control_angles), (now, new, control_positions, control_angles)],
            )
        )

    def overlay(set_positions, z, x0, y0):
        return circles_svg(set_positions, radius, z, x0, y0, "set") + circles_svg(
            control_positions, control_radius, z, x0, y0, "ctrl"
        )

    def panels(z, x0, y0):
        z1, x1, y1 = mapped_crop(transforms[number], z, x0, y0, depth, height, length)
        return [
            ("superseded", old, z, x0, y0, overlay(positions, z, x0, y0)),
            (now, new, z, x0, y0, overlay(positions, z, x0, y0)),
            (fixed, new, z1, x1, y1, overlay(new_positions, z1, x1, y1)),
        ]

    for z in busiest_sections(positions, radius, depth, how_many=2):
        x0, y0 = busiest_crop(positions, z, radius, length, height)
        parts.append(section_pair(key, panels(z, x0, y0)))
    if len(control_positions):
        z = busiest_sections(control_positions, control_radius, depth, how_many=1)[0]
        x0, y0 = busiest_crop(control_positions, z, control_radius, length, height)
        parts.append(section_pair(CONTROL, panels(z, x0, y0)))

    name = html.escape(PARTICLES[key]["name"])
    github = f"https://github.com/{GITHUB_REPO}/blob/{GITHUB_COMMIT}/{STAR_FOLDER}/"
    star_links = " and ".join(
        f'<a href="{github}{f}">{f}</a>' for f in (PARTICLES[key]["star"], PARTICLES[CONTROL]["star"])
    )
    fixed_link = f"{REPO_URL}/blob/main/realigned/rigid/{REALIGNED_FOLDER.name}/{PARTICLES[key]['star']}"
    counts = f"{len(positions)} {name} picks · " + (
        f"{len(control_positions)} 80S ribosome picks" if len(control_positions) else "no 80S ribosome picks"
    )
    url = EMPIAR_URL.format(number=number)
    return f"""
<section id="t{number}">
  <h2>{name} · tomogram {number}</h2>
  <p class="muted">{html.escape(", ".join(runs))} · {counts}</p>
  <p class="src">Current volume: <a href="{url}">{url}</a> · picks: {star_links}
  (rows with <code>rlnTomoName = tomo_{number:04d}</code>) · realigned picks:
  <a href="{fixed_link}">realigned/rigid/{REALIGNED_FOLDER.name}/{PARTICLES[key]["star"]}</a></p>
  {"".join(parts)}
</section>"""


PAGE = """<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>ChlamyAnnotations picks on superseded and current EMPIAR-11830 tomograms</title>
<style>
:root { --surface: #ffffff; --border: #d9d9d9; --text: #191919; --text-2: #5f5f5f; --link: #1f6fd1;
  --set: #ffd400; --ctrl: #22d3ee; }
@media (prefers-color-scheme: dark) {
  :root { color-scheme: dark; --surface: #191919; --border: #3a3a3a; --text: #efefef; --text-2: #a3a3a3; --link: #5aa2f0; }
}
* { box-sizing: border-box; }
body { margin: 0; font: 15px/1.5 system-ui, -apple-system, "Segoe UI", sans-serif; background: var(--surface); color: var(--text); }
a { color: var(--link); }
.wrap { max-width: 1180px; margin: 0 auto; padding: 18px 20px 60px; }
h1 { font-size: 22px; margin: 0 0 8px; }
h2 { font-size: 18px; margin: 0 0 2px; }
p { margin: 6px 0; }
.muted { color: var(--text-2); }
.src { font-size: 13px; color: var(--text-2); overflow-wrap: anywhere; }
.intro p, .intro li { max-width: 980px; }
.toc { position: sticky; top: 0; z-index: 3; background: var(--surface); border-bottom: 1px solid var(--border); padding: 8px 0; font-size: 14px; display: flex; flex-wrap: wrap; gap: 6px 14px; align-items: center; }
.toc label { margin-left: auto; cursor: pointer; }
section { border-top: 1px solid var(--border); padding-top: 18px; margin-top: 22px; scroll-margin-top: 80px; }
.pair { display: grid; grid-template-columns: repeat(3, 1fr); gap: 10px; margin: 14px 0; }
.pairhead { grid-column: 1 / -1; font-size: 14px; }
figure { margin: 0; }
.im { position: relative; aspect-ratio: 1; background: #000; border-radius: 4px; overflow: hidden; }
.im img, .im svg { position: absolute; inset: 0; width: 100%; height: 100%; display: block; }
figcaption { font-size: 13px; margin-top: 3px; }
circle { fill: none; vector-effect: non-scaling-stroke; }
circle.set { stroke: var(--set); stroke-width: 2; }
circle.ctrl { stroke: var(--ctrl); stroke-width: 2; stroke-dasharray: 6 4; }
body.nocircles svg { display: none; }
.k { font-weight: 600; padding: 0 2px; border-bottom: 3px solid; }
.k.set { border-color: var(--set); }
.k.ctrl { border-color: var(--ctrl); border-bottom-style: dashed; }
.avgrow { display: flex; flex-wrap: wrap; gap: 10px 26px; align-items: flex-start; margin: 12px 0; }
.avgrow .pairhead { flex-basis: 100%; }
.avggrp { display: grid; grid-template-columns: auto auto; gap: 0 6px; align-items: start; }
.avglab { grid-column: 1 / -1; font-size: 13px; color: var(--text-2); }
figure.avg img { width: 150px; height: 150px; display: block; border-radius: 4px; }
figure.avg figcaption { text-align: center; color: var(--text-2); }
@media (max-width: 900px) { .pair { grid-template-columns: 1fr; } figure.avg img { width: 120px; height: 120px; } }
</style>
</head>
<body>
<div class="wrap">
<div class="intro">
  <h1>ChlamyAnnotations picks on the superseded and the current EMPIAR-11830 tomograms</h1>
  <p>In February 2025, EMPIAR-11830 replaced its cryo-CARE bin-4 tomograms numbered 1–712. They had been reconstructed
  with outdated tilt-series alignments. Some pick sets in the <a href="https://github.com/{{REPO}}">ChlamyAnnotations</a>
  GitHub repository line up with the superseded tomograms, not the current ones. This page shows six tomograms where this is
  clear. For each, the same picks are drawn on the superseded volume and on the current one. The third column shows the
  picks after realignment to the current tomograms.</p>
  <ul>
    <li><b>Average of all picks:</b> 48-voxel subvolumes cut at every pick, rotated into a common frame with the
    orientations in the STAR file (<code>rlnAngleRot</code>, <code>rlnAngleTilt</code>, <code>rlnAnglePsi</code>, RELION
    convention) and averaged. XY and XZ show the central 5 planes of that frame. Picks that sit on their particles average
    to the particle; picks that miss average to a blur.</li>
    <li><b>Sections:</b> 3-slice averages, 256 × 256 voxels (200 nm), shown at 2× with y up, as in 3dmod. Circles mark picks
    within the particle radius of the section, smaller the further away they are.</li>
    <li><b>Control:</b> <span class="k ctrl">80S ribosome</span> picks from the same repository, on the same tomograms.
    They line up with the current volumes, so their averages behave the opposite way.</li>
    <li><b>Current, realigned picks:</b> the picks mapped from the superseded to the current tomogram with a rigid
    transform (rotation and translation, orientations rotated by the same rotation), found by registering the two
    volumes. Its sections show the place in the current tomogram that the transform maps the crop to. The 80S ribosome
    picks are not realigned. Files and method: <a href="{{REPO_URL}}">{{REPO_URL}}</a>; all pick sets:
    <a href="all_sets.html">all_sets.html</a>.</li>
  </ul>
</div>
<nav class="toc">{{TOC}} <label><input type="checkbox" id="circ" checked> show circles</label></nav>
{{SECTIONS}}
</div>
<script>
document.getElementById("circ").onchange = (e) => document.body.classList.toggle("nocircles", !e.target.checked);
</script>
</body>
</html>
"""


# ----------------------------------------------------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------------------------------------------------


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--data", default="data", help="folder for downloads and the superseded tomograms (default: data)"
    )
    parser.add_argument("--out", default="docs/index.html", help="the web page to write (default: docs/index.html)")
    parser.add_argument("--parallel", type=int, default=3, help="tomograms downloaded at the same time (default: 3)")
    args = parser.parse_args()
    data = Path(args.data)

    print("1. Pick lists from GitHub")
    star_names = sorted({PARTICLES[key]["star"] for _, key in TOMOGRAMS} | {PARTICLES[CONTROL]["star"]})
    for name in star_names:
        download_star(name, data / "star")

    print("2. Current tomograms from EMPIAR-11830 (EBI)")
    with ThreadPoolExecutor(args.parallel) as pool:
        list(pool.map(lambda number: download_tomogram(number, data / "current"), [n for n, _ in TOMOGRAMS]))

    print("3. Checksums")
    check_tomograms(data)

    print("4. Averages and sections")
    stars = {key: read_star(data / "star" / PARTICLES[key]["star"]) for key in {k for _, k in TOMOGRAMS} | {CONTROL}}
    realigned = {key: read_star(REALIGNED_FOLDER / PARTICLES[key]["star"]) for key in {k for _, k in TOMOGRAMS}}
    transforms = read_transforms(TRANSFORMS)
    sections = []
    for number, key in TOMOGRAMS:
        sections.append(tomogram_section(number, key, data, stars, realigned, transforms))
        print(f"  tomogram {number}: done")

    print("5. Web page")
    toc = " · ".join(f'<a href="#t{n}">{html.escape(PARTICLES[k]["name"])} · tomogram {n}</a>' for n, k in TOMOGRAMS)
    page = PAGE.replace("{{REPO}}", GITHUB_REPO).replace("{{REPO_URL}}", REPO_URL).replace("{{TOC}}", toc)
    page = page.replace("{{SECTIONS}}", "".join(sections))
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page)
    print(f"  {out} ({out.stat().st_size / 1e6:.1f} MB), {datetime.date.today()}")


if __name__ == "__main__":
    main()
