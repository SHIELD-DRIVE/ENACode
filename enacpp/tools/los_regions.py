#!/usr/bin/env python3
"""The regions along chosen lines of sight, picked by a box on the sky in ecliptic J2000 (as on the maps of
ena_plot.py), and sky maps of the region-2 path length.

    python3 enacpp/tools/los_regions.py REGIONS.dat --lon 120 150 --lat 30 75 --window 2 800
    python3 enacpp/tools/los_regions.py REGIONS.dat --lon 120 150 --lat 30 75 --window 2 800 \\
        --compare REGIONS_ORIGINAL.dat --map region2_maps.h5

REGIONS.dat: a file of ena_regions written with --all-radii (the regions as ena_run reads them, e.g. from the
_topomhd boundaries files, with heliosheath_gap_cells applied). --compare: the same snapshot from the original
boundaries files (a second ena_regions run with a configuration that points at them): then every region-2 cell
of the first file that is region 3/6 in the second is counted as "from the topology rewrite".
--lon LON1 LON2 --lat LAT1 LAT2: the box, ecliptic degrees, as the map labels (longitude -180..180 or 0..360;
LON1 > LON2 is fine, the box runs from the smaller to the larger). --window R_LOWER R_UPPER: the integration
window of the run (AU), where region-2 cells emit with [region2_spectrum].

For every line of sight whose cell centre lies in the box: its regions along r as runs ("3: 92-150 AU"), the
region-2 path length inside the window, and (with --compare) how much of it comes from the topology rewrite.
--map FILE.h5 writes, for every line of sight, region2_path_au (region-2 path inside the window),
region2_first_r_au (the first region-2 radius, 0 if none), region1_path_au, and with --compare
region2_from_topology_au, in the layout of the flux files, so that ena_plot.py draws them:
    python3 enacpp/tools/ena_plot.py region2_maps.h5 --component region2_path_au --view tail
Needs numpy (and h5py for --map). Uses the sky rotation of ena_plot.py (same folder).
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ena_plot  # noqa: E402  (the frame rotation and helpers)


def read_regions(path):
    """ena_regions file -> theta values, phi values, r values, region[theta][phi][r]."""
    rows = []
    with open(path) as f:
        for ln in f:
            if not ln or ln[0] in "#TVZ":
                continue
            p = ln.split()
            if len(p) != 11:
                continue
            rows.append((float(p[3]), float(p[4]), float(p[5]), int(p[6])))
    a = np.array(rows)
    a = a[a[:, 0] < 179.999]  # drop the row repeated at theta = 180 deg (it closes the grid in Tecplot)
    th, ph, r = np.unique(a[:, 0]), np.unique(a[:, 1]), np.unique(a[:, 2])
    reg = np.zeros((th.size, ph.size, r.size), dtype=int)
    it, ip, ir = np.searchsorted(th, a[:, 0]), np.searchsorted(ph, a[:, 1]), np.searchsorted(r, a[:, 2])
    reg[it, ip, ir] = a[:, 3].astype(int)
    return th, ph, r, reg


def runs(r, codes):
    """[(code, r_first, r_last)] for the runs of equal codes along r."""
    out, k0 = [], 0
    for k in range(1, len(codes) + 1):
        if k == len(codes) or codes[k] != codes[k0]:
            out.append((int(codes[k0]), r[k0], r[k - 1]))
            k0 = k
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("regions")
    ap.add_argument("--lon", type=float, nargs=2, required=True)
    ap.add_argument("--lat", type=float, nargs=2, required=True)
    ap.add_argument("--window", type=float, nargs=2, required=True, metavar=("R_LOWER", "R_UPPER"))
    ap.add_argument("--compare", help="ena_regions file of the same snapshot from the original boundaries files")
    ap.add_argument("--map", help="write the region-2 path maps to this HDF5 file")
    a = ap.parse_args()

    th, ph, r, reg = read_regions(a.regions)
    dr = float(np.median(np.diff(r)))
    win = (r >= a.window[0] - 1e-6) & (r <= a.window[1] + 1e-6)
    if not win.any():
        sys.exit("no radius of the file lies in --window; was it written with --all-radii?")
    orig = None
    if a.compare:
        th2, ph2, r2, orig = read_regions(a.compare)
        if not (np.array_equal(th, th2) and np.array_equal(ph, ph2) and np.array_equal(r, r2)):
            sys.exit("--compare: the two files do not have the same grid")

    # line-of-sight centres in ecliptic J2000 (the rotation of ena_plot.py)
    R = ena_plot.sim_to_ecliptic()
    TH, PH = np.meshgrid(th, ph, indexing="ij")
    v_sim = ena_plot.unit(PH, 90.0 - TH)
    lon, lat = ena_plot.lonlat(v_sim @ R.T)
    lon_s = ((lon + 180.0) % 360.0) - 180.0  # -180..180, as the map labels
    lo1, lo2 = sorted(a.lon)
    la1, la2 = sorted(a.lat)

    def in_lon(x):
        if lo1 >= 0 and lo2 > 180:  # 0..360 given
            return (x % 360.0 >= lo1) & (x % 360.0 <= lo2)
        return (x >= lo1) & (x <= lo2)

    box = in_lon(lon_s) & (lat >= la1) & (lat <= la2)
    is2 = (reg == 2) & win[None, None, :]
    path2 = is2.sum(axis=2) * dr
    first2 = np.where(is2.any(axis=2), r[np.argmax(is2, axis=2)], 0.0)
    path1 = ((reg == 1) & win[None, None, :]).sum(axis=2) * dr
    topo2 = None
    if orig is not None:
        topo2 = (is2 & np.isin(orig, (3, 6))).sum(axis=2) * dr

    sel = np.argwhere(box)
    print(f"{a.regions}: grid {th.size} x {ph.size} x {r.size}, dr = {dr:g} AU; window {a.window[0]:g}-{a.window[1]:g} AU")
    print(f"box: ecliptic longitude {lo1:g} to {lo2:g}, latitude {la1:g} to {la2:g}: {len(sel)} lines of sight\n")
    for it, ip in sel[np.lexsort((sel[:, 1], sel[:, 0]))]:
        seq = runs(r[win], reg[it, ip, win])
        text = ", ".join(f"{c}: {a_:g}-{b_:g}" for c, a_, b_ in seq)
        extra = f"; from the topology rewrite {topo2[it, ip]:g} AU" if topo2 is not None else ""
        print(f"theta {th[it]:5.1f} phi {ph[ip]:5.1f} (ecliptic {lon_s[it, ip]:7.1f}, {lat[it, ip]:5.1f}): "
              f"region-2 path {path2[it, ip]:g} AU{extra}")
        print(f"    regions along r (AU): {text}")
    if len(sel):
        p = path2[box]
        print(f"\nin the box: region-2 path {p.min():g}-{p.max():g} AU (mean {p.mean():.0f}); "
              f"over the whole sky: {path2.min():g}-{path2.max():g} AU (mean {path2.mean():.0f})")
        if topo2 is not None:
            print(f"from the topology rewrite, in the box: {topo2[box].mean():.0f} AU on average; "
                  f"whole sky: {topo2.mean():.0f} AU")

    if a.map:
        import h5py
        with h5py.File(a.map, "w") as f:
            f["region2_path_au"] = path2
            f["region2_first_r_au"] = first2
            f["region1_path_au"] = path1
            if topo2 is not None:
                f["region2_from_topology_au"] = topo2
            f["total"] = path2  # ena_plot's default component
            f.attrs["note"] = (f"from {os.path.basename(a.regions)}; window {a.window[0]:g}-{a.window[1]:g} AU; "
                               "arrays [theta][phi] as in the flux files")
        print(f"wrote {a.map}: region2_path_au, region2_first_r_au, region1_path_au"
              + (", region2_from_topology_au" if topo2 is not None else ""))


if __name__ == "__main__":
    main()
