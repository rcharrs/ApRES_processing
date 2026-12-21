#!/usr/bin/env python3
"""
apres_survey.py  --  ApRES survey-mode processing (moving radar, 1 s chirps)

Pipeline
  1. Read every *.DAT in a day folder (burst header + uint16 chirps, several bursts per file allowed).
     All acquisition parameters are taken from each burst header, NOT from Config.ini
     (the header is what the instrument actually used).
  2. Chirp -> range profile (Blackman window, zero padding, FFT), power in dB.
  3. Time-match every chirp to the GPX track (interpolated, never across gaps) and
     project to polar stereographic coordinates.
  4. Stack chirps over a distance window (incoherent power stacking; phase is meaningless
     while the radar moves).
  4b. Optional --migrate: coherent 2-D Stolt (omega-k) migration of the complex chirp spectra
     (omega_k_apres.py), with the antenna elevation taken from the DEM (never from the GPX).
     --migrate save: write the migrated image + prominence comparison, picks stay on the stacks.
     --migrate pick: pick the base on the migrated stacks.
  5. Sample the DEM at each stack, derive the hydrostatic thickness (or sample your own
     thickness raster) and use it only to define a search window for the base.
  6. Pick the base jointly along the profile (Viterbi) using a cost built from
     the reflection prominence, with the 1-Lipschitz constraint:
         |range(i) - range(i+1)| <= distance(i, i+1) (+ slack)
     which holds for the first-arrival range whatever the bed geometry is.
  6b. Optional --draw mode: click on the radargram where the base is (one or several points, not a
     line); the picker is forced through them, the rest of the profile follows the usual method.
  7. Optional firn correction, thickness, bed elevation, QC flags, CSV + figure.

Usage
  python apres_survey.py DAY_DIR --gpx DAY.gpx --dem dem.tif --crs EPSG:3413
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import glob
import os
import warnings
import xml.etree.ElementTree as ET
from dataclasses import dataclass

import numpy as np
from scipy.ndimage import gaussian_filter1d, map_coordinates, uniform_filter1d

C0 = 299_792_458.0
HDR_START = b"*** Burst Header ***"
HDR_END = b"*** End Header ***"


# ----------------------------------------------------------------------------------------
# 1. Reading .DAT files
# ----------------------------------------------------------------------------------------
def parse_header(txt: str) -> dict:
    h = {}
    for line in txt.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            h[k.strip()] = v.strip().strip('"')
    return h


def _f(h, key, default=None):
    try:
        return float(h[key])
    except (KeyError, ValueError):
        return default


@dataclass
class Burst:
    file: str
    t0: float            # burst start, epoch seconds (radar clock, assumed UTC)
    hdr: dict
    v: np.ndarray        # (n_chirps, N) volts
    clip: np.ndarray     # fraction of saturated samples per chirp


def read_dat(path: str):
    """Yield every burst contained in one .DAT file."""
    raw = open(path, "rb").read()
    pos = 0
    while True:
        s = raw.find(HDR_START, pos)
        if s < 0:
            return
        e = raw.find(HDR_END, s)
        if e < 0:
            return
        hdr = parse_header(raw[s:e].decode("latin1"))
        d0 = e + len(HDR_END)
        d0 += 2 if raw[d0:d0 + 2] == b"\r\n" else (1 if raw[d0:d0 + 1] == b"\n" else 0)

        start, stop = _f(hdr, "StartFreq"), _f(hdr, "StopFreq")
        step = _f(hdr, "FreqStepUp")
        n = int(_f(hdr, "N_ADC_SAMPLES", 0) or 0) or int(round((stop - start) / step))
        nsub, natt = int(_f(hdr, "NSubBursts", 1)), int(_f(hdr, "nAttenuators", 1))
        if int(_f(hdr, "Average", 0)) != 0:
            raise NotImplementedError("Average != 0: chirps are stored averaged/stacked, "
                                      "different binary format (not handled).")
        if natt != 1 or sum(int(a) for a in hdr.get("TxAnt", "1").split(",")) != 1:
            raise NotImplementedError("Several attenuator settings / MIMO antennas not handled.")
        n_have = min(nsub, (len(raw) - d0) // (2 * n))           # complete chirps actually in the file
        if n_have < nsub:
            warnings.warn(f"{os.path.basename(path)}: burst truncated, keeping its {n_have} complete chirps")
        if n_have == 0:
            return
        nbytes = n_have * n * 2
        arr = np.frombuffer(raw, dtype="<u2", count=n_have * n, offset=d0).reshape(n_have, n)
        clip = ((arr == 0) | (arr == 65535)).mean(axis=1)
        v = arr.astype(np.float32) * 2.5 / 65536.0 - 1.25
        t0 = dt.datetime.strptime(hdr["Time stamp"], "%Y-%m-%d %H:%M:%S") \
            .replace(tzinfo=dt.timezone.utc).timestamp()
        yield Burst(os.path.basename(path), t0, hdr, v, clip)
        pos = d0 + nbytes


# ----------------------------------------------------------------------------------------
# 2. Range processing
# ----------------------------------------------------------------------------------------
def range_profiles(v, hdr, pad=2, rmax=1000.0, phase_ref=False):
    """Chirps (n, N) -> complex spectrum and 'apparent range' axis (constant permittivity ER_ICE).
    phase_ref=True refers the phase to the chirp centre and to the bin-centre delay (the convention of
    the ApRES toolbox fmcw_range 'spc' output that omega_k_apres expects):
        spec *= exp(-i (2 pi fc tau - K tau^2 / 2)),  tau = k / (pad B),  K = 2 pi B / T."""
    n_samp = v.shape[1]
    tstep = _f(hdr, "TStepUp")
    bw = _f(hdr, "StopFreq") - _f(hdr, "StartFreq")
    T = n_samp * tstep                      # chirp duration (1 s)
    n0 = np.sqrt(_f(hdr, "ER_ICE", 3.18))
    x = v - v.mean(axis=1, keepdims=True)
    spec = np.fft.rfft(x * np.blackman(n_samp), n=n_samp * pad, axis=1)
    fbeat = np.arange(spec.shape[1]) * (1.0 / tstep) / (n_samp * pad)
    rng = fbeat * C0 * T / (2.0 * n0 * bw)  # = k * c / (2 n B pad)
    keep = rng <= rmax
    spec = spec[:, keep]
    if phase_ref:
        fc = _f(hdr, "StartFreq") + bw / 2
        tau = np.arange(spec.shape[1]) / (pad * bw)
        spec = spec * np.exp(-1j * (2 * np.pi * fc * tau - np.pi * bw / T * tau ** 2))
    return spec, rng[keep], n0


class FirnModel:
    """Maps apparent range (constant n0) <-> true depth with an exponential density profile.
    Without parameters it is the identity (constant permittivity)."""

    def __init__(self, n0, eps_ice, rho0=None, C=None, rho_ice=917.0):
        z = np.arange(0.0, 3000.0, 0.05)
        if rho0 is None:
            n = np.full_like(z, n0)
        else:
            rho = rho_ice - (rho_ice - rho0) * np.exp(-C * z)
            eps = (1.0 + (eps_ice ** (1 / 3) - 1.0) * rho / rho_ice) ** 3   # Looyenga mixing
            n = np.sqrt(eps)
        cum = np.r_[0.0, np.cumsum(0.5 * (n[1:] + n[:-1]) * np.diff(z))]
        self.z, self.rapp = z, cum / n0

    def depth(self, r):
        return np.interp(r, self.rapp, self.z)

    def range(self, z):
        return np.interp(z, self.z, self.rapp)


# ----------------------------------------------------------------------------------------
# 3. GPX, projection, DEM
# ----------------------------------------------------------------------------------------
class Projector:
    """lat/lon -> projected x,y. Uses pyproj when available; polar stereographic fallback
    for EPSG:3413 (Greenland) and EPSG:3031 (Antarctica)."""

    PARAMS = {"EPSG:3413": (70.0, -45.0, +1), "EPSG:3031": (-71.0, 0.0, -1)}

    def __init__(self, crs="EPSG:3413"):
        self.crs = crs.upper()
        try:
            from pyproj import Transformer
            self._tr = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
        except ImportError:
            if self.crs not in self.PARAMS:
                raise SystemExit(f"pyproj is needed for {crs}")
            self._tr = None

    def __call__(self, lat, lon):
        lat, lon = np.asarray(lat, float), np.asarray(lon, float)
        if self._tr is not None:
            return self._tr.transform(lon, lat)
        phic, lon0, hemi = self.PARAMS[self.crs]
        a, e2 = 6378137.0, 0.00669437999014
        e = np.sqrt(e2)
        phi, phic_r = np.radians(abs(lat)), np.radians(abs(phic))
        lam = np.radians(lon - lon0)

        def tfun(p):
            return np.tan(np.pi / 4 - p / 2) / ((1 - e * np.sin(p)) / (1 + e * np.sin(p))) ** (e / 2)

        mc = np.cos(phic_r) / np.sqrt(1 - e2 * np.sin(phic_r) ** 2)
        rho = a * mc * tfun(phi) / tfun(phic_r)
        return rho * np.sin(lam), -hemi * rho * np.cos(lam)


def read_gpx(path):
    """List of segments, each an array (n, 3) = time [epoch s], lat, lon."""
    segs = []
    for seg in ET.parse(path).getroot().iter():
        if not seg.tag.endswith("trkseg"):
            continue
        pts = []
        for p in seg:
            if not p.tag.endswith("trkpt"):
                continue
            tt = next((c.text for c in p if c.tag.endswith("time")), None)
            if tt is None:
                continue
            t = dt.datetime.fromisoformat(tt.strip().replace("Z", "+00:00")).timestamp()
            pts.append((t, float(p.get("lat")), float(p.get("lon"))))
        if len(pts) >= 2:
            segs.append(np.array(pts))
    return segs


def track_at(segs, proj, t, max_gap=np.inf, extrap=30.0):
    """Position of the radar at times t from ALL GPX segments merged into one track.
    Returns x, y, lat, lon, speed, gap (6, n):
      * between two GPX points (also across segment breaks): linear interpolation; `gap` is the time
        between those two points (s). Positions across gaps longer than max_gap are NaN.
      * up to `extrap` s before the first / after the last point of the track (or next to a gap that
        was refused): linear extrapolation with the neighbouring velocity; `gap` = inf.
    """
    allp = np.vstack(segs)
    allp = allp[np.argsort(allp[:, 0], kind="stable")]
    allp = allp[np.r_[True, np.diff(allp[:, 0]) > 0]]
    ts, lat, lon = allp.T
    xs, ys = proj(lat, lon)
    n = ts.size
    sp = np.hypot(np.diff(xs), np.diff(ys)) / np.diff(ts)
    sp = np.r_[sp, sp[-1]]
    out = np.full((6, t.size), np.nan)

    inside = (t >= ts[0]) & (t <= ts[-1])
    tt = t[inside]
    j = np.clip(np.searchsorted(ts, tt, side="right") - 1, 0, n - 2)
    gap = ts[j + 1] - ts[j]
    ok = gap <= max_gap
    vals = np.vstack([np.interp(tt, ts, q) for q in (xs, ys, lat, lon, sp)] + [gap])
    vals[:, ~ok] = np.nan
    out[:, inside] = vals

    if extrap > 0:
        todo = np.flatnonzero(~np.isfinite(out[0]))
        p = np.searchsorted(ts, t[todo], side="right") - 1          # last point before t (-1 = none)
        q = p + 1
        dprev = np.where(p >= 0, t[todo] - ts[np.clip(p, 0, n - 1)], np.inf)
        dnext = np.where(q <= n - 1, ts[np.clip(q, 0, n - 1)] - t[todo], np.inf)
        for k, i in enumerate(todo):
            if dprev[k] <= dnext[k] and dprev[k] <= extrap and p[k] >= 1 and ts[p[k]] - ts[p[k] - 1] <= 120:
                a_, b_ = p[k] - 1, p[k]            # continue the last interval forward
                ref, dtt = b_, t[i] - ts[b_]
            elif dnext[k] <= extrap and q[k] <= n - 2 and ts[q[k] + 1] - ts[q[k]] <= 120:
                a_, b_ = q[k], q[k] + 1            # continue the next interval backward
                ref, dtt = a_, t[i] - ts[a_]
            else:
                continue
            f = dtt / (ts[b_] - ts[a_])
            out[:, i] = [xs[ref] + f * (xs[b_] - xs[a_]), ys[ref] + f * (ys[b_] - ys[a_]),
                         lat[ref] + f * (lat[b_] - lat[a_]), lon[ref] + f * (lon[b_] - lon[a_]),
                         sp[ref], np.inf]
    return out


class Raster:
    """Minimal GeoTIFF sampler (rasterio if installed, else tifffile). The raster must be in
    the same projected CRS as --crs."""

    def __init__(self, path):
        try:
            import rasterio
            with rasterio.open(path) as src:
                arr, tr, nd = src.read(1).astype("float64"), src.transform, src.nodata
            x0, sx, y0, sy = tr.c, tr.a, tr.f, tr.e
        except ImportError:
            import tifffile
            with tifffile.TiffFile(path) as tf:
                pg = tf.pages[0]
                arr = pg.asarray().astype("float64")
                sc = pg.tags["ModelPixelScaleTag"].value
                tie = pg.tags["ModelTiepointTag"].value
                nd = pg.tags["GDAL_NODATA"].value if "GDAL_NODATA" in pg.tags else None
            sx, sy = sc[0], -sc[1]
            x0, y0 = tie[3] - tie[0] * sx, tie[4] - tie[1] * sy
        if nd is not None:
            arr[arr == float(nd)] = np.nan
        self.arr, self.x0, self.sx, self.y0, self.sy = arr, x0, sx, y0, sy

    def sample(self, x, y):
        col = (np.asarray(x) - self.x0) / self.sx - 0.5
        row = (np.asarray(y) - self.y0) / self.sy - 0.5
        good = np.isfinite(self.arr)
        v = map_coordinates(np.where(good, self.arr, 0.0), [row, col], order=1, mode="nearest")
        w = map_coordinates(good.astype(float), [row, col], order=1, mode="nearest")
        out = np.where(w > 0.5, v / np.maximum(w, 1e-9), np.nan)
        inside = (row >= -0.5) & (col >= -0.5) & (row <= self.arr.shape[0] - 0.5) \
            & (col <= self.arr.shape[1] - 0.5)
        return np.where(inside, out, np.nan)


def hydrostatic_thickness(freeboard, rho_i, rho_w, fac):
    """Floating column of firn+ice: rho_i (H - FAC) = rho_w (H - h)."""
    return (rho_w * freeboard - rho_i * fac) / (rho_w - rho_i)


# ----------------------------------------------------------------------------------------
# 4. Stacking
# ----------------------------------------------------------------------------------------
def group_chirps(t, x, y, spd, stack_len, max_chirps, v_min, max_dt):
    """Consecutive chirps -> stack ids. A stack ends when it has travelled stack_len metres,
    holds max_chirps chirps, or a time gap occurs. Stationary chirps (speed < v_min) add no
    distance, so they pile up into one stack (up to max_chirps)."""
    gid = np.zeros(t.size, int)
    g, plen, count = 0, 0.0, 1
    for i in range(1, t.size):
        step = np.hypot(x[i] - x[i - 1], y[i] - y[i - 1]) if spd[i] >= v_min else 0.0
        if (t[i] - t[i - 1] > max_dt) or (plen + step > stack_len) or (count >= max_chirps):
            g += 1
            plen, count = 0.0, 1
        else:
            plen += step
            count += 1
        gid[i] = g
    return gid


def regrid(dist, flag, cols, grid_step, max_gap, slope_key):
    """Interpolate picked quantities onto a regular along-track grid (PCHIP for the picks, linear for
    positions). Interpolation is allowed across any gap up to max_gap metres between two real stacks
    (this includes the dead time between bursts); beyond that the grid points are NaN.
    Returns a dict of arrays; 'gapw' is the distance (m) between the two real stacks around each point."""
    from scipy.interpolate import PchipInterpolator
    lin = {"x", "y", "lat", "lon"}
    grp = np.r_[0, np.cumsum(np.diff(dist) > 0.01)]          # merge stationary (same-place) stacks
    n_g = grp[-1] + 1
    if n_g < 2:
        return {}
    cnt = np.bincount(grp)
    starts = np.r_[0, np.flatnonzero(np.diff(grp)) + 1]
    dm = np.bincount(grp, weights=dist) / cnt
    g = np.arange(np.ceil(dm[0] / grid_step) * grid_step, dm[-1] + 1e-9, grid_step)
    j = np.clip(np.searchsorted(dm, g), 1, n_g - 1)
    gapw = dm[j] - dm[j - 1]
    ok = gapw <= max_gap
    out = {"dist": g, "gapw": gapw, "dnear": np.minimum(np.abs(g - dm[j - 1]), np.abs(dm[j] - g))}
    fl = np.bitwise_or.reduceat(flag, starts)
    out["flag"] = fl[np.where(g - dm[j - 1] < dm[j] - g, j - 1, j)]
    for k, v in cols.items():
        vm = np.bincount(grp, weights=v) / cnt
        pc = None if k in lin else PchipInterpolator(dm, vm)
        out[k] = np.where(ok, np.interp(g, dm, vm) if k in lin else pc(g), np.nan)
        if k == slope_key:
            out["slope"] = np.where(ok, pc.derivative()(g), np.nan)
    return out


def offset_scan(st, thick, prom, dist, segs, proj, dem_r, thk_r, a):
    """Which clock offset puts the stacks where the DEM-derived (hydrostatic) thickness best matches the
    ApRES thickness? The picks do not depend on positions, so only the position -> DEM lookup is
    redone for every candidate offset. The score is the Pearson correlation (insensitive to a constant
    thickness bias such as a wrong firn air content). Returns (deltas, corr, n_stacks)."""
    deltas = np.arange(-a.scan_offset, a.scan_offset + 1e-9, a.scan_step)
    ok0 = np.isfinite(thick) & (prom >= a.min_prom)
    if a.scan_dist_range:
        ok0 &= (dist >= a.scan_dist_range[0]) & (dist <= a.scan_dist_range[1])
    corr, nval = np.full(deltas.size, np.nan), np.zeros(deltas.size, int)
    for k, d in enumerate(deltas):
        p = track_at(segs, proj, st + d, a.gps_max_gap, a.gps_extrapolate)
        h = thk_r.sample(p[0], p[1]) if thk_r else hydrostatic_thickness(
            dem_r.sample(p[0], p[1]) - a.dem_offset, a.rho_ice, a.rho_water, a.fac)
        m = ok0 & np.isfinite(h)
        nval[k] = m.sum()
        if m.sum() >= 10 and np.std(h[m]) > 0 and np.std(thick[m]) > 0:
            corr[k] = np.corrcoef(thick[m], h[m])[0, 1]
    return deltas, corr, nval


# ----------------------------------------------------------------------------------------
# 5. Picking
# ----------------------------------------------------------------------------------------
def viterbi_pick(score, dR, dx, lipschitz=1.0, slack=2.0, lam=0.1):
    """Returns (path, n_restart); n_restart counts stacks where no continuous path existed.
    Best path through score (nt, nb) (larger = better, -inf = forbidden).
    Allowed jump between consecutive traces: lipschitz*dx + slack metres.
    Jump penalty: lam per metre."""
    nt, nb = score.shape
    cost = np.where(np.isfinite(score), -score, np.inf).astype(np.float32)
    acc = np.empty((nt, nb), np.float32)
    back = np.zeros((nt, nb), np.int32)
    acc[0] = cost[0]
    n_restart = 0
    for i in range(1, nt):
        m = min(int(np.ceil((lipschitz * dx[i - 1] + slack) / dR)), nb - 1)
        prev = acc[i - 1]
        best = np.full(nb, np.inf, np.float32)
        arg = np.arange(nb, dtype=np.int32)
        for s in range(-m, m + 1):
            pen = np.float32(lam * abs(s) * dR)
            if s >= 0:
                cand, tgt, src = prev[:nb - s] + pen, slice(s, nb), np.arange(0, nb - s)
            else:
                cand, tgt, src = prev[-s:] + pen, slice(0, nb + s), np.arange(-s, nb)
            cur = best[tgt]
            better = cand < cur
            cur[better] = cand[better]
            a = arg[tgt]
            a[better] = src[better]
        if not np.isfinite(best).any():      # windows too far apart: restart the path
            best = np.zeros(nb, np.float32)
            n_restart += 1
        acc[i] = best + cost[i]
        back[i] = arg
    path = np.empty(nt, int)
    path[-1] = int(np.argmin(acc[-1]))
    for i in range(nt - 1, 0, -1):
        path[i - 1] = back[i, path[i]]
    return path, n_restart


class GuideDrawer:
    """Interactive radargram: mark where the ice base is BEFORE the automatic picking.
    left click = add a point | right click or 'u' / backspace = remove the last point |
    Enter or close the window = done. Use the toolbar zoom/pan freely (clicks are ignored while a
    toolbar tool is active). The x axis is the stack number (tick labels = distance along track),
    the y axis is the apparent range (m)."""

    def __init__(self, prom, rng, dist, rlim):
        import matplotlib.pyplot as plt
        self.plt, self.pts, self.ng = plt, [], prom.shape[0]
        self.fig, self.ax = plt.subplots(figsize=(13, 7))
        j0 = int(np.searchsorted(rng, rlim[0]))
        j1 = max(int(np.searchsorted(rng, rlim[1])), j0 + 2)
        self.ax.imshow(prom[:, j0:j1].T, aspect="auto", origin="upper", cmap="viridis", vmin=0, vmax=30,
                       extent=[-0.5, self.ng - 0.5, rng[j1 - 1], rng[j0]])
        tick = np.linspace(0, self.ng - 1, 8).astype(int)
        self.ax.set_xticks(tick)
        self.ax.set_xticklabels([f"{dist[k] / 1000:.2f}" for k in tick])
        self.ax.set_xlabel("distance along track (km)   [x axis = stack number]")
        self.ax.set_ylabel("apparent range (m)")
        self.help = "left click or key 'a': add base point | right click / u: undo | Enter: done"
        self.ax.set_title(self.help + "   [0 points]")
        self.art = []
        self.fig.canvas.mpl_connect("button_press_event", self.on_click)
        self.fig.canvas.mpl_connect("key_press_event", self.on_key)

    def on_click(self, ev):
        tb = getattr(self.fig.canvas, "toolbar", None)
        if tb is not None and getattr(tb, "mode", ""):
            self.ax.set_title("CLICK IGNORED: the zoom/pan tool is active. Click its toolbar button again to "
                              "turn it off (or press 'a' to add a point at the cursor).", color="red")
            self.fig.canvas.draw_idle()
            return
        if ev.inaxes is not self.ax or ev.xdata is None:
            return
        if ev.button == 1:
            self.add(ev.xdata, ev.ydata)
        elif ev.button == 3 and self.pts:
            self.pts.pop()
        self.redraw()

    def add(self, x, y):
        self.pts.append((int(np.clip(round(x), 0, self.ng - 1)), float(y)))

    def on_key(self, ev):
        if ev.key == "a" and ev.inaxes is self.ax and ev.xdata is not None:
            self.add(ev.xdata, ev.ydata)
            self.redraw()
        elif ev.key in ("backspace", "u") and self.pts:
            self.pts.pop()
            self.redraw()
        elif ev.key == "enter":
            self.plt.close(self.fig)

    def redraw(self):
        for q in self.art:
            q.remove()
        self.art = []
        if self.pts:
            i, r = zip(*self.pts)
            self.art.append(self.ax.scatter(i, r, s=70, facecolors="none", edgecolors="red", linewidths=2))
            for k, (ii, rr) in enumerate(self.pts):
                self.art.append(self.ax.text(ii, rr, f" {k + 1}", color="red", va="bottom"))
        self.ax.set_title(self.help + f"   [{len(self.pts)} point(s)]", color="black")
        self.fig.canvas.draw_idle()

    def run(self):
        self.plt.show(block=True)
        return self.pts


def save_guide(path, guide):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["x", "y", "range_app_m", "t_epoch"])
        for gx, gy, gr, gt in guide:
            w.writerow([f"{gx:.2f}", f"{gy:.2f}", f"{gr:.2f}", f"{gt:.1f}"])


def load_guide(path):
    with open(path, newline="") as fh:
        return [(float(q["x"]), float(q["y"]), float(q["range_app_m"]),
                 float(q["t_epoch"]) if q.get("t_epoch") not in (None, "") else np.nan)
                for q in csv.DictReader(fh)]


def apply_guide(lo, hi, guide, sx, sy, st, rng, tol, radius, lipschitz, max_dist):
    """Force the base to pass through the guide points: at the stack nearest each point (and at every
    stack within `radius` m of it) the search window is replaced by [range - t, range + t], with
    t = tol + lipschitz * (distance to the point). Modifies lo/hi in place. Returns (forced mask,
    list of (stack index, clicked range) for each point used)."""
    forced = np.zeros(lo.size, bool)
    used = []
    for gx, gy, gr, gt in guide:
        d = np.hypot(sx - gx, sy - gy)
        i0 = int(np.argmin(d))
        if np.isfinite(gt):                       # several stacks at (almost) the same place: take the right one in time
            near = np.flatnonzero(d <= d[i0] + 1.0)
            i0 = int(near[np.argmin(np.abs(st[near] - gt))])
        if d[i0] > max_dist:
            warnings.warn(f"guide point ({gx:.0f},{gy:.0f}) is {d[i0]:.0f} m from the nearest stack: ignored")
            continue
        sel = d <= radius
        sel[i0] = True
        for i in np.flatnonzero(sel):
            t = tol + lipschitz * d[i]
            lo[i] = np.searchsorted(rng, gr - t)
            hi[i] = max(np.searchsorted(rng, gr + t), lo[i] + 1)
            forced[i] = True
        used.append((i0, gr))
    return forced, used


def refine_pick(dbs, j, rng, dR, mode="peak", edge_db=6.0, search=3, max_back=15.0):
    lo, hi = max(j - search, 1), min(j + search + 1, dbs.size - 1)
    jj = lo + int(np.argmax(dbs[lo:hi]))
    y0, y1, y2 = dbs[jj - 1], dbs[jj], dbs[jj + 1]
    den = y0 - 2 * y1 + y2
    off = float(np.clip(0.5 * (y0 - y2) / den, -0.5, 0.5)) if den != 0 else 0.0
    r = rng[jj] + off * dR
    if mode == "edge":                       # first rise towards the peak, edge_db below it
        thr, k = dbs[jj] - edge_db, jj
        while k > 0 and dbs[k] >= thr and (jj - k) * dR < max_back:
            k -= 1
        if dbs[k] < thr <= dbs[k + 1]:
            r = rng[k] + (thr - dbs[k]) / (dbs[k + 1] - dbs[k]) * dR
    return r, jj


def smooth_picks(dist, seg, r, sigma, k=3.0, nwin=7, anchor=None):
    """Clean and smooth picked ranges along track.
    1) Hampel filter (per segment): picks further than k robust sigmas (floor 0.5 m) from the running
       median of nwin stacks are replaced by that median (returned in `outl`).
    2) Gaussian smoothing in DISTANCE (not trace index), per segment, sigma in metres.
    Stacks flagged in `anchor` (guided by the user) are never treated as outliers and stay pinned to
    their picked value (weight 100 in the average, then reset exactly).
    Returns (smoothed, outlier_mask)."""
    from scipy.ndimage import median_filter
    anchor = np.zeros(r.size, bool) if anchor is None else anchor
    r = r.astype(float).copy()
    outl = np.zeros(r.size, bool)
    out = np.empty_like(r)
    for sg in np.unique(seg):
        idx = np.flatnonzero(seg == sg)
        rs = r[idx]
        if rs.size >= 3:
            med = median_filter(rs, size=min(nwin, rs.size), mode="nearest")
            mad = 1.4826 * median_filter(np.abs(rs - med), size=min(nwin, rs.size), mode="nearest")
            bad = (np.abs(rs - med) > k * np.maximum(mad, 0.5)) & ~anchor[idx]
            rs[bad] = med[bad]
            outl[idx[bad]] = True
        if sigma > 0 and rs.size > 1:
            d = dist[idx]
            sm = np.empty_like(rs)
            for i in range(rs.size):
                j0 = np.searchsorted(d, d[i] - 3 * sigma, side="left")
                j1 = np.searchsorted(d, d[i] + 3 * sigma, side="right")
                w = np.exp(-0.5 * ((d[j0:j1] - d[i]) / sigma) ** 2) * np.where(anchor[idx][j0:j1], 100.0, 1.0)
                sm[i] = np.sum(w * rs[j0:j1]) / np.sum(w)
            sm[anchor[idx]] = rs[anchor[idx]]
            rs = sm
        out[idx] = rs
    return out, outl


# ----------------------------------------------------------------------------------------
# 5b. Coherent migration (omega-k)
# ----------------------------------------------------------------------------------------
def smooth_dist(d, v, sigma):
    """Gaussian smoothing of v in DISTANCE d (m, increasing); sigma in m. NaN-free input."""
    if sigma <= 0 or v.size < 2:
        return v.copy()
    out = np.empty_like(v, dtype=float)
    for i in range(v.size):
        j0 = np.searchsorted(d, d[i] - 3 * sigma, side="left")
        j1 = np.searchsorted(d, d[i] + 3 * sigma, side="right")
        w = np.exp(-0.5 * ((d[j0:j1] - d[i]) / sigma) ** 2)
        out[i] = np.sum(w * v[j0:j1]) / np.sum(w)
    return out


def fill_nan_along(d, v):
    ok = np.isfinite(v)
    if ok.all():
        return v
    if ok.sum() < 2:
        raise SystemExit("DEM has (almost) no valid samples along the track: cannot get antenna elevation")
    return np.interp(d, d[ok], v[ok])


def migrate_stacks(spc, x, y, z, slices, f0, f1, er, rng, a):
    """Omega-k migrate the complex chirp spectra and return the migrated POWER at every stack.

    spc (nchirp, nbins) complex, phase-referenced (range_profiles(..., phase_ref=True)); x, y, z per chirp
    (z = DEM elevation sampled at the chirp position). The line is cut where the along-track step exceeds
    --mig-max-gap (dead time between bursts: the phase cannot be interpolated across it), cut again into
    overlapping blocks of --mig-block traces to bound memory, and every block is migrated independently.
    Returns (mstack (ng, nbins) with NaN rows for stacks that could not be migrated, image dict)."""
    from omega_k_apres import omega_k_apres
    v = C0 / np.sqrt(er)
    nbins, ng = spc.shape[1], len(slices)
    s = np.r_[0.0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
    step = np.diff(s)
    mov = step[step > 1e-6]
    if mov.size == 0:
        print("migration: the antenna does not move")
        return None, None
    gap = max(a.mig_max_gap, 5 * np.median(mov))
    cuts = np.r_[0, np.flatnonzero(step > gap) + 1, s.size]
    sk = np.array([s[i:j].mean() for i, j in slices])                   # along-track position of every stack
    chirp_of_stack = np.array([(i + j) // 2 for i, j in slices])
    mstack = np.full((ng, nbins), np.nan, np.float32)
    img_s, img_db = [], []
    n_done = 0
    zsum = []
    for c0_, c1_ in zip(cuts[:-1], cuts[1:]):
        ss = s[c0_:c1_]
        if ss.size < 20 or ss[-1] - ss[0] < a.mig_min_len:
            continue
        zz = fill_nan_along(ss, z[c0_:c1_]) if a.mig_elevation == "dem" else np.zeros(ss.size)
        zs = smooth_dist(ss, zz, a.mig_z_smooth) if a.mig_elevation == "dem" else zz
        if a.mig_elevation == "dem":
            zsum.append(np.std(zz - zs))
        dxm = np.median(np.diff(ss)[np.diff(ss) > 1e-6]) if a.mig_dx is None else a.mig_dx
        th_alias = np.degrees(np.arcsin(min(1.0, v / (4 * dxm * f1))))
        maxang = float(np.clip(min(a.mig_max_angle, th_alias), 0.5, 90))
        depth_max = rng[-1]
        ov = int(np.ceil((depth_max * np.tan(np.radians(maxang)) + a.mig_taper_m) / dxm))
        core = max(a.mig_block, 3 * ov)
        n = ss.size
        starts = list(range(0, n, core))
        for b0 in starts:
            b1 = min(b0 + core, n)
            lo, hi = max(0, b0 - ov), min(n, b1 + ov)
            nx_est = (ss[hi - 1] - ss[lo]) / dxm
            if hi - lo < 20:
                continue
            frac = float(np.clip(a.mig_taper_m / max(nx_est * dxm, 1e-9), 0.002, 0.5))
            gb = 8 * 2 ** (int(np.ceil(np.log2(a.mig_timepad * nbins))) + int(np.ceil(np.log2(2 * nx_est)))) / 1e9
            if gb > a.mig_max_gb:
                warnings.warn(f"migration block needs ~{gb:.1f} GB (> --mig-max-gb {a.mig_max_gb:g}); skipped. "
                              f"Lower --rmax, --mig-block, or use a coarser --mig-dx")
                continue
            try:
                out = omega_k_apres(spc[c0_ + lo:c0_ + hi].T, x[c0_ + lo:c0_ + hi], y[c0_ + lo:c0_ + hi],
                                    zs[lo:hi], f0=f0, f1=f1, pad=a.pad, er=er, MaxAngle=maxang, DX=a.mig_dx,
                                    TimePad=a.mig_timepad, Elevation="phase" if a.mig_elevation == "dem" else "none",
                                    ConjData=not a.mig_no_conj, Single=True, TaperFrac=frac)
            except ValueError as e:
                warnings.warn(f"migration block skipped: {e}")
                continue
            pw = out["image"].astype(np.float32) ** 2                 # (nbins, ncols)
            if pw.shape[0] != nbins:
                raise RuntimeError("migrated depth axis does not match the range axis")
            sc = ss[lo] + out["distance"]                              # absolute along-track position of columns
            half = max(0.5 * a.stack_len, 0.5 * out["dx"])
            lo_s = -np.inf if b0 == 0 else ss[b0]
            hi_s = np.inf if b1 >= n else ss[b1]
            for k in np.flatnonzero((chirp_of_stack >= c0_) & (chirp_of_stack < c1_) & (sk >= lo_s) & (sk < hi_s)):
                cols = np.abs(sc - sk[k]) <= half
                if cols.any():
                    mstack[k] = pw[:, cols].mean(axis=1)
            keep = (sc >= (ss[b0] if b0 > 0 else -np.inf)) & (sc < (ss[b1] if b1 < n else np.inf))
            img_s.append(sc[keep])
            img_db.append((10 * np.log10(pw[:, keep] + 1e-12)).astype(np.float16))
            n_done += 1
            if gb > 0.5 * a.mig_max_gb:
                print(f"   (that block used ~{gb:.1f} GB)")
    ok = np.isfinite(mstack[:, 0])
    print(f"migration: {n_done} block(s), {ok.sum()}/{ng} stacks migrated (rest: segments < {a.mig_min_len:g} m or "
          f"separated by gaps > {gap:.0f} m keep their unmigrated power)")
    if a.mig_elevation == "dem" and zsum:
        print(f"migration: DEM elevation smoothing (sigma {a.mig_z_smooth:g} m) changed z by {np.median(zsum) * 100:.1f} cm rms")
    if not ok.any():
        return None, None
    image = {"s": np.concatenate(img_s), "db": np.concatenate(img_db, axis=1)} if img_s else None
    return mstack, image


def prom_at(prom, rng, r, half=3):
    """Prominence (dB) at the picked range r in every stack (max within +-half bins)."""
    j = np.clip(np.searchsorted(rng, r), half, rng.size - half - 1)
    return np.array([prom[i, j[i] - half:j[i] + half + 1].max() for i in range(r.size)])


# ----------------------------------------------------------------------------------------
# 6. Main
# ----------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("day_dir")
    ap.add_argument("--gpx", help="GPX file (default: the *.gpx found in day_dir)")
    ap.add_argument("--crs", default="EPSG:3413", help="projected CRS of the DEM (3413 N / 3031 S)")
    ap.add_argument("--dem", help="surface elevation GeoTIFF in --crs")
    ap.add_argument("--dem-offset", type=float, default=0.0,
                    help="metres subtracted from the DEM to get height above sea level (geoid, tide...)")
    ap.add_argument("--thickness-raster", help="your own hydrostatic thickness GeoTIFF (overrides the "
                                               "thickness computed from the DEM)")
    ap.add_argument("--out", help="output folder (default DAY_DIR/apres_out)")
    ap.add_argument("--pad", type=int, default=2)
    ap.add_argument("--rmax", type=float, default=1000.0, help="max apparent range processed (m)")
    ap.add_argument("--clock-offset", type=float, default=0.0, help="seconds added to radar time to get GPX time")
    ap.add_argument("--inter-chirp-delay", type=float, default=0.0, help="dead time between chirps (s)")
    ap.add_argument("--max-clip-frac", type=float, default=1.0, help="drop chirps with more saturated samples (default 1.0: keep all; they are flagged instead)")
    ap.add_argument("--stack-len", type=float, default=10.0, help="stack length along track (m)")
    ap.add_argument("--max-chirps", type=int, default=40)
    ap.add_argument("--v-min", type=float, default=0.3, help="below this speed (m/s) the radar is 'stationary'")
    ap.add_argument("--gps-max-gap", type=float, default=np.inf,
                    help="refuse to interpolate positions across GPX gaps longer than this (s). Default: never "
                         "refuse, every chirp between the first and last GPX point keeps a position")
    ap.add_argument("--gps-warn-gap", type=float, default=60.0,
                    help="stacks positioned across a GPX gap longer than this (s) get QC flag 32")
    ap.add_argument("--gps-extrapolate", type=float, default=30.0,
                    help="position chirps up to this many s before the first / after the last GPX point "
                         "by extrapolation (QC flag 32)")
    ap.add_argument("--clip-warn", type=float, default=0.01,
                    help="stacks whose mean saturated-sample fraction exceeds this get QC flag 64")
    ap.add_argument("--range-min", type=float, default=30.0, help="ignore apparent range below (m)")
    ap.add_argument("--range-max", type=float, default=900.0, help="search window when no prior exists")
    ap.add_argument("--prior", choices=["hydro", "none", "auto"], default="hydro",
                    help="how the base search window is set:\n"
                         "  hydro: window around the hydrostatic thickness (floating ice only)\n"
                         "  none : fixed window [--range-min, --range-max], no hydrostatic guidance\n"
                         "  auto : first pass like 'none', then a second pass in a +-window-abs band\n"
                         "         around the median-filtered first-pass picks (rejects multiples/clutter)\n"
                         "The hydrostatic thickness is always kept as a diagnostic (resid_vs_hydro_m).")
    ap.add_argument("--window-frac", type=float, default=0.2, help="prior window half-width, fraction of H")
    ap.add_argument("--window-abs", type=float, default=40.0, help="prior window half-width, extra metres")
    ap.add_argument("--fac", type=float, default=0.0, help="firn air content for hydrostatic thickness (m)")
    ap.add_argument("--rho-ice", type=float, default=917.0)
    ap.add_argument("--rho-water", type=float, default=1028.0)
    ap.add_argument("--firn-rho0", type=float, help="surface density (kg/m3); enables the firn correction")
    ap.add_argument("--firn-c", type=float, help="densification rate (1/m) of rho = rho_i-(rho_i-rho0)exp(-C z)")
    ap.add_argument("--lipschitz", type=float, default=1.0)
    ap.add_argument("--slack", type=float, default=2.0, help="extra allowed range change between stacks (m)")
    ap.add_argument("--lam", type=float, default=0.1, help="jump penalty (dB per metre)")
    ap.add_argument("--pick-mode", choices=["peak", "edge"], default="peak")
    ap.add_argument("--edge-db", type=float, default=6.0)
    ap.add_argument("--smooth-m", type=float, default=30.0,
                    help="Gaussian sigma (m, along track) used to smooth the picked base; 0 = no smoothing")
    ap.add_argument("--hampel-k", type=float, default=3.0, help="outlier rejection threshold (robust sigmas)")
    ap.add_argument("--draw", action="store_true",
                    help="open the radargram and let you click where the base is before picking "
                         "(needs a display). Points are saved to OUT/guide_points.csv")
    ap.add_argument("--guide-points", help="reuse points saved by a previous --draw run (no window needed)")
    ap.add_argument("--guide-tol", type=float, default=5.0,
                    help="the base must pass within +-this many metres of a guide point (apparent range)")
    ap.add_argument("--guide-radius", type=float, default=0.0,
                    help="also force stacks within this distance (m) of a guide point (0 = nearest stack only)")
    ap.add_argument("--grid-step", type=float, default=5.0,
                    help="spacing (m) of the regularly interpolated profile (apres_regular.csv); 0 = off")
    ap.add_argument("--max-interp-gap", type=float, default=300.0,
                    help="interpolate across gaps between real stacks up to this length (m), e.g. the dead time "
                         "between bursts; longer gaps stay empty")
    ap.add_argument("--interp-flag-gap", type=float, default=25.0,
                    help="grid points between two real stacks further apart than this (m) are marked interpolated")
    ap.add_argument("--scan-offset", type=float, default=0.0,
                    help="scan the radar clock offset in +-this many seconds around --clock-offset and report the "
                         "best one (needs --dem or --thickness-raster; use --prior none or auto)")
    ap.add_argument("--scan-step", type=float, default=1.0, help="step (s) of the offset scan")
    ap.add_argument("--scan-dist-range", type=float, nargs=2, metavar=("D0", "D1"),
                    help="only use stacks between these along-track distances (m) for the scan (floating ice only)")
    ap.add_argument("--min-prom", type=float, default=6.0, help="QC: minimum prominence (dB)")
    ap.add_argument("--min-chirps", type=int, default=2)
    ap.add_argument("--eps-sigma", type=float, default=0.05, help="1-sigma permittivity uncertainty")
    ap.add_argument("--migrate", choices=["off", "save", "pick"], default="off",
                    help="coherent omega-k migration of the complex chirps (needs omega_k_apres.py next to this "
                         "script and --dem for the antenna elevation):\n"
                         "  save: write migrated.npz and compare prominence, picks stay on the unmigrated stacks\n"
                         "  pick: pick the base on the migrated stacks")
    ap.add_argument("--mig-elevation", choices=["dem", "none"], default="dem",
                    help="elevation phase correction from the DEM sampled at the chirp positions (the GPX elevation is never used)")
    ap.add_argument("--mig-z-smooth", type=float, default=2.0,
                    help="Gaussian sigma (m, along track) applied to the DEM elevation before the phase correction. "
                         "Removes DEM/GPS jitter, but also real relief shorter than this: 0 = off")
    ap.add_argument("--mig-max-angle", type=float, default=15.0,
                    help="largest reflector dip migrated (deg); always capped at the spatial-aliasing limit")
    ap.add_argument("--mig-dx", type=float, help="migrated trace spacing (m); default: median chirp spacing")
    ap.add_argument("--mig-taper-m", type=float, default=20.0, help="along-track taper length at line ends (m)") #default = 20.0
    ap.add_argument("--mig-max-gap", type=float, default=20.0,
                    help="cut the line where consecutive chirps are further apart than this (m) (min 5x median spacing)")
    ap.add_argument("--mig-min-len", type=float, default=100.0, help="do not migrate pieces shorter than this (m)")  #default=100
    ap.add_argument("--mig-block", type=int, default=1500, help="traces per migration block (memory)")
    ap.add_argument("--mig-timepad", type=float, default=2.0)
    ap.add_argument("--mig-max-gb", type=float, default=2.5, help="skip blocks that would need more memory than this")
    ap.add_argument("--mig-no-conj", action="store_true", help="do NOT conjugate the spectra (default conjugates)")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()
    if a.migrate != "off" and a.mig_elevation == "dem" and not a.dem:
        raise SystemExit("--migrate needs --dem (antenna elevation from the DEM), or --mig-elevation none")

    out_dir = a.out or os.path.join(a.day_dir, "apres_out")
    os.makedirs(out_dir, exist_ok=True)
    proj = Projector(a.crs)

    # ---- read bursts and compute range profiles ---------------------------------------
    files = sorted(glob.glob(os.path.join(a.day_dir, "*.DAT")) + glob.glob(os.path.join(a.day_dir, "*.dat")))
    if not files:
        raise SystemExit(f"no .DAT files in {a.day_dir}")
    t_c, clip, pw, bid, spc = [], [], [], [], []
    f_start = f_stop = None
    rng = n0 = eps_ice = None
    nb_total = 0
    binfo = []
    for f in files:
        for b in read_dat(f):
            T = b.v.shape[1] * _f(b.hdr, "TStepUp")
            if nb_total == 0:
                print(f"first burst: {b.hdr['Time stamp']}  NSubBursts={b.hdr['NSubBursts']}  "
                      f"Attenuator1={b.hdr.get('Attenuator1')}  AFGain={b.hdr.get('AFGain')}  "
                      f"Average={b.hdr.get('Average')}  RepSecs={b.hdr.get('RepSecs')}  chirp={T:.3f}s")
            binfo.append((b.file, b.t0 + a.clock_offset, b.v.shape[0], T, b.hdr))
            spec, r, n0 = range_profiles(b.v, b.hdr, a.pad, a.rmax, phase_ref=a.migrate != "off")
            if f_start is None:
                f_start, f_stop = _f(b.hdr, "StartFreq"), _f(b.hdr, "StopFreq")
            elif (_f(b.hdr, "StartFreq"), _f(b.hdr, "StopFreq")) != (f_start, f_stop) and a.migrate != "off":
                raise SystemExit("bursts with different frequency bands cannot be migrated together")
            if a.migrate != "off":
                spc.append(spec.astype(np.complex64))
            eps_ice = _f(b.hdr, "ER_ICE", 3.18)
            if rng is None:
                rng = r
            k = np.arange(b.v.shape[0])
            t_c.append(b.t0 + a.clock_offset + k * (T + a.inter_chirp_delay) + T / 2)
            clip.append(b.clip)
            pw.append((np.abs(spec) ** 2).astype(np.float32))
            bid.append(np.full(k.size, nb_total))
            nb_total += 1
    t_c, clip, pw, bid = map(np.concatenate, (t_c, clip, pw, bid))
    spc = np.concatenate(spc) if a.migrate != "off" else None
    dR = rng[1] - rng[0]
    print(f"{nb_total} bursts, {t_c.size} chirps, range bin {dR:.3f} m, "
          f"saturated samples: median {100 * np.median(clip):.2f}%  max {100 * clip.max():.2f}%")

    # ---- positions ----------------------------------------------------------------------
    gpx = a.gpx or next(iter(glob.glob(os.path.join(a.day_dir, "*.gpx"))), None)
    if gpx is None:
        raise SystemExit("no GPX file given/found")
    segs_gpx = read_gpx(gpx)
    x, y, lat, lon, spd, gps_gap = track_at(segs_gpx, proj, t_c, a.gps_max_gap, a.gps_extrapolate)
    no_pos = ~np.isfinite(x)
    clip_bad = clip > a.max_clip_frac
    good = ~no_pos & ~clip_bad
    t_first, t_last = min(q[0, 0] for q in segs_gpx), max(q[-1, 0] for q in segs_gpx)
    outside = (t_c < t_first - a.gps_extrapolate) | (t_c > t_last + a.gps_extrapolate)
    reason = np.where(no_pos & outside, "no GPX point (time outside the GPX track)",
                      np.where(no_pos, "GPX gap longer than --gps-max-gap",
                               np.where(clip_bad, "saturated (--max-clip-frac)", "")))
    print(f"chirps: {t_c.size} read | {good.sum()} kept | dropped: {(no_pos & outside).sum()} outside GPX track, "
          f"{(no_pos & ~outside).sum()} in refused GPX gaps, {(~no_pos & clip_bad).sum()} saturated")
    n_wide = int((np.isfinite(gps_gap) & (gps_gap > a.gps_warn_gap) & good).sum())
    n_ext = int((np.isinf(gps_gap) & good).sum())
    if n_wide or n_ext:
        print(f"positions NOT measured between two nearby GPX points (flag 32 on the stacks): {n_wide} chirps "
              f"interpolated across a GPX gap > {a.gps_warn_gap:g} s, {n_ext} extrapolated at track ends")
    if (~good).any():                                       # write what was dropped and why
        o = np.argsort(t_c)
        bad_idx = [i for i in o if not good[i]]
        runs, cur = [], None
        for i in bad_idx:
            if cur and reason[i] == cur[2] and t_c[i] - cur[1] <= 2.5:
                cur[1], cur[3] = t_c[i], cur[3] + 1
            else:
                cur = [t_c[i], t_c[i], reason[i], 1]
                runs.append(cur)
        with open(os.path.join(out_dir, "dropped_chirps.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["start_utc", "end_utc", "n_chirps", "reason"])
            for t0_, t1_, why, nn in runs:
                f_ = lambda q: dt.datetime.fromtimestamp(q, dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
                w.writerow([f_(t0_), f_(t1_), nn, why])
        print(f"wrote {out_dir}/dropped_chirps.csv ({len(runs)} runs)")
    # ---- burst timing diagnostic: is the radar recording continuously? ------------------------
    if len(binfo) > 1:
        bi = sorted(binfo, key=lambda q: q[1])
        t0s = np.array([q[1] for q in bi])
        t_end = t0s + np.array([q[2] * (q[3] + a.inter_chirp_delay) for q in bi])
        interval, dead = t0s[1:] - t0s[:-1], t0s[1:] - t_end[:-1]
        pe = track_at(segs_gpx, proj, t_end[:-1], a.gps_max_gap, a.gps_extrapolate)
        ps = track_at(segs_gpx, proj, t0s[1:], a.gps_max_gap, a.gps_extrapolate)
        gap_m = np.hypot(pe[0] - ps[0], pe[1] - ps[1])
        with open(os.path.join(out_dir, "burst_timing.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["file", "burst_start_utc", "burst_end_assumed_utc", "next_start_utc",
                        "dead_time_s", "track_without_data_m"])
            f_ = lambda q: dt.datetime.fromtimestamp(q, dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
            for i in range(dead.size):
                w.writerow([bi[i][0], f_(t0s[i]), f_(t_end[i]), f_(t0s[i + 1]), f"{dead[i]:.1f}", f"{gap_m[i]:.1f}"])
        cont = dead < 300                                   # ignore long pauses (radar switched off)
        if cont.any():
            h0 = bi[0][4]
            print(f"burst timing: {cont.sum()} burst-to-burst intervals, median interval {np.median(interval[cont]):.1f} s "
                  f"(a burst lasts {np.median((t_end - t0s)[:-1][cont]):.1f} s) -> median dead time "
                  f"{np.median(dead[cont]):.1f} s, min {dead[cont].min():.1f}, max {dead[cont].max():.1f}")
            gm = gap_m[cont & np.isfinite(gap_m)]
            if gm.size:
                print(f"   track length with NO radar data between bursts: median {np.median(gm):.0f} m, max {gm.max():.0f} m "
                      f"(burst_timing.csv)")
            if np.median(dead[cont]) > 5:
                print(f"   >> the radar is not recording between bursts (header: SleepMode={h0.get('SleepMode')}, "
                      f"GPSon={h0.get('GPSon')}, RepSecs={h0.get('RepSecs')}, IntervalMode={h0.get('IntervalMode')}); "
                      f"these gaps are missing data, not a processing loss")

    if good.sum() == 0:
        raise SystemExit("no usable chirps (check clock offset / GPX times / clipping)")
    order = np.argsort(t_c[good])
    sel = np.flatnonzero(good)[order]
    t_c, x, y, lat, lon, spd, pw, gps_gap, clip = (q[sel] for q in (t_c, x, y, lat, lon, spd, pw, gps_gap, clip))
    if spc is not None:
        spc = spc[sel]

    # ---- stacking -----------------------------------------------------------------------
    gid = group_chirps(t_c, x, y, spd, a.stack_len, a.max_chirps, a.v_min, max_dt=5.0)
    edges = np.r_[0, np.flatnonzero(np.diff(gid)) + 1, t_c.size]
    slices = list(zip(edges[:-1], edges[1:]))
    ng = len(slices)
    cnt = np.array([j - i for i, j in slices])
    sx, sy, slat, slon, sspd, st = (np.array([q[i:j].mean() for i, j in slices])
                                    for q in (x, y, lat, lon, spd, t_c))
    stack = np.empty((ng, pw.shape[1]), np.float32)
    for k, (i, j) in enumerate(slices):
        stack[k] = pw[i:j].mean(axis=0)                     # incoherent mean power
    step = np.hypot(np.diff(sx), np.diff(sy))
    step[(sspd[1:] + sspd[:-1]) / 2 < a.v_min] = 0.0
    dist = np.r_[0.0, np.cumsum(step)]
    seg = np.r_[0, np.cumsum(np.diff(st) > a.gps_warn_gap)]
    gap_stack = np.array([gps_gap[i:j].max() for i, j in slices])
    clip_stack = np.array([clip[i:j].mean() for i, j in slices])
    print(f"{ng} stacks, median spacing {np.median(step[step > 0]) if (step > 0).any() else 0:.1f} m")

    # ---- surface and hydrostatic prior ---------------------------------------------------
    surf = np.full(ng, np.nan)
    h_hyd = np.full(ng, np.nan)
    dem_r = Raster(a.dem) if a.dem else None
    if a.dem:
        surf = dem_r.sample(sx, sy) - a.dem_offset
        h_hyd = hydrostatic_thickness(surf, a.rho_ice, a.rho_water, a.fac)
    thk_r = Raster(a.thickness_raster) if a.thickness_raster else None
    if thk_r:
        h_hyd = thk_r.sample(sx, sy)
    firn = FirnModel(n0, eps_ice, a.firn_rho0, a.firn_c, a.rho_ice)
    if (a.firn_rho0 is None) != (a.firn_c is None):
        raise SystemExit("give both --firn-rho0 and --firn-c")

    # ---- optional coherent migration ----------------------------------------------------------
    def prominence(stk):
        d_ = 10 * np.log10(stk + 1e-12)
        ds_ = gaussian_filter1d(d_, 1.0, axis=1)
        return d_, ds_, ds_ - uniform_filter1d(d_, size=max(3, int(60.0 / dR)), axis=1, mode="nearest")

    mstack = mig_img = None
    if a.migrate != "off":
        zc = (dem_r.sample(x, y) - a.dem_offset) if (dem_r and a.mig_elevation == "dem") else np.zeros(x.size)
        mstack, mig_img = migrate_stacks(spc, x, y, zc, slices, f_start, f_stop, eps_ice, rng, a)
        del spc
    prom_unmig = prominence(stack)[2]
    if mstack is not None:
        done = np.isfinite(mstack[:, 0])
        mfull = np.where(done[:, None], mstack, stack)             # unmigrated stacks keep their own power
        prom_mig = prominence(mfull)[2]
    else:
        done, prom_mig = np.zeros(ng, bool), None
    db, dbs, prom = prominence(mfull if (a.migrate == "pick" and mstack is not None) else stack)

    guide = []
    if a.draw and a.guide_points:
        raise SystemExit("use either --draw or --guide-points, not both")
    if a.guide_points:
        guide = load_guide(a.guide_points)
    elif a.draw:
        import matplotlib
        if matplotlib.get_backend().lower() in ("agg", "pdf", "svg", "ps", "cairo", "template"):
            raise SystemExit("--draw needs an interactive matplotlib backend (a display). Run it on your own "
                             "computer, or draw once there and reuse the saved file with --guide-points.")
        pts = GuideDrawer(prom, rng, dist, (a.range_min, a.range_max)).run()
        guide = [(float(sx[i]), float(sy[i]), r, float(st[i])) for i, r in pts]
        save_guide(os.path.join(out_dir, "guide_points.csv"), guide)
        print(f"{len(guide)} guide point(s) saved to {out_dir}/guide_points.csv")
        for n, (i, r) in enumerate(pts, 1):
            print(f"  point {n}: stack {i} (dist {dist[i]:.0f} m), apparent range {r:.1f} m")
    if guide:
        print(f"guiding the base detection with {len(guide)} point(s) (tol +-{a.guide_tol:g} m)")

    cols = np.arange(rng.size)[None, :]
    glo, ghi = np.searchsorted(rng, a.range_min), np.searchsorted(rng, a.range_max)

    def run_pick(lo, hi):
        lo, hi = lo.copy(), hi.copy()
        forced, used = apply_guide(lo, hi, guide, sx, sy, st, rng, a.guide_tol, a.guide_radius, a.lipschitz,
                                   max_dist=max(2 * a.stack_len, 50.0))
        mask = (cols >= lo[:, None]) & (cols < hi[:, None])
        score = np.where(mask, np.minimum(prom, 30.0), -np.inf)
        j0, j1 = lo.min(), hi.max()
        path, n_rs = viterbi_pick(score[:, j0:j1], dR, step, a.lipschitz, a.slack, a.lam)
        path = path + j0
        if n_rs:
            warnings.warn(f"{n_rs} stack(s) where no continuous path exists (windows or guide points "
                          f"inconsistent with the 1-Lipschitz constraint); the path was restarted there")
        r_pk, pr = np.empty(ng), np.empty(ng)
        for i in range(ng):
            r_pk[i], jj = refine_pick(dbs[i], path[i], rng, dR, a.pick_mode, a.edge_db)
            pr[i] = prom[i, jj]
        fi = np.flatnonzero(forced)                      # the refinement must not leave the guide band
        r_pk[fi] = np.clip(r_pk[fi], rng[np.minimum(lo[fi], rng.size - 1)], rng[np.minimum(hi[fi] - 1, rng.size - 1)])
        return r_pk, pr, forced, used

    lo, hi = np.full(ng, glo), np.full(ng, ghi)
    has_prior = np.zeros(ng, bool)
    if a.prior == "hydro":
        has_prior = np.isfinite(h_hyd)
        if has_prior.any():
            h = h_hyd[has_prior]
            r0 = firn.range(np.maximum(h * (1 - a.window_frac) - a.window_abs, 1.0))
            r1 = firn.range(h * (1 + a.window_frac) + a.window_abs)
            lo[has_prior] = np.searchsorted(rng, np.maximum(r0, a.range_min))
            hi[has_prior] = np.searchsorted(rng, np.minimum(r1, a.rmax))
        bad_win = hi - lo < 5
        lo[bad_win], hi[bad_win] = glo, ghi
        has_prior &= ~bad_win
    r_pick, pk_prom, forced, g_used = run_pick(lo, hi)
    if a.prior == "auto":
        from scipy.ndimage import median_filter
        first = median_filter(r_pick, size=11, mode="nearest")
        lo = np.searchsorted(rng, np.maximum(first - a.window_abs, a.range_min))
        hi = np.searchsorted(rng, np.minimum(first + a.window_abs, a.range_max))
        r_pick, pk_prom, forced, g_used = run_pick(lo, hi)
        has_prior[:] = True            # guided by the data itself, not by hydrostatics

    if prom_mig is not None and done.any():
        pu, pm = prom_at(prom_unmig, rng, r_pick)[done], prom_at(prom_mig, rng, r_pick)[done]
        print(f"migration check at the picked base ({done.sum()} migrated stacks): median prominence "
              f"{np.median(pu):.1f} dB unmigrated -> {np.median(pm):.1f} dB migrated "
              f"(improved on {100 * np.mean(pm > pu):.0f}% of stacks)")
        if np.median(pm) <= np.median(pu) + 0.5:
            print("   >> no gain in prominence. Possible causes: (1) phase too poor (DEM/GPS elevation error, motion during "
                  "the 1 s chirp): try --mig-z-smooth 2..5 and compare with --mig-elevation none; (2) a flat bed has "
                  "nothing to gain from migration; (3) steep scatterers beyond the aliasing angle (printed above) smear "
                  "energy into the background, which lowers the prominence even if the bed amplitude is unchanged. "
                  "Inspect migrated.npz before trusting it")
    thick = firn.depth(r_pick)
    bed = surf - thick
    r_s, outl = smooth_picks(dist, seg, r_pick, a.smooth_m, a.hampel_k, anchor=forced)
    for n, (k, gr) in enumerate(g_used, 1):
        msg = (f"guide point {n}: stack {k} (dist {dist[k]:.0f} m): clicked {gr:.1f} m -> pick "
               f"{r_pick[k]:.1f} m (smoothed {r_s[k]:.1f} m), prominence {pk_prom[k]:.1f} dB")
        note = ""
        if pk_prom[k] < a.min_prom:
            note = "   <-- weak return, check that you clicked on the base"
        elif abs(r_pick[k] - gr) >= 0.9 * a.guide_tol:
            note = "   <-- pick sits at the edge of the tolerance band: no clear return at the click; raise --guide-tol or click closer to the reflector"
        print(msg + note)
    thick_s = firn.depth(r_s)
    bed_s = surf - thick_s
    resid = thick - h_hyd
    if a.scan_offset > 0:
        if not (dem_r or thk_r):
            raise SystemExit("--scan-offset needs --dem or --thickness-raster")
        if a.prior == "hydro":
            warnings.warn("--prior hydro makes the scan circular (the picks were guided by the DEM at the current "
                          "offset); use --prior none or auto")
        dl, cr, nv = offset_scan(st, thick, pk_prom, dist, segs_gpx, proj, dem_r, thk_r, a)
        tot = a.clock_offset + dl
        with open(os.path.join(out_dir, "offset_scan.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["clock_offset_s", "correlation", "n_stacks"])
            for q in range(dl.size):
                w.writerow([f"{tot[q]:.2f}", f"{cr[q]:.4f}", nv[q]])
        if np.isfinite(cr).any():
            kb = int(np.nanargmax(cr))
            k0 = int(np.argmin(np.abs(dl)))
            print(f"offset scan: best clock offset {tot[kb]:+.1f} s (correlation {cr[kb]:.3f}, {nv[kb]} stacks); "
                  f"at the current offset {a.clock_offset:+.1f} s: {cr[k0]:.3f}; median over the scan "
                  f"{np.nanmedian(cr):.3f}")
            near = np.flatnonzero(cr >= cr[kb] - 0.01)
            print(f"   offsets within 0.01 of the best correlation: {tot[near].min():+.1f} to {tot[near].max():+.1f} s "
                  f"(the peak is flat: its width is the real uncertainty)")
            if kb in (0, dl.size - 1):
                print("   >> the best value is at the edge of the scan range: increase --scan-offset")
            if cr[kb] - np.nanmedian(cr) < 0.1 or cr[kb] < 0.3:
                print("   >> weak or flat peak: the DEM and the ApRES thickness vary too little (or not together) "
                      "along this track to fix the offset; do not trust it")
            if not a.no_plot:
                import matplotlib
                matplotlib.use("Agg")
                import matplotlib.pyplot as plt
                fg, ax_ = plt.subplots(figsize=(8, 4))
                ax_.plot(tot, cr, "-o", ms=3)
                ax_.axvline(tot[kb], color="r", ls="--", label=f"best {tot[kb]:+.1f} s")
                ax_.set_xlabel("clock offset (s) added to the radar time stamps")
                ax_.set_ylabel("correlation ApRES vs DEM thickness")
                ax_.legend()
                fg.tight_layout()
                fg.savefig(os.path.join(out_dir, "offset_scan.png"), dpi=120)
        else:
            print("offset scan: no valid stacks (check DEM coverage, --min-prom, --scan-dist-range)")
    unc = np.sqrt(0.5 ** 2 + (0.5 * a.eps_sigma / eps_ice * thick) ** 2)
    flag = (pk_prom < a.min_prom).astype(int) * 1 + ((~has_prior) & (a.prior == "hydro")).astype(int) * 2 \
        + (cnt < a.min_chirps).astype(int) * 4 + outl.astype(int) * 8 + forced.astype(int) * 16 \
        + (gap_stack > a.gps_warn_gap).astype(int) * 32 + (clip_stack > a.clip_warn).astype(int) * 64

    # ---- outputs -------------------------------------------------------------------------
    cols_out = ["stack", "segment", "time_utc", "lon", "lat", "x", "y", "dist_m", "n_chirps", "speed_ms",
                "surf_elev_m", "h_hydro_m", "range_app_m", "thickness_m", "bed_elev_m",
                "resid_vs_hydro_m", "range_app_smooth_m", "thickness_smooth_m", "bed_elev_smooth_m", "prominence_db", "formal_unc_m", "flag"]
    with open(os.path.join(out_dir, "apres_picks.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(cols_out)
        for i in range(ng):
            ts = dt.datetime.fromtimestamp(st[i], dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S")
            w.writerow([i, seg[i], ts, f"{slon[i]:.7f}", f"{slat[i]:.7f}", f"{sx[i]:.1f}", f"{sy[i]:.1f}",
                        f"{dist[i]:.1f}", cnt[i], f"{sspd[i]:.2f}", f"{surf[i]:.2f}", f"{h_hyd[i]:.2f}",
                        f"{r_pick[i]:.2f}", f"{thick[i]:.2f}", f"{bed[i]:.2f}", f"{resid[i]:.2f}", f"{r_s[i]:.2f}", f"{thick_s[i]:.2f}", f"{bed_s[i]:.2f}",
                        f"{pk_prom[i]:.1f}", f"{unc[i]:.2f}", flag[i]])
    if a.grid_step > 0:
        G = regrid(dist, flag, {"x": sx, "y": sy, "lat": slat, "lon": slon, "thick": thick, "thick_s": thick_s,
                                "unc": unc}, a.grid_step, a.max_interp_gap, "thick_s")
        if G:
            surf_g = dem_r.sample(G["x"], G["y"]) - a.dem_offset if dem_r else np.full(G["dist"].size, np.nan)
            h_g = thk_r.sample(G["x"], G["y"]) if thk_r else (
                hydrostatic_thickness(surf_g, a.rho_ice, a.rho_water, a.fac) if dem_r else surf_g * np.nan)
            unc_g = np.sqrt(G["unc"] ** 2 + (G["slope"] * G["dnear"]) ** 2)
            interp = (G["gapw"] > a.interp_flag_gap) & np.isfinite(G["thick"])
            with open(os.path.join(out_dir, "apres_regular.csv"), "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["dist_m", "lon", "lat", "x", "y", "surf_elev_m", "thickness_m", "thickness_smooth_m",
                            "bed_elev_m", "bed_elev_smooth_m", "h_hydro_m", "interpolated", "gap_length_m",
                            "dist_to_nearest_m", "unc_m", "flag_nearest"])
                for i in range(G["dist"].size):
                    w.writerow([f"{G['dist'][i]:.1f}", f"{G['lon'][i]:.7f}", f"{G['lat'][i]:.7f}", f"{G['x'][i]:.1f}",
                                f"{G['y'][i]:.1f}", f"{surf_g[i]:.2f}", f"{G['thick'][i]:.2f}", f"{G['thick_s'][i]:.2f}",
                                f"{surf_g[i] - G['thick'][i]:.2f}", f"{surf_g[i] - G['thick_s'][i]:.2f}", f"{h_g[i]:.2f}",
                                int(interp[i]), f"{G['gapw'][i]:.1f}", f"{G['dnear'][i]:.1f}", f"{unc_g[i]:.2f}",
                                int(G["flag"][i])])
            print(f"wrote {out_dir}/apres_regular.csv: {G['dist'].size} points every {a.grid_step:g} m, "
                  f"{int(interp.sum())} interpolated across data gaps, "
                  f"{int(np.isnan(G['thick']).sum())} left empty (gaps > {a.max_interp_gap:g} m)")
    np.savez_compressed(os.path.join(out_dir, "stacks.npz"), db=db.astype(np.float16), range_app=rng,
                        dist=dist, r_pick=r_pick, thickness=thick, thickness_smooth=thick_s, bed_smooth=bed_s, h_hydro=h_hyd, surf=surf, bed=bed, flag=flag)
    if mig_img is not None:
        np.savez_compressed(os.path.join(out_dir, "migrated.npz"), db=mig_img["db"].T, range_app=rng,
                            along_track_m=mig_img["s"], note="db: (columns, range bins); along_track_m is the chirp-based "
                            "cumulative distance, not the stack 'dist'")
        print(f"wrote {out_dir}/migrated.npz")
    print(f"picks: median prominence {np.median(pk_prom):.1f} dB, flagged: {(flag > 0).sum()}/{ng}")
    print(f"wrote {out_dir}/apres_picks.csv")

    if not a.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        zmax = firn.depth(min(a.rmax, rng[-1]))
        fig, ax = plt.subplots(2, 1, figsize=(12, 8), sharex=True, gridspec_kw={"height_ratios": [3, 1.5]})
        im = ax[0].imshow(prom.T, aspect="auto", origin="upper", cmap="viridis", vmin=0, vmax=30,
                          extent=[-0.5, ng - 0.5, firn.depth(rng[-1]), firn.depth(rng[0])])
        ax[0].plot(thick, "r", lw=0.7, alpha=0.6, label="pick (raw)")
        ax[0].plot(thick_s, "y", lw=1.2, label="pick (smoothed)")
        if g_used:
            ax[0].plot([k for k, _ in g_used], [firn.depth(r) for _, r in g_used], "o", mfc="none",
                       mec="r", ms=9, mew=2, label="guide points")
        if np.isfinite(h_hyd).any():
            ax[0].plot(h_hyd, "w--", lw=1, label="hydrostatic")
        ax[0].set_ylim(min(zmax, np.nanmax(thick) * 1.5 + 50), 0)
        ax[0].set_ylabel("depth (m)")
        ax[0].legend(loc="lower right")
        plt.colorbar(im, ax=ax[0], label="prominence (dB)", pad=0.01)
        ax[1].plot(surf, "k", label="surface")
        ax[1].plot(bed, "r", lw=0.7, alpha=0.6, label="base (raw)")
        ax[1].plot(bed_s, "y", label="base (smoothed)")
        ax[1].set_ylabel("elevation (m)")
        ax[1].legend()
        tick = np.linspace(0, ng - 1, 8).astype(int)
        ax[1].set_xticks(tick)
        ax[1].set_xticklabels([f"{dist[k] / 1000:.2f}" for k in tick])
        ax[1].set_xlabel("distance along track (km)")
        fig.tight_layout()
        fig.savefig(os.path.join(out_dir, "radargram_picks.png"), dpi=130)
        print(f"wrote {out_dir}/radargram_picks.png")


if __name__ == "__main__":
    main()
