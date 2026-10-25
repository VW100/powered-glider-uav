"""Run XFLR5's own XFoil engine from Python, without its window.

XFLR5 6.62 has a command-line script mode:  xflr5.exe -s script.xml
(the script format is XFLR5's 'xflscript' XML). It runs batch FOIL analyses
only; plane analyses still need the GUI. This module:

  * writes the batch script (all candidate foils x a Reynolds grid),
  * runs it in a SEPARATE XFLR5 instance (an open XFLR5 window is untouched),
  * caches the results (re-runs only when foils, Re grid or settings change),
  * reads XFLR5's polar text files back as arrays,
  * offers polar(key, Re, alpha) with log-Re interpolation, the same call
    signature as the NeuralFoil source, so the airfoil trade study can use
    either source.
"""
import glob
import json
import math
import os
import re
import shutil
import subprocess

import numpy as np

from . import airfoils as af

DEFAULT_RE_GRID = list(range(20000, 300001, 10000))


def available(exe):
    return bool(exe) and os.path.isfile(exe)


def find_exe(configured, batch_dir):
    """First XFLR5 executable that exists: the configured path, the XFLR5_EXE
    environment variable, xflr5 on the PATH, or the one the cached batch used."""
    cands = [configured, os.environ.get("XFLR5_EXE"), shutil.which("xflr5")]
    try:
        cands.append(json.load(open(os.path.join(batch_dir, "manifest.json"))).get("exe"))
    except (OSError, ValueError):
        pass
    return next((c for c in cands if available(c)), None)


def _manifest(keys, re_list, ncrit, alpha, panels):
    return {"foils": [af.display_name(k).replace(" ", "_") + ".dat" for k in keys],
            "re": [int(r) for r in re_list], "ncrit": ncrit, "alpha": list(alpha), "panels": panels}


def cache_state(batch_dir, keys, re_list, ncrit, alpha, panels):
    """'match' (cached polars fit these settings), 'stale' or 'none'."""
    if not glob.glob(os.path.join(batch_dir, "polars", "*.txt")):
        return "none"
    try:
        m = json.load(open(os.path.join(batch_dir, "manifest.json")))
    except (OSError, ValueError):
        return "stale"
    m.pop("exe", None)
    return "match" if m == _manifest(keys, re_list or DEFAULT_RE_GRID, ncrit, alpha, panels) else "stale"


def _fmt_list(vals, fmt="{:g}"):
    return ", ".join(fmt.format(v) for v in vals)


def write_script(path, foil_files, foil_dir, out_dir, re_list, ncrit=9.0,
                 alpha=(-6.0, 16.0, 0.5), panels=200, threads=None, project_name="foils"):
    threads = threads or max(1, (os.cpu_count() or 2) - 2)
    fwd = lambda p: os.path.abspath(p).replace("\\", "/")
    foils = "\n".join(f"            <Foil_File_Name>{os.path.basename(f)}</Foil_File_Name>" for f in foil_files)
    xml = f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE flow5>
<xflscript version="1.0">
    <Metadata>
        <make_project_file>true</make_project_file>
        <project_file_name>{project_name}</project_file_name>
        <polar_text_output_format>CSV</polar_text_output_format>
        <Directories>
            <output_dir>{fwd(out_dir)}</output_dir>
            <foil_files_dir>{fwd(foil_dir)}</foil_files_dir>
            <foil_polars_dir>{fwd(os.path.join(out_dir, "plr"))}</foil_polars_dir>
            <xfoil_polars_dir>{fwd(os.path.join(out_dir, "polars"))}</xfoil_polars_dir>
        </Directories>
        <MultiThreading>
            <Allow_Multithreading>true</Allow_Multithreading>
            <Thread_Priority>Low</Thread_Priority>
            <Max_threads>{threads}</Max_threads>
        </MultiThreading>
    </Metadata>
    <Foil_Analysis>
        <Foil_Files>
{foils}
        </Foil_Files>
        <Analysis_Files>
            <Process_All_Files>false</Process_All_Files>
        </Analysis_Files>
        <Batch_Analysis_Data>
            <Polar_Type>1</Polar_Type>
            <Forced_Top_Transition>1.0</Forced_Top_Transition>
            <Forced_Bottom_Transition>1.0</Forced_Bottom_Transition>
            <Batch_Range>
                <Reynolds>{_fmt_list(re_list, "{:.0f}")}</Reynolds>
                <Mach>{_fmt_list([0.0] * len(re_list))}</Mach>
                <NCrit>{_fmt_list([ncrit] * len(re_list))}</NCrit>
            </Batch_Range>
        </Batch_Analysis_Data>
        <OpPoint_Range>
            <Alpha>{alpha[0]:g}, {alpha[1]:g}, {alpha[2]:g}</Alpha>
            <Spec_Alpha>true</Spec_Alpha>
            <From_Zero>true</From_Zero>
        </OpPoint_Range>
        <Output>
            <make_polars_bin_file>false</make_polars_bin_file>
            <make_polars_text_file>true</make_polars_text_file>
            <make_oppoints>false</make_oppoints>
        </Output>
        <Options>
            <Max_XFoil_Iterations>150</Max_XFoil_Iterations>
            <Repanel_Foils>true</Repanel_Foils>
            <Foil_Panels>{panels}</Foil_Panels>
        </Options>
    </Foil_Analysis>
</xflscript>
"""
    with open(path, "w", encoding="utf-8") as f:
        f.write(xml)
    return path


def read_polar(path):
    """One XFLR5/XFoil polar text file (CSV flavour) -> dict of arrays."""
    name, Re, ncrit, rows = None, None, None, []
    with open(path, encoding="utf-8", errors="ignore") as f:
        for line in f:
            m = re.search(r"Calculated polar for:\s*(.+?)\s*$", line)
            if m:
                name = m.group(1)
            m = re.search(r"Re\s*=\s*([\d.]+)\s*e\s*6", line)
            if m:
                Re = float(m.group(1)) * 1e6
            m = re.search(r"Ncrit\s*=\s*([\d.]+)", line)
            if m:
                ncrit = float(m.group(1))
            s = line.strip()
            if s and (s[0].isdigit() or s[0] == "-") and "," in s:
                try:
                    rows.append([float(v) for v in s.split(",")[:7]])
                except ValueError:
                    pass
    if not rows:
        return None
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    return {"name": name, "Re": Re, "ncrit": ncrit, "alpha": a[:, 0], "CL": a[:, 1], "CD": a[:, 2],
            "CDp": a[:, 3], "CM": a[:, 4], "xtr_top": a[:, 5], "xtr_bot": a[:, 6],
            "confidence": np.ones(len(a)), "file": path}


def run_batch(exe, keys, foil_dir, out_dir, re_list=None, ncrit=9.0, alpha=(-6.0, 16.0, 0.5),
              panels=200, project_copy=None, timeout_s=1800, verbose=True):
    """Run (or reuse) an XFLR5 batch. Returns the folder holding the polars."""
    re_list = re_list or DEFAULT_RE_GRID
    os.makedirs(out_dir, exist_ok=True)
    os.makedirs(foil_dir, exist_ok=True)
    files = [os.path.join(foil_dir, af.display_name(k).replace(" ", "_") + ".dat") for k in keys]
    for k, f in zip(keys, files):
        if not os.path.exists(f):
            af.write_dat(k, f)
    manifest = {"exe": os.path.abspath(exe), **_manifest(keys, re_list, ncrit, alpha, panels)}
    mpath = os.path.join(out_dir, "manifest.json")
    if cache_state(out_dir, keys, re_list, ncrit, alpha, panels) == "match":
        if verbose:
            print("  XFLR5 polars up to date (cached)")
        return out_dir
    shutil.rmtree(os.path.join(out_dir, "polars"), ignore_errors=True)
    script = write_script(os.path.join(out_dir, "batch_script.xml"), files, foil_dir, out_dir,
                          re_list, ncrit, alpha, panels, project_name="PoweredGlider_foils")
    if verbose:
        print(f"  running XFLR5 batch: {len(files)} foils x {len(re_list)} Reynolds numbers ...", flush=True)
    subprocess.run([exe, "-s", script], cwd=out_dir, timeout=timeout_s, check=False,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if not glob.glob(os.path.join(out_dir, "polars", "*.txt")):
        raise RuntimeError(f"XFLR5 produced no polars; see the log in {out_dir}")
    json.dump(manifest, open(mpath, "w"), indent=1)
    if project_copy:
        proj = [p for p in glob.glob(os.path.join(out_dir, "PoweredGlider_foils*", "*"))
                if os.path.isfile(p) and not p.endswith(".log")]
        if proj:
            shutil.copyfile(proj[0], project_copy)
    return out_dir


class XflrPolars:
    """All polars of a batch folder, indexed by foil key and Re."""

    def __init__(self, folder):
        self.by_key = {}
        names = {af.display_name(k): k for k in af.DISPLAY_NAMES}
        for f in glob.glob(os.path.join(folder, "polars", "*.txt")):
            p = read_polar(f)
            if p is None or p["Re"] is None or len(p["alpha"]) < 8:
                continue
            key = names.get(p["name"], (p["name"] or "").lower().replace(" ", ""))
            self.by_key.setdefault(key, {})[round(p["Re"])] = p
        for k in self.by_key:
            self.by_key[k] = dict(sorted(self.by_key[k].items()))

    def keys(self):
        return list(self.by_key)

    def res(self, key):
        return np.array(list(self.by_key[key].keys()), dtype=float)

    def count_points(self):
        return sum(len(p["alpha"]) for d in self.by_key.values() for p in d.values())

    def polar(self, key, Re, alpha_deg=None, ncrit=None):
        """Same signature as airfoils.polar. Interpolates linearly in log(Re)
        between the two neighbouring polars, on the alphas both converged at."""
        d = self.by_key[key]
        res = self.res(key)
        Re = float(np.clip(Re, res[0], res[-1]))
        j = int(np.clip(np.searchsorted(res, Re) - 1, 0, len(res) - 2))
        r0, r1 = res[j], res[j + 1]
        t = (math.log(Re) - math.log(r0)) / (math.log(r1) - math.log(r0))
        p0, p1 = d[int(r0)], d[int(r1)]
        lo = max(p0["alpha"][0], p1["alpha"][0])
        hi = min(p0["alpha"][-1], p1["alpha"][-1])
        if alpha_deg is None:
            a = np.union1d(p0["alpha"], p1["alpha"])
        else:
            a = np.asarray(alpha_deg, dtype=float)
        a = a[(a >= lo - 1e-9) & (a <= hi + 1e-9)]
        out = {"alpha": a, "confidence": np.ones(len(a))}
        for k in ("CL", "CD", "CM", "xtr_top"):
            out[k] = (1 - t) * np.interp(a, p0["alpha"], p0[k]) + t * np.interp(a, p1["alpha"], p1[k])
        out["Re"] = Re
        return out
