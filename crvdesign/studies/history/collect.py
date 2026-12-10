"""Collect the reproduction scan jobs into one results file (curves of inefficiency against layer offset).

    python -m crvdesign.studies.history.collect RUN_DIR OUT.json

RUN_DIR holds one directory per job (nested directories are joined with '_' into the job name), each with
summary.json (per point and sector: inefficiency per muon crossing every layer, :func:`..denominators.per_crossing`),
scan.json (the scan tool's record), repro.json (the geometry edits) and optionally split.json (:mod:`.split`). Only
these small files are read; the per-muon files can stay in the run area.

Per job, the metadata come from the files rather than from the job name: the geometry edits (repro.json), the sign
of the offsets (negated when the offset directions were flipped), and the precision (scan.json ``dtype`` if present,
else a ``_f32`` suffix of the job name). Jobs without summary.json are skipped.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path


def job_meta(name, scan, rep):
    edits = rep.get("edits") or {}
    m = dict(job=name, sign=-1 if "crs.offsetDirection*" in edits else 1,
             dtype=scan.get("dtype") or ("float32" if name.endswith("_f32") else "float64"),
             only_sectors=rep.get("only_sectors") or "")
    for key, short in (("crs.gapBetweenModules", "gap_modules"), ("crs.gapLarge", "gap_large"),
                       ("crs.gapSmall", "gap_small"), ("crs.scintillatorBarWidth", "bar_width")):
        if key in edits:
            m[short] = edits[key]["new"]
    return m


def _offset(design):
    """The layer offset of a scan point: its design is a list of 'key=value' words."""
    return float(next(w.split("=", 1)[1] for w in design if w.startswith("layer_offset=")))


def job_curves(summary, sign=1):
    curves = {}
    for r in summary["rows"]:
        off = sign * _offset(r["design"])
        for sec, labs in r["sectors"].items():
            for lab, v in labs.items():
                c = curves.setdefault(sec, {}).setdefault(lab, dict(offset=[], ineff=[], err=[], n=[], d=[], d_err=[]))
                c["offset"].append(off)
                for k in ("ineff", "err", "n"):
                    c[k].append(v[k])
                c["d"].append(v.get("d"))
                c["d_err"].append(v.get("d_err"))
    for sec in curves.values():
        for c in sec.values():
            o = sorted(range(len(c["offset"])), key=lambda i: c["offset"][i])
            for k in c:
                c[k] = [c[k][i] for i in o]
    return curves


def split_curves(split):
    out = {}
    for r in split["rows"]:
        for reg in ("US", "DS", "all"):
            for lab, v in r[reg].items():
                c = out.setdefault(reg, {}).setdefault(lab, dict(offset=[], ineff=[], err=[], n=[]))
                c["offset"].append(r["offset"])
                for k in ("ineff", "err", "n"):
                    c[k].append(v[k])
    return out


def collect(run):
    run = Path(run)
    out = {}
    for sj in sorted(run.glob("**/summary.json")):
        job = sj.parent
        name = str(job.relative_to(run)).replace("/", "_")
        summary = json.loads(sj.read_text())
        scan = json.loads((job / "scan.json").read_text()) if (job / "scan.json").exists() else {}
        rep = json.loads((job / "repro.json").read_text()) if (job / "repro.json").exists() else {}
        m = job_meta(name, scan, rep)
        split = json.loads((job / "split.json").read_text()) if (job / "split.json").exists() else None
        out[name] = dict(meta=m, split=split_curves(split) if split else None, ref=summary.get("ref"),
                         complete=scan.get("complete"), n_muons=scan.get("n_muons"),
                         pe_thresholds=scan.get("pe_thresholds"), finder_arms=scan.get("finder_arms"),
                         edits=rep.get("edits"), curves=job_curves(summary, m["sign"]))
        print(f"{name}: {len(summary['rows'])} points, complete={scan.get('complete')}")
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit(__doc__)
    res = collect(argv[0])
    Path(argv[1]).parent.mkdir(parents=True, exist_ok=True)
    Path(argv[1]).write_text(json.dumps(res, indent=0))


if __name__ == "__main__":
    main()
