"""Guard for the public-repository rules (README.md): no site paths, hosts, accounts, connection details, internal
document numbers or dataset names, and no data dumps. Scans every tracked file except this one."""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SELF = Path(__file__).resolve()

# (name, pattern): each is something a public study script must take from an environment variable or a CLI
# argument instead, or must not carry at all.
FORBIDDEN = [
    ("site path", r"(?<![\w.])/(home|scratch|project|standard|pnfs|cvmfs|nfs|Users|exp/mu2e|data/mu2e)/"),
    ("home-relative path", r"~/(mu2e|scratch|remote)"),
    ("cluster or host name", r"\b(rivanna|afton|gpvm\d*|mu2ebuild\d*|login\d*\.hpc)\b"),
    ("institution host", r"\.(virginia\.edu|fnal\.gov)\b"),
    ("Slurm account", r"--account[= ]\s*[A-Za-z]|#SBATCH\s+(-A|--account)\b"),
    ("Kerberos", r"\b(kinit|klist|krb5\w*|KRB5CCNAME)\b"),
    ("ssh detail", r"\bssh\s+(-\w+\s+)*\S+@|ssh[_-]slots|\.ssh/"),
    ("internal document number", r"(?i)docdb[\s#:-]*\d{3,}|mu2e-doc-\d+"),
    ("dataset name", r"\b(sim|dts|dig|mcs|nts|rec|cnf|bck)\.mu2e\.\w+"),
]
DATA_SUFFIXES = {".npz", ".npy", ".root", ".art", ".h5", ".hdf5", ".pkl", ".pickle", ".parquet", ".feather"}
MAX_BYTES = 300_000


def _tracked():
    try:
        out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, check=True, capture_output=True).stdout
        files = [ROOT / p for p in out.decode().split("\0") if p]
    except (OSError, subprocess.CalledProcessError):
        files = [p for p in ROOT.rglob("*") if p.is_file() and ".git" not in p.parts]
    return [p for p in files if p.resolve() != SELF and p.exists()]


FILES = _tracked()


def test_found_files():
    assert any(p.name == "pyproject.toml" for p in FILES)


@pytest.mark.parametrize("name,pattern", FORBIDDEN, ids=[n for n, _ in FORBIDDEN])
def test_no_private_details(name, pattern):
    rx = re.compile(pattern)
    hits = []
    for p in FILES:
        if p.suffix.lower() in {".png", ".pdf", ".jpg", ".jpeg", ".gif"}:
            continue
        try:
            text = p.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        for n, line in enumerate(text.splitlines(), 1):
            if rx.search(line):
                hits.append(f"{p.relative_to(ROOT)}:{n}: {line.strip()[:120]}")
    assert not hits, f"{name} in public files:\n" + "\n".join(hits)


def test_no_data_dumps():
    bad = [str(p.relative_to(ROOT)) for p in FILES
           if p.suffix.lower() in DATA_SUFFIXES or p.stat().st_size > MAX_BYTES]
    assert not bad, "data files or oversized files tracked: " + ", ".join(bad)
