from pathlib import Path
import os, re, json, tempfile
import numpy as np
import pandas as pd
from .io_utils import run_command

def run_dyna1(pdb_path, chain="A", name="target"):
    repo = os.getenv("DYNA1_REPO")
    if not repo:
        raise RuntimeError("Set DYNA1_REPO to the cloned WaymentSteeleLab/Dyna-1 repository.")
    repo = Path(repo)
    cmd = ["python", "dyna1.py", "--pdb", str(Path(pdb_path).resolve()),
           "--chain", chain, "--name", name, "--use_pdb_seq", "--write_to_pdb"]
    code, out, err = run_command(cmd, cwd=repo, timeout=7200)
    if code != 0:
        raise RuntimeError(f"Dyna-1 failed:\n{err[-3000:]}")
    # Output conventions may evolve. Search likely CSV/TSV prediction files by name.
    candidates = list(repo.rglob(f"*{name}*.csv")) + list(repo.rglob(f"*{name}*.tsv"))
    if not candidates:
        return {"stdout":out, "stderr":err, "prediction_file":None}
    return {"stdout":out, "stderr":err, "prediction_file":str(max(candidates,key=lambda p:p.stat().st_mtime))}

def run_p2rank(pdb_path, out_dir, alphafold=False):
    binary = os.getenv("P2RANK_BIN","prank")
    cmd = [binary, "predict", "-f", str(Path(pdb_path).resolve()), "-o", str(Path(out_dir).resolve())]
    if alphafold:
        cmd += ["-c", "alphafold"]
    code, out, err = run_command(cmd, timeout=3600)
    if code != 0:
        raise RuntimeError(f"P2Rank failed:\n{err[-3000:]}")
    files = list(Path(out_dir).rglob("*_predictions.csv"))
    return files[0] if files else None

def run_fpocket(pdb_path):
    binary = os.getenv("FPOCKET_BIN","fpocket")
    code, out, err = run_command([binary, "-f", str(Path(pdb_path).resolve())], timeout=3600)
    if code != 0:
        raise RuntimeError(f"fpocket failed:\n{err[-3000:]}")
    return out

def analyze_md(topology_path, trajectory_path):
    try:
        import MDAnalysis as mda
        from MDAnalysis.analysis.rms import RMSF
    except ImportError:
        raise RuntimeError("Install requirements-md.txt for trajectory analysis.")
    u = mda.Universe(topology_path, trajectory_path)
    ca = u.select_atoms("protein and name CA")
    if len(ca) == 0:
        raise RuntimeError("No protein C-alpha atoms found.")
    ca.positions -= ca.center_of_mass()
    rmsf = RMSF(ca).run().results.rmsf
    rows = []
    for atom, val in zip(ca, rmsf):
        rows.append({"chain": getattr(atom,"chainID","") or getattr(atom,"segid","A"),
                     "residue": int(atom.resid), "md_rmsf": float(val)})
    df = pd.DataFrame(rows)
    lo, hi = df.md_rmsf.quantile(.05), df.md_rmsf.quantile(.95)
    df["md_score"] = ((df.md_rmsf-lo)/(hi-lo if hi>lo else 1)).clip(0,1)
    return df
