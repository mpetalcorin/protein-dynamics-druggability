from pathlib import Path
import io, json, subprocess, tempfile, os
import numpy as np
import pandas as pd
import requests
from Bio.PDB import PDBParser

def parse_pdb_residues(pdb_bytes_or_path, chain=None):
    if isinstance(pdb_bytes_or_path, (bytes, bytearray)):
        handle = io.StringIO(pdb_bytes_or_path.decode("utf-8", errors="ignore"))
    else:
        handle = str(pdb_bytes_or_path)
    structure = PDBParser(QUIET=True).get_structure("protein", handle)
    rows = []
    model = next(structure.get_models())
    for ch in model:
        if chain and ch.id != chain:
            continue
        for res in ch:
            if "CA" not in res:
                continue
            het, resseq, icode = res.id
            if het.strip():
                continue
            xyz = res["CA"].coord
            rows.append(dict(chain=ch.id, residue=int(resseq), resname=res.resname,
                             x=float(xyz[0]), y=float(xyz[1]), z=float(xyz[2])))
    return pd.DataFrame(rows)

def fetch_pdb(pdb_id):
    url = f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    return r.content

def fetch_alphafold(uniprot_id):
    # Current AlphaFold DB file naming convention; caller should handle HTTP errors.
    uid = uniprot_id.upper().strip()
    urls = [
        f"https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-model_v6.pdb",
        f"https://alphafold.ebi.ac.uk/files/AF-{uid}-F1-model_v4.pdb",
    ]
    last = None
    for url in urls:
        try:
            r = requests.get(url, timeout=30)
            if r.ok:
                return r.content
            last = RuntimeError(f"{r.status_code} from {url}")
        except Exception as e:
            last = e
    raise last or RuntimeError("AlphaFold model unavailable")

def call_esmfold(sequence):
    endpoint = os.getenv("ESMFOLD_ENDPOINT")
    if not endpoint:
        raise RuntimeError("Set ESMFOLD_ENDPOINT to a local/remote ESMFold-compatible service.")
    r = requests.post(endpoint, json={"sequence":sequence}, timeout=600)
    r.raise_for_status()
    if "application/json" in r.headers.get("content-type",""):
        obj = r.json()
        pdb = obj.get("pdb") or obj.get("structure")
        if not pdb:
            raise RuntimeError("Endpoint JSON did not contain 'pdb' or 'structure'.")
        return pdb.encode()
    return r.content

def merge_evidence(base, other, value_cols, on=("chain","residue")):
    cols = [c for c in on if c in other.columns] + [c for c in value_cols if c in other.columns]
    if not cols:
        return base
    keys = [c for c in on if c in base.columns and c in other.columns]
    if not keys:
        keys = ["residue"] if "residue" in base.columns and "residue" in other.columns else []
    if not keys:
        raise ValueError("No merge key found. Provide at least a residue column.")
    return base.merge(other[cols].drop_duplicates(keys), on=keys, how="left", suffixes=("","_new"))

def run_command(cmd, cwd=None, timeout=3600):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    return p.returncode, p.stdout, p.stderr
