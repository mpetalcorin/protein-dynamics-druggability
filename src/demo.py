import numpy as np
import pandas as pd

AA3 = np.array(["ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
                "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"])

def _sigmoid(x):
    return 1/(1+np.exp(-x))

def make_demo(n=240, seed=7):
    rng = np.random.default_rng(seed)
    residue = np.arange(1, n+1)
    theta = np.linspace(0, 9*np.pi, n)
    x = 25*np.cos(theta) + rng.normal(0, 1.8, n)
    y = 25*np.sin(theta) + rng.normal(0, 1.8, n)
    z = np.linspace(-32, 32, n) + 5*np.sin(theta/2) + rng.normal(0, 1.5, n)

    # Three dynamic regions, one strong cryptic/allosteric site around 145-170.
    dyn = (
        0.10
        + 0.50*np.exp(-0.5*((residue-62)/11)**2)
        + 0.78*np.exp(-0.5*((residue-156)/13)**2)
        + 0.35*np.exp(-0.5*((residue-208)/8)**2)
        + rng.normal(0, .045, n)
    )
    dyn = np.clip(dyn, 0, 1)

    md_rmsf = np.clip(0.8 + 2.7*dyn + rng.normal(0,.30,n), .3, 5.5)
    md_score = np.clip((md_rmsf-.3)/(5.5-.3),0,1)

    pocket = (
        0.08
        + 0.28*np.exp(-0.5*((residue-62)/9)**2)
        + 0.86*np.exp(-0.5*((residue-158)/9)**2)
        + 0.22*np.exp(-0.5*((residue-207)/10)**2)
        + rng.normal(0,.04,n)
    )
    pocket = np.clip(pocket,0,1)

    mutation = np.clip(
        0.13 + 0.56*np.exp(-0.5*((residue-160)/15)**2)
        + 0.35*np.exp(-0.5*((residue-95)/11)**2)
        + rng.normal(0,.055,n), 0,1
    )
    network = np.clip(
        0.10 + 0.70*np.exp(-0.5*((residue-151)/19)**2)
        + 0.27*np.exp(-0.5*((residue-82)/20)**2)
        + rng.normal(0,.045,n),0,1
    )
    conservation = np.clip(0.15 + 0.55*mutation + rng.normal(0,.08,n),0,1)

    df = pd.DataFrame({
        "chain":"A",
        "residue":residue,
        "resname":rng.choice(AA3,n),
        "x":x, "y":y, "z":z,
        "dyna1":dyn,
        "md_rmsf":md_rmsf,
        "md_score":md_score,
        "pocket":pocket,
        "mutation":mutation,
        "network":network,
        "conservation":conservation,
    })
    return df
