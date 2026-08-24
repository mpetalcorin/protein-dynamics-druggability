import numpy as np
import pandas as pd
import networkx as nx

def residue_network(df, distance_cutoff=10.0):
    xyz = df[["x","y","z"]].to_numpy(float)
    G = nx.Graph()
    for i,row in df.reset_index(drop=True).iterrows():
        G.add_node(i, residue=int(row.residue), dyna1=float(row.get("dyna1",0)))
    # O(n^2), intentionally simple for interactive single-protein use.
    for i in range(len(xyz)):
        delta = xyz[i+1:] - xyz[i]
        dist = np.sqrt((delta*delta).sum(axis=1))
        js = np.where(dist <= distance_cutoff)[0] + i + 1
        for j in js:
            # Dynamic co-membership rewards edges linking flexible residues.
            w = 1.0/(np.linalg.norm(xyz[i]-xyz[j])+1e-6)
            G.add_edge(i,j,weight=w)
    bet = nx.betweenness_centrality(G, k=min(80,len(G)) if len(G)>80 else None,
                                    normalized=True, seed=7)
    out = df.copy().reset_index(drop=True)
    vals = np.array([bet.get(i,0) for i in range(len(out))])
    if vals.max() > vals.min():
        vals = (vals-vals.min())/(vals.max()-vals.min())
    out["network"] = vals
    return G, out
