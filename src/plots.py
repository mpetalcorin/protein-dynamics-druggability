import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

def residue_track(df, columns, title="Residue evidence"):
    d = df.sort_values("residue")
    fig = go.Figure()
    for col in columns:
        if col in d:
            fig.add_trace(go.Scatter(
                x=d["residue"], y=d[col], mode="lines",
                name=col.replace("_"," ").title(),
                hovertemplate="Residue %{x}<br>Score %{y:.3f}<extra></extra>"
            ))
    fig.update_layout(
        title=title, height=390, hovermode="x unified",
        xaxis_title="Residue", yaxis_title="Scaled evidence",
        yaxis=dict(range=[0,1.02]), margin=dict(l=20,r=20,t=55,b=20),
        legend=dict(orientation="h", y=1.13)
    )
    return fig

def structure_scatter(df, color="druggability_score", title="3D residue map"):
    d = df.copy()
    fig = px.scatter_3d(
        d, x="x", y="y", z="z", color=color,
        hover_data=["chain","residue","resname","dyna1","pocket","md_score","mutation","network"],
        color_continuous_scale="Turbo", range_color=[0,1],
        title=title
    )
    fig.update_traces(marker=dict(size=5, opacity=.88))
    fig.update_layout(height=650, margin=dict(l=0,r=0,t=50,b=0),
                      scene=dict(xaxis_visible=False,yaxis_visible=False,zaxis_visible=False))
    return fig

def evidence_radar(row):
    labels = ["Dynamics","Pocket","MD","Mutation","Network"]
    vals = [row.get("dyna1",0), row.get("pocket",0), row.get("md_score",0),
            row.get("mutation",0), row.get("network",0)]
    vals += vals[:1]
    labels += labels[:1]
    fig = go.Figure(go.Scatterpolar(r=vals, theta=labels, fill="toself", name="Evidence"))
    fig.update_layout(height=350, polar=dict(radialaxis=dict(range=[0,1], visible=True)),
                      margin=dict(l=30,r=30,t=40,b=30), showlegend=False)
    return fig

def heatmap(df, cols=("dyna1","pocket","md_score","mutation","network"), bins=30):
    d = df.copy()
    d["bin"] = pd.cut(d["residue"], bins=bins)
    mat = d.groupby("bin", observed=True)[list(cols)].mean().T
    x = [f"{int(i.left)}–{int(i.right)}" for i in mat.columns]
    fig = go.Figure(go.Heatmap(z=mat.values, x=x,
                               y=[c.replace("_"," ").title() for c in mat.index],
                               zmin=0,zmax=1, colorscale="Turbo"))
    fig.update_layout(height=330, title="Evidence landscape", xaxis_title="Residue window",
                      margin=dict(l=20,r=20,t=55,b=20))
    return fig

def correlation(df, cols=("dyna1","pocket","md_score","mutation","network")):
    corr = df[list(cols)].corr()
    fig = px.imshow(corr, text_auto=".2f", zmin=-1,zmax=1, color_continuous_scale="RdBu_r",
                    title="Evidence concordance")
    fig.update_layout(height=430, margin=dict(l=20,r=20,t=55,b=20))
    return fig
