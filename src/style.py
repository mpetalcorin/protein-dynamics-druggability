import streamlit as st

CSS = """
<style>
.block-container {padding-top: 1.25rem; padding-bottom: 3rem; max-width: 1500px;}
[data-testid="stSidebar"] {border-right: 1px solid rgba(255,255,255,.08);}
.hero {
  padding: 22px 26px; border-radius: 22px;
  background: radial-gradient(circle at 15% 20%, rgba(38,205,255,.22), transparent 35%),
              radial-gradient(circle at 85% 0%, rgba(173,91,255,.20), transparent 34%),
              linear-gradient(135deg, rgba(15,31,52,.96), rgba(6,15,27,.96));
  border: 1px solid rgba(130,220,255,.18);
  box-shadow: 0 18px 50px rgba(0,0,0,.23);
  margin-bottom: 18px;
}
.hero h1 {font-size: 2.1rem; margin: 0 0 .35rem 0; letter-spacing: -.03em;}
.hero p {margin:0; opacity:.82; font-size:1.02rem;}
.pill {display:inline-block; padding:5px 10px; margin:4px 4px 0 0; border-radius:999px;
       border:1px solid rgba(255,255,255,.14); background:rgba(255,255,255,.055); font-size:.78rem;}
.small-note {opacity:.72; font-size:.86rem;}
div[data-testid="stMetric"] {
  background: linear-gradient(180deg, rgba(255,255,255,.045), rgba(255,255,255,.015));
  border: 1px solid rgba(255,255,255,.08); padding: 13px 15px; border-radius: 17px;
}
.card {
  padding:16px 18px; border-radius:18px; border:1px solid rgba(255,255,255,.08);
  background:rgba(255,255,255,.025);
}
hr {border-color: rgba(255,255,255,.08);}
</style>
"""

def apply_style():
    st.markdown(CSS, unsafe_allow_html=True)

def hero(title, subtitle, pills=()):
    chips = "".join([f'<span class="pill">{p}</span>' for p in pills])
    st.markdown(
        f'<div class="hero"><h1>{title}</h1><p>{subtitle}</p><div>{chips}</div></div>',
        unsafe_allow_html=True,
    )
