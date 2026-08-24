import streamlit.components.v1 as components

def show_pdb(pdb_text, style="cartoon", height=620):
    # Uses 3Dmol.js from CDN. If external scripts are blocked, the Plotly residue map remains available.
    escaped = pdb_text.replace("\\","\\\\").replace("`","\\`").replace("${","\\${")
    html = f"""
    <div id="viewer" style="width:100%;height:{height}px;position:relative;border-radius:18px;overflow:hidden;"></div>
    <script src="https://3Dmol.org/build/3Dmol-min.js"></script>
    <script>
      let viewer = $3Dmol.createViewer("viewer", {{backgroundColor:"#07111F"}});
      viewer.addModel(`{escaped}`, "pdb");
      viewer.setStyle({{}}, {{{style}:{{color:"spectrum"}}}});
      viewer.zoomTo();
      viewer.render();
    </script>
    """
    components.html(html, height=height)
