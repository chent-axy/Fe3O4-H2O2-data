"""用项目内的 DFTViz 和本机 Edge 离线采集图 1、2。运行 python -B capture.py。"""
import base64
import os
import io
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image

from measure import BASE, LABELS, NAVY, PAIRS, STATES, distance, load, plt

sys.path.insert(0, os.environ.get("DFTVIZ_DIR", str(BASE.parent / "DTFViz")))
import structure


EDGE = Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")
OPTIONS = {
    "show_bonds": True,
    "bond_cutoffs": {"Fe-O": 2.50, "O-O": 1.65, "O-H": 1.22, "Fe-Fe": 0, "Fe-H": 0, "H-H": 0},
}
VIEWS = {
    "sites": {"azimuth": 35, "elevation": 44, "center": [1.02, -1.15, 1.43]},
    "shells": {"azimuth": 125, "elevation": 29, "center": [0, 0, -0.22]},
}


def viewer_data():
    data = structure.model(BASE, {
        "view": {"title": "Fe₃O₄(001) · R / I / P1"},
        "structures": {state: f"data/CP2K_{state}.cif" for state in STATES},
        "structure": OPTIONS,
    })
    data["pairs"] = PAIRS + [(1, 41)]
    data["cameras"] = VIEWS
    for frame in data["frames"]:
        atoms = load("CP2K", frame["name"])
        frame["check"] = [f"{distance(atoms, i, j):.4f}" for i, j in data["pairs"]]
        # 将相邻晶胞的配位氧移至 Fe1 附近，用同一镜像画完整的 Fe–O 连线。
        atoms.positions = atoms.get_distances(0, range(len(atoms)), mic=True, vector=True)
        atoms.pbc = False
        frame["positions"] = atoms.positions.tolist()
        frame["bonds"] = structure.bond_segments(atoms, data["styles"], OPTIONS)
        frame["shell"] = [j for i, j in frame["bonds"] if i == 0]
        assert sorted(frame["shell"]) == [40, 42, 43, 45, 51] + ([] if frame["name"] == "R" else [95])
    return data


# 用原查看器的测距、图层筛选、球棍绘制和 PNG 导出功能，统一正交相机和坐标范围。
CAPTURE = """
<script>
// 为正交印刷图在 DFTViz 的球面网格上采用固定方向的顶点着色。
function shade(hex,normal,eye,right,up) {
  const dot = v => v.reduce((s,x,i) => s+x*normal[i],0);
  const light = -0.78*dot(eye)-0.39*dot(right)+0.49*dot(up);
  const shine = Math.pow(Math.max(0,-0.94*dot(eye)-0.21*dot(right)+0.27*dot(up)),30);
  const rgb = hex.slice(1).match(/../g).map(c =>
    Math.min(255, Math.round(parseInt(c,16)*(0.56+0.57*Math.max(0,light))+100*shine)));
  return `rgb(${rgb.join(",")})`;
}
async function capturePanels() {
  await window.viewerReady;
  const output = {};
  Object.assign(sphere, unitSphere(32));
  styles.H.color = "#c0cad5";
  for (const item of frames) {
    frame = item;
    model.pairs.forEach(([i,j],k) => {
      $("from").value = i-1;
      $("to").value = j-1;
      distance();
      if ($("distance").textContent.split(" ")[0] !== frame.check[k])
        throw Error(`Distance mismatch: ${frame.name} ${i} ${j}`);
    });
    for (const group of ["sites", "shells"]) {
      const shell = group === "shells";
      activeLayer = {ids: shell ? [0,...frame.shell] : [0,13,95,96,98,101]};
      const {azimuth,elevation,center} = model.cameras[group];
      const [az,el] = [azimuth,elevation].map(a => a*Math.PI/180);
      const eye = [Math.cos(az)*Math.cos(el),Math.sin(az)*Math.cos(el),Math.sin(el)];
      const right = [Math.sin(az),-Math.cos(az),0];
      const up = [-Math.cos(az)*Math.sin(el),-Math.sin(az)*Math.sin(el),Math.cos(el)];
      const view = camera(times(eye,-1.6));
      view.projection = {type:"orthographic"};
      $("size").value = shell ? 0.9 : 0.8;
      await draw(view);
      const scene = plot.layout.scene;
      scene.annotations = [];
      ["xaxis","yaxis","zaxis"].forEach((axis,i) => {
        scene[axis].range = [center[i]-2.5,center[i]+2.5];
      });
      const traces = plot.data.slice();
      const mesh = traces[0];
      mesh.lighting = {ambient:1,diffuse:0,specular:0,fresnel:0};
      const highlight = shell ? "O96" : "H99";
      mesh.vertexcolor = mesh.vertexcolor.map((c,i) => {
        const base = mesh.customdata[i]===highlight ? (shell ? "#009e90" : "#ffb31e") : c;
        return shade(base,sphere.vertices[i%sphere.vertices.length],eye,right,up);
      });
      traces[1].line = {color:"#647e96",width:15};
      if (shell) {
        const ring = [40,42,45,43];
        const edges = ring.map((i,k) => [i,ring[(k+1)%4]]);
        for (const cap of frame.shell.filter(i => !ring.includes(i)))
          for (const i of ring) edges.push([i,cap]);
        traces.push(lines(edges.map(([i,j]) => [frame.positions[i],frame.positions[j]]),"#aabfce",4));
      }
      await Plotly.react(plot,traces,{...plot.layout,scene,width:650,height:650,autosize:false,
                                    paper_bgcolor:"#ffffff"});
      output[group+"_"+frame.name] = await Plotly.toImage(plot,{format:"png",scale:2,width:650,height:650});
    }
  }
  return output;
}
function finish(result) {
  const pre = document.createElement("pre");
  pre.id = "captures";
  pre.textContent = JSON.stringify(result);
  document.body.replaceChildren(pre);
}
capturePanels().then(finish).catch(e => finish({error:String(e),stack:e.stack}));
</script>
"""


def export_images(data):
    with TemporaryDirectory(dir=BASE, ignore_cleanup_errors=True) as temp:
        local = Path(temp)
        page = local / "viewer.html"
        page.write_text(structure.viewer_html(data).replace("</html>", CAPTURE + "</html>"), encoding="utf8")
        run = subprocess.run([
            str(EDGE), "--headless", "--no-first-run", "--disable-background-networking",
            "--use-angle=swiftshader", "--enable-unsafe-swiftshader", "--dump-dom",
            "--virtual-time-budget=30000", f"--user-data-dir={local / 'profile'}", page.as_uri()
        ], capture_output=True, timeout=55, check=True)
        found = re.search(rb'<pre id="captures">(.+?)</pre>', run.stdout)
        if not found:
            raise RuntimeError(run.stderr[-1000:], run.stdout[-300:])
        images = json.loads(found[1])
        if "error" in images:
            raise RuntimeError(images)
        for key, uri in images.items():
            image = Image.open(io.BytesIO(base64.b64decode(uri.split(",")[1]))).convert("RGB")
            if min(image.getextrema()[0]) > 150:
                raise ValueError(f"{key} 未成功渲染")
            image.save(BASE / "figures" / f"DFTViz_{key}.png")
        print("DFTViz 已核对 21 个最小镜像距离，采集完成", list(images))


def assemble(data, group):
    """按视图的正交变换添加矢量标注，球棍图取自 DFTViz 导出的原始 PNG。"""
    shell = group == "shells"
    view = VIEWS[group]
    az, el = np.radians([view["azimuth"], view["elevation"]])
    projection = np.array([
        [np.sin(az), -np.cos(az), 0],
        [-np.cos(az) * np.sin(el), -np.sin(az) * np.sin(el), np.cos(el)],
    ])
    panel_width = 5.65
    panel_height = 5.50 if shell else 4.75
    fig = plt.figure(figsize=(6.5, 6.5 * panel_height / (3 * panel_width)))
    for index, frame in enumerate(data["frames"]):
        state = frame["name"]
        ax = fig.add_axes([index / 3, 0, 1 / 3, 1])
        with Image.open(BASE / "figures" / f"DFTViz_{group}_{state}.png") as image:
            ax.imshow(np.asarray(image), extent=(-5, 5, -5, 5), interpolation="none")
        ax.set_xlim(-panel_width/2, panel_width/2)
        ax.set_ylim(-panel_height/2, panel_height/2)
        ax.axis("off")
        positions = (np.array(frame["positions"]) - view["center"]) @ projection.T
        if shell:
            title = f"{state}    FeO$_{{{len(frame['shell'])}}}$"
            offsets = {1: (0, -0.03), 41: (0.77, -0.15), 43: (-0.05, -0.59),
                       44: (0.07, 0.60), 46: (-0.39, 0.58), 52: (-0.83, -0.06)}
            if 95 in frame["shell"]:
                offsets[96] = (0.83, 0.02)
        else:
            oxygen_distance = np.linalg.norm(np.subtract(frame["positions"][95], frame["positions"][96]))
            title = f"{state}    O–O  {oxygen_distance:.3f} Å"
            offsets = {1: (0, -0.73), 14: (0, -0.73), 96: (-0.14, 0.57),
                       97: (0.78, -0.06), 99: (0, -0.50), 102: (0.82, 0.03)}
            if state == "R":
                offsets[96] = (-0.69, 0.30)
        ax.text(0, panel_height/2-0.25, title, ha="center", va="center",
                weight="bold", fontsize=9, color=NAVY)
        for site, offset in offsets.items():
            x, y = positions[site-1] + offset
            color = {99: "#915408", 102: "#536a80"}.get(site, NAVY)
            if shell:
                color = {1: "white", 96: "#006d69"}.get(site, NAVY)
            ax.text(x, y, LABELS[site-1], color=color, ha="center", va="center",
                    fontsize=7 if shell and site == 1 else 8,
                    weight="bold" if site == 99 or (shell and site == 96) else "normal")
    fig.savefig(BASE / "figures" / f"{group}.pdf", metadata={"Subject": "DFTViz · CP2K"})
    plt.close(fig)


if __name__ == "__main__":
    model = viewer_data()
    export_images(model)
    for view_name in VIEWS:
        assemble(model, view_name)
