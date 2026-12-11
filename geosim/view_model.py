"""読み込んだモデルを 3D 表示するビューア（自己完結 HTML + WebGL）。

依存ライブラリなし（標準ライブラリと numpy のみ）。HTML を書き出してブラウザで開く。
matplotlib / pyvista を入れずに済ませているのは、この環境に入っていないため
（`pip install` を前提にしたくない）。将来 GUI を Web ベースにするならこれが土台になる。

表示内容:
  ・面（**計算で使う同一平面パッチの外周だけ**を線で描く。三角形の辺は描かない）
  ・法線ベクトル（矢印。パッチごとに 1 本）
  ・**法線の裏側を別色で塗る** ← 向きの誤りが一目で分かる
  ・レイヤ別の色分け・表示切り替え
  ・音源 / 受音点
操作: ドラッグで回転、ホイールで拡大縮小、右ドラッグ（または Shift+ドラッグ）で平行移動

使い方:
    python view_model.py ..\\test2.dxf
    python view_model.py ..\\test.dxf --absorption ..\\absorption.csv --out model.html
"""

import argparse
import json
import os
import webbrowser

import numpy as np

import mesh_method as mm
import read_dxffile as rd

# レイヤの色（順に割り当て）。彩度を抑えて法線の裏色（赤）と混ざらないようにしている
LAYER_PALETTE = [
    "#5B8FF9", "#61DDAA", "#F6BD16", "#7262FD", "#78D3F8",
    "#9661BC", "#F6903D", "#008685", "#F08BB4", "#B4C6E7",
]


def _hex_to_rgb(code):
    code = code.lstrip("#")
    return [int(code[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]


def _summary_text(model, patch_of_face):
    """画面に出す概要。★三角形の枚数は出さず、**計算で使う面（パッチ）の数**を出す
    （三角形で計算していると誤解させないため。2026-09-24 ユーザー指摘）。"""
    count = int(np.max(patch_of_face)) + 1 if len(patch_of_face) else 0
    lines = [f"面（計算で使う同一平面パッチ）: {count} 面"]
    lines += [line for line in model.summary().splitlines()
              if not line.startswith(("三角形", "レイヤ別の枚数"))]
    return "\n".join(lines)


def build_payload(model, normal_ratio=0.06, layer_colors=None):
    """DxfModel から HTML に埋め込む JSON 用の dict を作る。

    layer_colors … {レイヤ名: "#RRGGBB"}。渡したレイヤはその色、無いレイヤは従来どおり順に配る"""
    mesh = model.mesh
    if not mesh:
        raise ValueError("表示できる三角形がありません")

    layers = sorted({t.material for t in mesh})
    layer_color = {name: LAYER_PALETTE[i % len(LAYER_PALETTE)]
                   for i, name in enumerate(layers)}
    for name, color in (layer_colors or {}).items():
        if name in layer_color:
            layer_color[name] = "#" + str(color).lstrip("#")

    lo = model.extents[0]
    hi = model.extents[1]
    diag = float(np.linalg.norm(hi - lo)) or 1.0
    arrow_len = diag * normal_ratio

    # ★★**三角形の辺は描かない**（2026-09-24 ユーザー指摘「計算上三角形要素で
    #   見てないのであれば，三角形要素の表示はやめてほしい。計算をこのモデルで
    #   行っていると勘違いしてしまいます」）。交差判定は同一平面パッチ単位
    #   （`mesh_method.PatchArrays`）なので、**計算と同じ割り方**
    #   （`coplanar_patches`。同一平面＋連結＋同じ材料＋同じ向き）で
    #   パッチを作り、その外周だけを線にする。面の塗りは三角形のまま（WebGL の都合）
    triangles = [np.asarray(t.vertexes, dtype=float) for t in mesh]
    face_normals = np.array([np.asarray(t.normal, dtype=float) for t in mesh])
    patch_of_face = mm.coplanar_patches(
        [tuple(v) for v in triangles], face_normals, [t.material for t in mesh])

    anchor = mm.anchor_faces(triangles, patch_of_face)

    positions, normals, colors = [], [], []
    edges = []
    arrows = []
    ranges = []
    patch_counts = {}

    # レイヤごとに固めて並べる。こうすると「レイヤの表示切り替え」が
    # 描画範囲を飛ばすだけで済み、シェーダ側に細工が要らない
    for name in layers:
        rgb = _hex_to_rgb(layer_color[name])
        face_start = len(positions) // 3
        edge_start = len(edges) // 3
        arrow_start = len(arrows) // 3
        faces = [j for j, m in enumerate(mesh) if m.material == name]

        for j in faces:
            v = triangles[j]
            n = face_normals[j]
            for k in range(3):
                positions.extend(v[k].tolist())
                normals.extend(n.tolist())
                colors.extend(rgb)

        # パッチごとに外周（パッチの中で 1 回しか現れない辺）と法線の矢印を 1 本
        patches = sorted({int(patch_of_face[j]) for j in faces})
        patch_counts[name] = len(patches)
        for p in patches:
            members = [j for j in faces if patch_of_face[j] == p]
            seen = {}
            for j in members:
                v = triangles[j]
                for a, b in ((0, 1), (1, 2), (2, 0)):
                    ka, kb = tuple(np.round(v[a], 9)), tuple(np.round(v[b], 9))
                    key = (ka, kb) if ka <= kb else (kb, ka)
                    seen[key] = seen.get(key, 0) + 1
            for (ka, kb), count in seen.items():
                if count == 1:
                    edges.extend(ka)
                    edges.extend(kb)

            # 矢印の根元は**いちばん大きい三角形の重心**（`mm.anchor_faces`）
            big = anchor[p]
            n = face_normals[big]
            centre = triangles[big].mean(axis=0)
            tip = centre + n * arrow_len
            arrows.extend(centre.tolist())
            arrows.extend(tip.tolist())

            ref = np.array([0.0, 0.0, 1.0])
            if abs(float(np.dot(ref, n))) > 0.9:
                ref = np.array([1.0, 0.0, 0.0])
            side = np.cross(n, ref)
            side = side / (np.linalg.norm(side) or 1.0)
            for sign in (1.0, -1.0):
                back = tip - n * arrow_len * 0.3 + side * arrow_len * 0.15 * sign
                arrows.extend(tip.tolist())
                arrows.extend(back.tolist())

        ranges.append({
            "faceStart": face_start, "faceCount": len(positions) // 3 - face_start,
            "edgeStart": edge_start, "edgeCount": len(edges) // 3 - edge_start,
            "arrowStart": arrow_start, "arrowCount": len(arrows) // 3 - arrow_start,
        })

    return {
        "positions": positions,
        "normals": normals,
        "colors": colors,
        "edges": edges,
        "arrows": arrows,
        "layers": [dict({"name": name, "color": layer_color[name],
                         "count": patch_counts.get(name, 0)}, **ranges[i])
                   for i, name in enumerate(layers)],
        "source": [p.tolist() for p in model.source_points],
        "receiver": [p.tolist() for p in model.receiver_points],
        "bbox": [lo.tolist(), hi.tolist()],
        "arrowLength": arrow_len,
        "summary": _summary_text(model, patch_of_face),
        "patchCount": int(patch_of_face.max()) + 1 if len(patch_of_face) else 0,
    }


HTML_TEMPLATE = r"""<meta charset="utf-8">
<title>__TITLE__</title>
<style>
:root{
  --bg:#0E1319; --panel:#161D26; --panel-2:#1D2732; --rule:#2A3542;
  --ink:#E4EAF1; --ink-2:#A8B5C4; --muted:#7C8B9C; --accent:#F6BD16;
  --front:#5B8FF9; --back:#C2453C;
  --mono:ui-monospace,"SFMono-Regular",Consolas,monospace;
  --sans:"Hiragino Kaku Gothic ProN","Yu Gothic","Meiryo",system-ui,sans-serif;
}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font-family:var(--sans);overflow:hidden}
#wrap{position:fixed;inset:0;display:flex}
canvas{flex:1;min-width:0;min-height:0;display:block;cursor:grab;background:var(--bg)}
canvas.dragging{cursor:grabbing}

#panel{
  width:300px;flex:none;background:var(--panel);border-left:1px solid var(--rule);
  overflow-y:auto;padding:18px 18px 28px;font-size:13px;line-height:1.7;
}
#panel h1{font-size:15px;margin:0 0 4px;font-weight:700}
#panel .sub{color:var(--muted);font-size:11.5px;margin:0 0 18px;word-break:break-all}
#panel h2{
  font-size:10.5px;letter-spacing:.14em;text-transform:uppercase;color:var(--accent);
  margin:22px 0 9px;padding-bottom:6px;border-bottom:1px solid var(--rule);font-weight:700;
}
#panel h2:first-of-type{margin-top:0}
label.row{display:flex;align-items:center;gap:9px;padding:3px 0;cursor:pointer;user-select:none}
label.row:hover{color:#fff}
input[type=checkbox]{accent-color:var(--accent);width:14px;height:14px;flex:none;margin:0}
.swatch{width:11px;height:11px;border-radius:2px;flex:none;border:1px solid rgba(255,255,255,.25)}
.count{margin-left:auto;color:var(--muted);font-family:var(--mono);font-size:11px}
.legend{display:flex;align-items:center;gap:9px;padding:3px 0}
.btns{display:grid;grid-template-columns:1fr 1fr;gap:6px;margin-top:4px}
button{
  font-family:var(--sans);font-size:12px;padding:7px 4px;border-radius:3px;cursor:pointer;
  background:var(--panel-2);color:var(--ink);border:1px solid var(--rule);
}
button:hover{background:#25313E;border-color:#3A4A5C}
button:focus-visible{outline:2px solid var(--accent);outline-offset:1px}
pre{
  margin:0;font-family:var(--mono);font-size:10.5px;line-height:1.65;color:var(--ink-2);
  white-space:pre-wrap;word-break:break-word;
}
.hint{color:var(--muted);font-size:11px;line-height:1.6}
kbd{
  font-family:var(--mono);font-size:10px;background:var(--panel-2);border:1px solid var(--rule);
  border-radius:2px;padding:1px 4px;color:var(--ink);
}
.axlabel{
  position:fixed;font-family:var(--mono);font-size:11px;color:#ffd27a;pointer-events:none;
  transform:translate(-50%,-50%);text-shadow:0 0 3px #000,0 0 3px #000;white-space:nowrap;
}
#readout{
  position:fixed;left:14px;bottom:12px;font-family:var(--mono);font-size:11px;
  color:var(--muted);pointer-events:none;
}
</style>

<div id="wrap">
  <canvas id="gl"></canvas>
  <div id="panel">
    <h1>NEA GeoSim<br>モデルビューア</h1>
    <p class="sub" id="fname"></p>

    <h2>表示</h2>
    <label class="row"><input type="checkbox" id="cbFaces" checked><span>面</span></label>
    <label class="row"><input type="checkbox" id="cbEdges" checked><span>面の輪郭（計算で使う面の単位）</span></label>
    <label class="row"><input type="checkbox" id="cbNormals" checked><span>法線ベクトル</span></label>
    <label class="row"><input type="checkbox" id="cbBack" checked><span>法線の裏側を赤で塗る</span></label>
    <label class="row"><input type="checkbox" id="cbCull"><span>裏向きの面を描かない（手前の壁を消して中を見る）</span></label>
    <label class="row"><input type="checkbox" id="cbPoints" checked><span>音源・受音点</span></label>
    <label class="row"><input type="checkbox" id="cbAxes" checked><span>座標軸</span></label>
    <label class="row" id="rowGrid" style="display:none"><input type="checkbox" id="cbGrid" checked><span>通り芯</span></label>

    <h2>法線の向き</h2>
    <div class="legend"><span class="swatch" style="background:var(--front)"></span>
      <span>表（法線がこちらを向く）</span></div>
    <div class="legend"><span class="swatch" style="background:var(--back)"></span>
      <span>裏（音線が通り抜ける側）</span></div>
    <p class="hint">面は片側だけ反射します。赤く見える側から来た音線はその面を通り抜けます。</p>

    <h2>レイヤ</h2>
    <div id="layers"></div>

    <h2>視点</h2>
    <div class="btns">
      <button data-view="iso">等角</button>
      <button data-view="top">上（平面）</button>
      <button data-view="front">正面 (+Y)</button>
      <button data-view="side">側面 (+X)</button>
    </div>
    <p class="hint" style="margin-top:10px">
      <kbd>ドラッグ</kbd> 回転　<kbd>ホイール</kbd> 拡大縮小<br>
      <kbd>右ドラッグ</kbd> または <kbd>Shift</kbd>+ドラッグ 平行移動
    </p>

    <h2>読み込み結果</h2>
    <pre id="summary"></pre>
  </div>
</div>
<div id="readout"></div>

<script>
const DATA = __DATA__;

// ---------- 行列（列優先。WebGL の並びに合わせる） ----------
function mIdent(){return [1,0,0,0, 0,1,0,0, 0,0,1,0, 0,0,0,1];}
function mMul(a,b){
  const o=new Array(16);
  for(let c=0;c<4;c++)for(let r=0;r<4;r++){
    let s=0; for(let k=0;k<4;k++) s+=a[k*4+r]*b[c*4+k];
    o[c*4+r]=s;
  }
  return o;
}
function mPerspective(fovy,aspect,near,far){
  const f=1/Math.tan(fovy/2), nf=1/(near-far);
  return [f/aspect,0,0,0, 0,f,0,0, 0,0,(far+near)*nf,-1, 0,0,2*far*near*nf,0];
}
function vSub(a,b){return [a[0]-b[0],a[1]-b[1],a[2]-b[2]];}
function vCross(a,b){return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]];}
function vNorm(a){const l=Math.hypot(a[0],a[1],a[2])||1;return [a[0]/l,a[1]/l,a[2]/l];}
function vDot(a,b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
function mLookAt(eye,center,up){
  const f=vNorm(vSub(center,eye)), s=vNorm(vCross(f,up)), u=vCross(s,f);
  return [s[0],u[0],-f[0],0, s[1],u[1],-f[1],0, s[2],u[2],-f[2],0,
          -vDot(s,eye),-vDot(u,eye),vDot(f,eye),1];
}

// ---------- WebGL の下準備 ----------
const canvas=document.getElementById("gl");
const gl=canvas.getContext("webgl",{antialias:true,alpha:false});
if(!gl){document.getElementById("summary").textContent="WebGL が使えません。";}

function shader(type,src){
  const s=gl.createShader(type); gl.shaderSource(s,src); gl.compileShader(s);
  if(!gl.getShaderParameter(s,gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
  return s;
}
function program(vs,fs){
  const p=gl.createProgram();
  gl.attachShader(p,shader(gl.VERTEX_SHADER,vs));
  gl.attachShader(p,shader(gl.FRAGMENT_SHADER,fs));
  gl.linkProgram(p);
  if(!gl.getProgramParameter(p,gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  return p;
}

// 面：法線が視線側を向いていれば「表」、逆なら「裏」として色を変える。
// gl_FrontFacing（頂点の巻き順）ではなく **保持している法線** で判定するのが要点
// （読み込み側は巻き順を変えずに法線だけ反転することがあるため）。
const progFace=program(`
attribute vec3 aPos; attribute vec3 aNormal; attribute vec3 aColor;
uniform mat4 uMVP; uniform vec3 uEye;
varying vec3 vN; varying vec3 vC; varying vec3 vToEye;
void main(){
  gl_Position = uMVP * vec4(aPos,1.0);
  vN=aNormal; vC=aColor; vToEye=uEye-aPos;
}`,`
precision mediump float;
varying vec3 vN; varying vec3 vC; varying vec3 vToEye;
uniform float uBackMark; uniform float uAlpha; uniform float uCull;
void main(){
  vec3 n=normalize(vN); vec3 e=normalize(vToEye);
  float facing=dot(n,e);
  if(facing<0.0 && uCull>0.5) discard;   // 裏向きの面を描かない：室内向きの法線なら、外から見た手前の壁が消えて中が見える
  float lambert=abs(facing)*0.72+0.28;
  vec3 base=vC;
  if(facing<0.0 && uBackMark>0.5){ base=vec3(0.76,0.27,0.24); }
  gl_FragColor=vec4(base*lambert,uAlpha);
}`);

const progLine=program(`
attribute vec3 aPos; uniform mat4 uMVP;
void main(){ gl_Position=uMVP*vec4(aPos,1.0); }`,`
precision mediump float; uniform vec4 uColor;
void main(){ gl_FragColor=uColor; }`);

const progPoint=program(`
attribute vec3 aPos; uniform mat4 uMVP; uniform float uSize;
void main(){ gl_Position=uMVP*vec4(aPos,1.0); gl_PointSize=uSize; }`,`
precision mediump float; uniform vec4 uColor;
void main(){
  vec2 d=gl_PointCoord-vec2(0.5);
  if(dot(d,d)>0.25) discard;
  gl_FragColor=uColor;
}`);

function buffer(arr){
  const b=gl.createBuffer();
  gl.bindBuffer(gl.ARRAY_BUFFER,b);
  gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(arr),gl.STATIC_DRAW);
  return b;
}

const bPos=buffer(DATA.positions), bNrm=buffer(DATA.normals),
      bCol=buffer(DATA.colors),
      bEdge=buffer(DATA.edges), bArrow=buffer(DATA.arrows);

const srcFlat=[].concat(...DATA.source), rcvFlat=[].concat(...DATA.receiver);
const bSrc=srcFlat.length?buffer(srcFlat):null;
const bRcv=rcvFlat.length?buffer(rcvFlat):null;

// 座標軸（原点からモデルサイズの 15%）
const lo=DATA.bbox[0], hi=DATA.bbox[1];
const centre=[(lo[0]+hi[0])/2,(lo[1]+hi[1])/2,(lo[2]+hi[2])/2];
const diag=Math.hypot(hi[0]-lo[0],hi[1]-lo[1],hi[2]-lo[2])||1;
const axLen=diag*0.15;
const bAxX=buffer([lo[0],lo[1],lo[2], lo[0]+axLen,lo[1],lo[2]]);
const bAxY=buffer([lo[0],lo[1],lo[2], lo[0],lo[1]+axLen,lo[2]]);
const bAxZ=buffer([lo[0],lo[1],lo[2], lo[0],lo[1],lo[2]+axLen]);

// 通り芯（書き出すときに渡されたときだけ。線は手前の面に隠さず、名前は画面に重ねた文字で出す）
const AX=DATA.axisLines||null;
const bGridLine=AX?buffer(AX.lines):null;
const axLabels=AX?AX.labels.map(L=>{
  const d=document.createElement("div"); d.className="axlabel"; d.textContent=L.name;
  document.body.appendChild(d); return d;}):[];
if(AX) document.getElementById("rowGrid").style.display="";

// ---------- カメラ ----------
const cam={az:-Math.PI*0.32, el:Math.PI*0.22, dist:diag*2.0,
           target:centre.slice()};

function eyePos(){
  const ce=Math.cos(cam.el), se=Math.sin(cam.el);
  return [cam.target[0]+cam.dist*ce*Math.cos(cam.az),
          cam.target[1]+cam.dist*ce*Math.sin(cam.az),
          cam.target[2]+cam.dist*se];
}

function setView(kind){
  cam.target=centre.slice(); cam.dist=diag*2.0;
  if(kind==="iso"){ cam.az=-Math.PI*0.32; cam.el=Math.PI*0.22; }
  // 真上（el=90°）だと up ベクトル [0,0,1] と視線が平行になり lookAt が退化するので
  // わずかに傾ける（見た目はほぼ真上のまま）
  if(kind==="top"){ cam.az=-Math.PI/2; cam.el=Math.PI/2-0.02; }
  if(kind==="front"){ cam.az=-Math.PI/2; cam.el=0.0; }
  if(kind==="side"){ cam.az=0.0; cam.el=0.0; }
  draw();
}

// ---------- 描画 ----------
// レイヤの表示切り替えは、レイヤ順に並べた頂点の描画範囲を飛ばすだけで実現する
const visible=DATA.layers.map(()=>true);

function bindAttr(prog,name,buf,size){
  const loc=gl.getAttribLocation(prog,name);
  if(loc<0) return;
  gl.bindBuffer(gl.ARRAY_BUFFER,buf);
  gl.enableVertexAttribArray(loc);
  gl.vertexAttribPointer(loc,size,gl.FLOAT,false,0,0);
}

function drawLines(buf,start,count,color,mvp){
  if(count<=0) return;
  gl.useProgram(progLine);
  gl.uniformMatrix4fv(gl.getUniformLocation(progLine,"uMVP"),false,mvp);
  gl.uniform4fv(gl.getUniformLocation(progLine,"uColor"),color);
  bindAttr(progLine,"aPos",buf,3);
  gl.drawArrays(gl.LINES,start,count);
}

function drawPoints(buf,count,color,size,mvp){
  gl.useProgram(progPoint);
  gl.uniformMatrix4fv(gl.getUniformLocation(progPoint,"uMVP"),false,mvp);
  gl.uniform4fv(gl.getUniformLocation(progPoint,"uColor"),color);
  gl.uniform1f(gl.getUniformLocation(progPoint,"uSize"),size);
  bindAttr(progPoint,"aPos",buf,3);
  gl.drawArrays(gl.POINTS,0,count);
}

function setupGrid(g){
  if(!g) return null;
  const box=document.createElement("div");
  document.getElementById("fname").after(box);
  function select(title,options){
    const label=document.createElement("label"), input=document.createElement("select");
    label.textContent=title;
    for(const value of options) input.add(new Option(value,value));
    label.append(input); box.append(label); return input;
  }
  const keys=Object.keys(g.datasets).sort((a,b)=>Number(b.startsWith("合算"))-Number(a.startsWith("合算")));
  const dataset=select("音源・方式 ",keys), band=select("帯域 ",g.columns);
  const legend=document.createElement("div");

  const bar=document.createElement("div");
  const rgb=c=>"rgb("+c.map(x=>Math.round(x*255)).join(",")+")";
  bar.style.cssText="height:10px;background:linear-gradient(to right,"+
    g.palette.filter((c,i)=>i%16===0 || i===255).map(rgb).join(",")+")";
  box.append(bar,legend);
  const order=[0,1,2,0,2,3], positions=buffer(g.tiles.flatMap(q=>order.flatMap(i=>q[i])));
  const colors=gl.createBuffer();
  const prog=program("attribute vec3 aPos,aColor;uniform mat4 uMVP;varying vec3 col;void main(){col=aColor;gl_Position=uMVP*vec4(aPos,1.);}",
                     "precision mediump float;varying vec3 col;void main(){gl_FragColor=vec4(col,1.);}");
  function recolor(){
    const adjusted=dataset.value.endsWith("_目標から逆算");
    const k=band.selectedIndex, [lo,hi]=adjusted?g.target_limits:g.limits;
    legend.textContent=(g.relative && !adjusted ? "相対 " : "")+lo.toFixed(1)+" ～ "+hi.toFixed(1)+" dB";
    const scale=adjusted?g.target_scale:g.scale;
    if(scale){
      bar.style.display="none";
      legend.replaceChildren(document.createTextNode((g.relative && !adjusted ? "相対 " : "")+"dB "));
      scale.labels.forEach((label,i)=>{
        const item=document.createElement("span"), chip=document.createElement("span");
        item.style.whiteSpace="nowrap";
        chip.style.cssText="display:inline-block;width:1em;height:1em;background:"+scale.colors[i];
        item.append(chip,document.createTextNode(" "+label+" ")); legend.append(item);
      });
    }
    const colorsByStep=scale && scale.colors.map(hex=>[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)/255));
    const values=g.datasets[dataset.value].flatMap(row=>{
      const i=Math.round(255*Math.max(0,Math.min(1,(row[k]-lo)/(hi-lo))));
      let c=g.palette[i];
      if(scale){
        const x=Number(row[k]), edges=scale.edges;
        const next=edges.findIndex(edge=>x<edge);
        const index=x===hi?edges.length-1:next<0?edges.length:next;
        c=colorsByStep[index];
      }
      if(row[k]===null) c=[211/255,211/255,211/255];
      return order.flatMap(()=>c);
    });
    gl.bindBuffer(gl.ARRAY_BUFFER,colors);
    gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(values),gl.DYNAMIC_DRAW);
  }
  recolor();
  for(const input of [dataset,band]) input.onchange=()=>{recolor();draw();};
  return mvp=>{
    gl.useProgram(prog);
    gl.uniformMatrix4fv(gl.getUniformLocation(prog,"uMVP"),false,mvp);
    bindAttr(prog,"aPos",positions,3); bindAttr(prog,"aColor",colors,3);
    gl.drawArrays(gl.TRIANGLES,0,g.tiles.length*6);
  };
}
const gridPainter=setupGrid(DATA.grid);

function draw(){
  const dpr=Math.min(window.devicePixelRatio||1,2);
  const w=canvas.clientWidth, h=canvas.clientHeight;
  canvas.width=w*dpr; canvas.height=h*dpr;
  gl.viewport(0,0,canvas.width,canvas.height);
  gl.clearColor(0.055,0.075,0.098,1);
  gl.enable(gl.DEPTH_TEST);
  gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);

  const eye=eyePos();
  const proj=mPerspective(Math.PI/4, w/h, diag*0.002, diag*20);
  const view=mLookAt(eye,cam.target,[0,0,1]);
  const mvp=mMul(proj,view);

  if(gridPainter) gridPainter(mvp);
  if(document.getElementById("cbFaces").checked){
    gl.useProgram(progFace);
    gl.uniform1f(gl.getUniformLocation(progFace,"uAlpha"),gridPainter ? 0.18 : 1);
    if(gridPainter){
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
      gl.depthMask(false);
    }
    gl.uniformMatrix4fv(gl.getUniformLocation(progFace,"uMVP"),false,mvp);
    gl.uniform3fv(gl.getUniformLocation(progFace,"uEye"),eye);
    gl.uniform1f(gl.getUniformLocation(progFace,"uBackMark"),
                 document.getElementById("cbBack").checked?1:0);
    gl.uniform1f(gl.getUniformLocation(progFace,"uCull"),
                 document.getElementById("cbCull").checked?1:0);
    bindAttr(progFace,"aPos",bPos,3);
    bindAttr(progFace,"aNormal",bNrm,3);
    bindAttr(progFace,"aColor",bCol,3);
    gl.enable(gl.POLYGON_OFFSET_FILL);
    gl.polygonOffset(1.0,1.0);
    DATA.layers.forEach((L,i)=>{
      if(visible[i] && L.faceCount>0) gl.drawArrays(gl.TRIANGLES,L.faceStart,L.faceCount);
    });
    gl.disable(gl.POLYGON_OFFSET_FILL);
    gl.disable(gl.BLEND);
    gl.depthMask(true);
  }
  if(document.getElementById("cbEdges").checked)
    DATA.layers.forEach((L,i)=>{
      if(visible[i]) drawLines(bEdge,L.edgeStart,L.edgeCount,[0.86,0.90,0.95,1.0],mvp);
    });
  if(document.getElementById("cbNormals").checked)
    DATA.layers.forEach((L,i)=>{
      if(visible[i]) drawLines(bArrow,L.arrowStart,L.arrowCount,[0.965,0.741,0.086,1.0],mvp);
    });
  if(document.getElementById("cbAxes").checked){
    drawLines(bAxX,0,2,[0.90,0.35,0.32,1],mvp);
    drawLines(bAxY,0,2,[0.38,0.80,0.45,1],mvp);
    drawLines(bAxZ,0,2,[0.40,0.60,0.95,1],mvp);
  }
  const showAx=AX&&document.getElementById("cbGrid").checked;
  if(showAx){
    gl.disable(gl.DEPTH_TEST); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA);
    drawLines(bGridLine,0,AX.lines.length/3,[1.0,0.82,0.48,0.55],mvp);
    gl.disable(gl.BLEND); gl.enable(gl.DEPTH_TEST);
  }
  const rect=canvas.getBoundingClientRect();
  axLabels.forEach((d,i)=>{
    const q=AX.labels[i].pos;
    const cw=mvp[3]*q[0]+mvp[7]*q[1]+mvp[11]*q[2]+mvp[15];
    if(!showAx||cw<=0){ d.style.display="none"; return; }
    const cx=(mvp[0]*q[0]+mvp[4]*q[1]+mvp[8]*q[2]+mvp[12])/cw;
    const cy=(mvp[1]*q[0]+mvp[5]*q[1]+mvp[9]*q[2]+mvp[13])/cw;
    d.style.display="";
    d.style.left=(rect.left+(cx*0.5+0.5)*rect.width)+"px";
    d.style.top=(rect.top+(0.5-cy*0.5)*rect.height)+"px";
  });
  if(document.getElementById("cbPoints").checked){
    if(bSrc) drawPoints(bSrc,DATA.source.length,[0.95,0.30,0.25,1],14*dpr,mvp);
    if(bRcv) drawPoints(bRcv,DATA.receiver.length,[0.35,0.72,0.98,1],14*dpr,mvp);
  }

  document.getElementById("readout").textContent=
    "方位 "+(cam.az*180/Math.PI).toFixed(0)+"°  仰角 "+(cam.el*180/Math.PI).toFixed(0)+
    "°  距離 "+cam.dist.toFixed(2)+" m";
}

// ---------- 操作 ----------
let drag=null;
canvas.addEventListener("mousedown",e=>{
  drag={x:e.clientX,y:e.clientY,pan:(e.button===2||e.shiftKey)};
  canvas.classList.add("dragging"); e.preventDefault();
});
window.addEventListener("mouseup",()=>{drag=null;canvas.classList.remove("dragging");});
window.addEventListener("mousemove",e=>{
  if(!drag) return;
  const dx=e.clientX-drag.x, dy=e.clientY-drag.y;
  drag.x=e.clientX; drag.y=e.clientY;
  if(drag.pan){
    const eye=eyePos();
    const fwd=vNorm(vSub(cam.target,eye));
    const right=vNorm(vCross(fwd,[0,0,1]));
    const up=vCross(right,fwd);
    const k=cam.dist*0.0016;
    for(let i=0;i<3;i++) cam.target[i]+= -right[i]*dx*k + up[i]*dy*k;
  }else{
    cam.az-=dx*0.008;
    cam.el=Math.max(-Math.PI/2+0.01,Math.min(Math.PI/2-0.01,cam.el+dy*0.008));
  }
  draw();
});
canvas.addEventListener("contextmenu",e=>e.preventDefault());
canvas.addEventListener("wheel",e=>{
  cam.dist=Math.max(diag*0.05,Math.min(diag*15,cam.dist*(1+Math.sign(e.deltaY)*0.12)));
  draw(); e.preventDefault();
},{passive:false});
window.addEventListener("resize",draw);

// ---------- UI ----------
document.getElementById("fname").textContent=DATA.title||"";
document.getElementById("summary").textContent=DATA.summary;
const layerBox=document.getElementById("layers");
DATA.layers.forEach((L,i)=>{
  const lab=document.createElement("label");
  lab.className="row";
  lab.innerHTML='<input type="checkbox" checked data-layer="'+i+'">'
    +'<span class="swatch" style="background:'+L.color+'"></span>'
    +'<span>'+L.name+'</span><span class="count">'+L.count+'</span>';
  layerBox.appendChild(lab);
});
layerBox.addEventListener("change",e=>{
  const i=parseInt(e.target.dataset.layer,10);
  if(!isNaN(i)) visible[i]=e.target.checked;
  draw();
});
document.querySelectorAll("#panel input[type=checkbox]:not([data-layer])")
  .forEach(cb=>cb.addEventListener("change",draw));
document.querySelectorAll("button[data-view]")
  .forEach(b=>b.addEventListener("click",()=>setView(b.dataset.view)));

// 書き出すときに決めた、チェックの初期状態（例：法線を消す・裏向きの面を描かない）
if(DATA.defaults) Object.keys(DATA.defaults).forEach(k=>{
  const e=document.getElementById(k); if(e) e.checked=!!DATA.defaults[k];});

// レイアウト確定後に描く（canvas.clientWidth が 0 のまま描かないように）
requestAnimationFrame(draw);
</script>
"""


def axis_lines_payload(spec, bbox, margin=3.0):
    """通り芯の指定 → 線と名前の座標。

    spec … {"x": {"X5": -68.5, ...}, "y": {"Y10": 24.75, ...}, "z": 0.0}（モデルの単位 m。"z" は省略可で、省くとモデルの底）
    線は通り芯の交わる範囲より margin [m] だけ外へ延ばし、名前はその両端に置く
    """
    xs, ys = spec.get("x", {}), spec.get("y", {})
    if not xs and not ys:
        raise ValueError("通り芯の指定に x も y もありません（{\"x\": {名前: 座標}, \"y\": {...}} の形で書く）")
    (x_lo, y_lo, z_lo), (x_hi, y_hi, _) = bbox
    z = float(spec.get("z", z_lo))
    x0, x1 = min([x_lo, *xs.values()]) - margin, max([x_hi, *xs.values()]) + margin
    y0, y1 = min([y_lo, *ys.values()]) - margin, max([y_hi, *ys.values()]) + margin
    lines, labels = [], []
    for name, x in xs.items():
        lines += [x, y0, z, x, y1, z]
        labels += [{"name": name, "pos": [x, y0 - 1.0, z]}, {"name": name, "pos": [x, y1 + 1.0, z]}]
    for name, y in ys.items():
        lines += [x0, y, z, x1, y, z]
        labels += [{"name": name, "pos": [x0 - 1.5, y, z]}, {"name": name, "pos": [x1 + 1.5, y, z]}]
    return {"lines": [float(v) for v in lines], "labels": labels}


def export_html(model, out_path, title="", subtitle="", grid=None, axis_lines=None, defaults=None,
                layer_colors=None):
    """DxfModel を自己完結 HTML に書き出す。

    title    … ブラウザのタブに出る名前
    subtitle … パネル上部に出す説明（元の DXF ファイル名など）
    axis_lines … 通り芯（axis_lines_payload の spec）。渡すと線と名前を重ねて描く
    defaults … チェックの初期状態。{"cbNormals": False, "cbCull": True} のように画面の id で渡す
    layer_colors … レイヤの色 {レイヤ名: "#RRGGBB"}（手書きの凡例に色を合わせたいとき）
    """
    payload = build_payload(model, layer_colors=layer_colors)
    if axis_lines:
        payload["axisLines"] = axis_lines_payload(axis_lines, payload["bbox"])
    if defaults:
        payload["defaults"] = dict(defaults)
    if grid is not None:
        from grid_view import tiles
        from matplotlib import colormaps
        palette = colormaps["viridis"](np.linspace(0, 1, 256))[:, :3].tolist()
        payload["grid"] = {**grid, "tiles": tiles(grid).tolist(), "palette": palette}
        payload["summary"] = grid["model_summary"]
    payload["title"] = subtitle or title
    html = (HTML_TEMPLATE
            .replace("__DATA__", json.dumps(payload, ensure_ascii=False).replace("<", "\\u003c"))
            .replace("__TITLE__", "NEA GeoSim — " + (title or "モデルビューア")))
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(html)
    return out_path


def view(dxf_path, out_path=None, absorption=None, unit=None,
         orient_normals="cad", open_browser=True, axis_lines=None, defaults=None,
         layer_colors=None):
    """DXF を読み込んで 3D ビューアの HTML を書き出し、ブラウザで開く。"""
    grid = None
    if os.path.isdir(dxf_path) or str(dxf_path).lower().endswith(".json"):
        import grid_view
        model, grid = grid_view.read(dxf_path)
    else:
        model = rd.read_model(dxf_path, unit=unit, absorption_table=absorption,
                              orient_normals=orient_normals)
    base = os.path.splitext(os.path.basename(dxf_path))[0]
    if out_path is None:
        out_path = os.path.join(os.path.dirname(os.path.abspath(dxf_path)),
                                base + "_view.html")
    export_html(model, out_path, title=f"{base} モデルビューア",
                subtitle=os.path.basename(dxf_path), grid=grid, axis_lines=axis_lines, defaults=defaults,
                layer_colors=layer_colors)
    print(f"\n[view_model] 書き出しました: {out_path}")
    if open_browser:
        webbrowser.open("file:///" + os.path.abspath(out_path).replace("\\", "/"))
    return out_path, model


def main():
    p = argparse.ArgumentParser(description="DXF モデルの 3D ビューア（HTML を書き出す）")
    p.add_argument("dxf", help="DXF、結果フォルダ、または条件別の客席音圧分布.json")
    p.add_argument("--out", help="出力する HTML のパス")
    p.add_argument("--absorption", help="吸音率 CSV")
    p.add_argument("--unit", help="'mm' / 'm' など。省略すると $INSUNITS から自動判定")
    p.add_argument("--orient-normals", default="cad", choices=["cad", "flip", "shells"])
    p.add_argument("--no-open", action="store_true", help="ブラウザを開かない")
    p.add_argument("--axis-lines", help='通り芯の JSON（{"x": {"X5": -68.5, ...}, "y": {...}}。単位 m）')
    p.add_argument("--hide-normals", action="store_true", help="開いたときに法線ベクトルを消しておく")
    p.add_argument("--cull-back", action="store_true", help="開いたときに裏向きの面を描かない（中が見える）")
    p.add_argument("--layer-colors", help='レイヤの色の JSON（{"レイヤ名": "#RRGGBB", ...}）。無いレイヤは従来どおり')
    a = p.parse_args()
    layer_colors = None
    if a.layer_colors:
        with open(a.layer_colors, encoding="utf-8") as f:
            layer_colors = json.load(f)
    axis_lines = None
    if a.axis_lines:
        with open(a.axis_lines, encoding="utf-8") as f:
            axis_lines = json.load(f)
    defaults = {}
    if a.hide_normals: defaults["cbNormals"] = False
    if a.cull_back: defaults["cbCull"] = True
    view(a.dxf, out_path=a.out, absorption=a.absorption, unit=a.unit,
         orient_normals=a.orient_normals, open_browser=not a.no_open,
         axis_lines=axis_lines, defaults=defaults or None, layer_colors=layer_colors)


if __name__ == "__main__":
    main()
