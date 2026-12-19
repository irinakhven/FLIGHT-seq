"""HTML template for the interactive embedding explorer.

`render(payload)` returns one self-contained page: no external data, no build
step. The only network request is the Google Fonts stylesheet.
"""
import json

CSS = """
:root{
  color-scheme: light;
  --bg:#f7f5f1; --panel:#fffefc; --panel-2:#f2efe9; --plot:#fffefc;
  --ink:#1a1713; --ink-2:#5e574c; --ink-3:#8d8578;
  --line:#e3ded3; --line-2:#d2cabb;
  --accent:#a8601f; --accent-ink:#fff8ef; --accent-soft:#f4e6d5;
  --good:#2f6f4f; --warn:#a8721a;
  --shadow:0 1px 2px rgba(40,30,15,.06), 0 8px 24px rgba(40,30,15,.05);
}
@media (prefers-color-scheme: dark){
  :root:not([data-theme="light"]){
    color-scheme: dark;
    --bg:#131210; --panel:#1b1917; --panel-2:#232019; --plot:#17150f;
    --ink:#f4f0e8; --ink-2:#aaa294; --ink-3:#7c7466;
    --line:#2e2a24; --line-2:#3d382f;
    --accent:#d9974a; --accent-ink:#1b1917; --accent-soft:#38291a;
    --good:#69b58c; --warn:#d9a441;
    --shadow:0 1px 2px rgba(0,0,0,.4), 0 8px 24px rgba(0,0,0,.3);
  }
}
:root[data-theme="dark"]{
  color-scheme: dark;
  --bg:#131210; --panel:#1b1917; --panel-2:#232019; --plot:#17150f;
  --ink:#f4f0e8; --ink-2:#aaa294; --ink-3:#7c7466;
  --line:#2e2a24; --line-2:#3d382f;
  --accent:#d9974a; --accent-ink:#1b1917; --accent-soft:#38291a;
  --good:#69b58c; --warn:#d9a441;
  --shadow:0 1px 2px rgba(0,0,0,.4), 0 8px 24px rgba(0,0,0,.3);
}
*{box-sizing:border-box}
body{
  margin:0; background:var(--bg); color:var(--ink);
  font-family:"IBM Plex Sans","Segoe UI",Helvetica,Arial,sans-serif;
  font-size:14px; line-height:1.45; -webkit-font-smoothing:antialiased;
}
.mono{font-family:"IBM Plex Mono",ui-monospace,Menlo,Consolas,monospace}
h1{
  font-family:"IBM Plex Sans Condensed","IBM Plex Sans",sans-serif;
  font-size:21px; font-weight:600; margin:0; letter-spacing:-.01em;
  text-wrap:balance;
}
.eyebrow{
  font-size:10.5px; font-weight:600; letter-spacing:.13em; text-transform:uppercase;
  color:var(--ink-3); font-family:"IBM Plex Sans Condensed","IBM Plex Sans",sans-serif;
}
.app{display:flex; flex-direction:column; height:100vh; min-height:560px}

/* ---- header ---- */
header{
  display:flex; align-items:flex-end; gap:24px; flex-wrap:wrap;
  padding:14px 20px 12px; background:var(--panel);
  border-bottom:1px solid var(--line);
}
.hgroup{display:flex; flex-direction:column; gap:2px; min-width:0}
.subtitle{color:var(--ink-2); font-size:12.5px}
.ranks{display:flex; flex-direction:column; gap:5px; margin-left:auto; align-items:flex-start}
.ranks .cap{font-size:10.5px; letter-spacing:.11em; text-transform:uppercase; color:var(--ink-3);
  font-family:"IBM Plex Sans Condensed","IBM Plex Sans",sans-serif}
.rankrow{display:flex; gap:16px; flex-wrap:wrap}
.rank{display:flex; flex-direction:column; gap:3px; min-width:88px}
.rank .lab{font-size:10.5px; color:var(--ink-3); white-space:nowrap}
.rank .bar{height:3px; background:var(--line); border-radius:2px; overflow:hidden}
.rank .bar i{display:block; height:100%; background:var(--accent)}
.rank .val{font-size:11px; color:var(--ink-2); font-variant-numeric:tabular-nums}

/* ---- controls ---- */
.controls{
  display:flex; gap:18px; align-items:center; flex-wrap:wrap;
  padding:10px 20px; background:var(--panel-2); border-bottom:1px solid var(--line);
}
.ctl{display:flex; align-items:center; gap:7px}
.ctl > span{font-size:11px; color:var(--ink-3); letter-spacing:.04em; text-transform:uppercase}
.seg{display:flex; border:1px solid var(--line-2); border-radius:6px; overflow:hidden; background:var(--panel)}
.seg button{
  appearance:none; border:0; background:transparent; color:var(--ink-2);
  font:inherit; font-size:12.5px; padding:5px 11px; cursor:pointer;
  border-right:1px solid var(--line-2);
}
.seg button:last-child{border-right:0}
.seg button[aria-pressed="true"]{background:var(--accent); color:var(--accent-ink); font-weight:500}
.seg button:hover:not([aria-pressed="true"]){background:var(--accent-soft); color:var(--ink)}
select{
  appearance:none; font:inherit; font-size:12.5px; color:var(--ink);
  background:var(--panel); border:1px solid var(--line-2); border-radius:6px;
  padding:5px 26px 5px 9px; cursor:pointer;
  background-image:linear-gradient(45deg,transparent 50%,currentColor 50%),
                   linear-gradient(135deg,currentColor 50%,transparent 50%);
  background-position:calc(100% - 14px) 52%, calc(100% - 9px) 52%;
  background-size:5px 5px,5px 5px; background-repeat:no-repeat;
}
button:focus-visible, select:focus-visible, input:focus-visible,
[tabindex]:focus-visible{outline:2px solid var(--accent); outline-offset:2px}

/* ---- body grid ---- */
.main{display:grid; grid-template-columns:236px minmax(0,1fr) 232px; flex:1; min-height:0}
.rail, .side{background:var(--panel); display:flex; flex-direction:column; min-height:0}
.rail{border-right:1px solid var(--line)}
.side{border-left:1px solid var(--line)}
.rail-head, .side-head{
  padding:11px 14px 9px; border-bottom:1px solid var(--line);
  display:flex; flex-direction:column; gap:8px;
}
.rail-actions{display:flex; gap:6px}
.mini{
  appearance:none; font:inherit; font-size:11px; padding:3px 8px; cursor:pointer;
  background:var(--panel-2); color:var(--ink-2);
  border:1px solid var(--line-2); border-radius:5px;
}
.mini:hover{background:var(--accent-soft); color:var(--ink)}
input[type=search]{
  font:inherit; font-size:12px; width:100%; padding:5px 8px;
  border:1px solid var(--line-2); border-radius:5px;
  background:var(--panel-2); color:var(--ink);
}
.scroll{overflow-y:auto; overflow-x:hidden; flex:1; padding:4px 0 10px}
.grp{
  font-size:10px; letter-spacing:.1em; text-transform:uppercase; color:var(--ink-3);
  padding:10px 14px 4px; position:sticky; top:0; background:var(--panel);
}
.srow{
  display:flex; align-items:center; gap:8px; padding:3px 14px; cursor:pointer;
  font-size:12.5px;
}
.srow:hover{background:var(--panel-2)}
.srow.off{color:var(--ink-3)}
.srow.off .swatch{opacity:.25}
.srow input{margin:0; accent-color:var(--accent); flex:none}
.swatch{width:9px; height:9px; border-radius:2px; flex:none; background:var(--ink-3)}
.srow .n{margin-left:auto; font-size:11px; color:var(--ink-3); font-variant-numeric:tabular-nums}

/* ---- plot ---- */
.plotwrap{position:relative; background:var(--plot); min-width:0; min-height:0}
canvas{display:block; width:100%; height:100%; cursor:crosshair}
.axis{
  position:absolute; font-size:11px; color:var(--ink-3); pointer-events:none;
  letter-spacing:.02em;
}
.axis.x{bottom:9px; left:50%; transform:translateX(-50%)}
.axis.y{left:11px; top:50%; transform:translateY(-50%) rotate(-90deg); transform-origin:left center}
.hud{
  position:absolute; top:11px; left:13px; font-size:11.5px; color:var(--ink-2);
  pointer-events:none; display:flex; flex-direction:column; gap:2px;
}
.missing{position:absolute; inset:auto 20% 50% 20%; text-align:center;
  color:var(--ink-2); font-size:12.5px; background:var(--panel);
  border:1px solid var(--line-2); border-radius:8px; padding:12px 16px;
  box-shadow:var(--shadow)}
.zoomhint{position:absolute; bottom:9px; right:13px; font-size:10.5px; color:var(--ink-3)}
.resetbtn{position:absolute; top:9px; right:11px}
#tip{
  position:absolute; pointer-events:none; z-index:9; opacity:0; transition:opacity .08s;
  background:var(--panel); border:1px solid var(--line-2); border-radius:7px;
  box-shadow:var(--shadow); padding:9px 11px; min-width:170px; max-width:250px;
}
#tip.on{opacity:1}
#tip .sid{font-size:13px; font-weight:600; letter-spacing:.01em; margin-bottom:5px}
#tip dl{display:grid; grid-template-columns:auto 1fr; gap:2px 10px; margin:0; font-size:11.5px}
#tip dt{color:var(--ink-3); white-space:nowrap}
#tip dd{margin:0; text-align:right; font-variant-numeric:tabular-nums; overflow-wrap:anywhere}

/* ---- legend ---- */
.lrow{
  display:flex; align-items:center; gap:8px; padding:3px 14px; font-size:12.5px;
  cursor:pointer;
}
.lrow:hover{background:var(--panel-2)}
.lrow.dim{opacity:.35}
.lrow .n{margin-left:auto; font-size:11px; color:var(--ink-3); font-variant-numeric:tabular-nums}
.lkey{width:11px; height:11px; border-radius:3px; flex:none}
.ramp{height:9px; border-radius:3px; margin:2px 14px 4px}
.rampends{display:flex; justify-content:space-between; padding:0 14px; font-size:11px;
  color:var(--ink-3); font-variant-numeric:tabular-nums}
.summary{font-size:11px; color:var(--ink-2); line-height:1.45}
.lrow.head{cursor:default; font-size:10px; letter-spacing:.09em; text-transform:uppercase;
  color:var(--ink-3); padding-top:9px}
.lrow.head:hover{background:transparent}
.gsel{min-width:132px}
optgroup{font-style:normal; font-weight:600}
.note{padding:10px 14px; font-size:11px; color:var(--ink-3); border-top:1px solid var(--line); line-height:1.5}
footer{
  padding:7px 20px; background:var(--panel); border-top:1px solid var(--line);
  font-size:11.5px; color:var(--ink-3); display:flex; gap:18px; flex-wrap:wrap;
}
footer b{color:var(--ink-2); font-weight:500; font-variant-numeric:tabular-nums}
@media (max-width:1080px){
  .main{grid-template-columns:200px minmax(0,1fr)}
  .side{display:none}
}
@media (prefers-reduced-motion:reduce){*{transition:none!important}}
"""


JS = r"""
const ALL = window.__DATA__;
const COMBINED = !!ALL.datasets;
const dec = (s,T)=>{const b=atob(s);const u=new Uint8Array(b.length);
  for(let i=0;i<b.length;i++)u[i]=b.charCodeAt(i);return new T(u.buffer);};

// D and everything derived from it are rebound when the run changes, so the
// four runs behave like one page rather than four.
let D, SAMP, NS, emb, cellF, MK, COMP;
function useDataset(key){
  D = COMBINED ? ALL.datasets[key] : ALL;
  SAMP = dec(D.sample_codes, Uint16Array);
  NS = D.samples.length;
  emb = {};
  D.embeddings.forEach(e=>{emb[e.key]={...e, x:dec(e.x,Float32Array), y:dec(e.y,Float32Array)};});
  cellF = {};
  Object.entries(D.cell_fields).forEach(([k,v])=>{
    // every cell field is code-based: categorical labels, or binned numbers
    cellF[k] = {kind:v.kind, codes:dec(v.codes,Uint16Array), levels:v.levels};
  });
  COMP = D.composition || null;
  MK = null;
  const m = D.markers;
  if(m){
    MK = {genes:m.genes, panels:m.panels, geneMax:m.gene_max, types:m.types,
          nCells:m.n_cells|0, raw:m.packed, cache:{},
          aggN:m.agg_n, aggMean:dec(m.agg_mean,Uint8Array),
          aggPct:dec(m.agg_pct,Uint8Array)};
    // slot[i] = where drawn cell i sits in the marker layer, -1 if not carried
    MK.slot = new Int32Array(SAMP.length).fill(-1);
    if(MK.nCells){
      const ci = dec(m.cell_index, Uint32Array);
      for(let k=0;k<ci.length;k++) MK.slot[ci[k]] = k;
    }
  }
}
/* One gene's 0..15 codes, unpacked from 4-bit storage on first use. */
function geneCodes(g){
  if(!MK || !MK.raw[g]) return null;
  if(!MK.cache[g]){
    const buf = dec(MK.raw[g], Uint8Array), n = MK.nCells, out = new Uint8Array(n);
    for(let i=0;i<n;i++) out[i] = (i&1) ? (buf[i>>1]>>4) : (buf[i>>1]&15);
    MK.cache[g] = out;
  }
  return MK.cache[g];
}
const GENE_PREFIX = 'gene:';
const isGene = k => typeof k==='string' && k.startsWith(GENE_PREFIX);
const geneOf = k => k.slice(GENE_PREFIX.length);
/* Which cell type each marker belongs to, for the label under the selector. */
function panelOf(g){
  if(!MK) return '';
  for(const [t,gs] of Object.entries(MK.panels)) if(gs.includes(g)) return t;
  return '';
}

const isDark = ()=>{
  const t=document.documentElement.getAttribute('data-theme');
  if(t) return t==='dark';
  return matchMedia('(prefers-color-scheme: dark)').matches;
};
const series  = ()=> isDark()? D.series_dark : D.series_light;
const ordinal = ()=> isDark()? D.ordinal_dark : D.ordinal_light;
const expr    = ()=> isDark()? D.expr_dark : D.expr_light;
const exprNames = ()=> isDark()? D.expr_names_dark : D.expr_names_light;
/* The cell-type colours, shared by the UMAP, the stacked bars and the heatmap
   column headers, so one type is one colour everywhere in the page. */
function ctLevels(){ return (cellF.predicted_cell_type||{levels:[]}).levels; }
function ctColor(i){ const p=series(); return p[i % p.length]; }
/* A 0..1 position on the expression ramp, interpolated between named colours. */
function exprColor(u){
  const p = expr();
  if(!(u>0)) return isDark()? '#26231e' : '#eeeae2';
  return p[Math.min(p.length-1, Math.round(u*(p.length-1)))];
}
const paletteNames = ord => isDark()
  ? (ord? D.ordinal_names_dark : D.series_names_dark)
  : (ord? D.ordinal_names_light : D.series_names_light);
const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();

const state = {
  sheet:'embedding',
  level:'cell', family:'UMAP', corrected:false,
  depth: COMBINED ? ALL.depths[0][0] : null,
  set:   COMBINED ? ALL.sets[0][0]   : null,
  colorBy: null,
  off: new Set(),      // sample IDs, not indices — index meaning changes per run
  isolate: null,
  view:null,
  qcOrder:'sample', qcMode:'prop',
  mkValue:'mean', mkPanel:'all', mkRowScale:true
};
useDataset(COMBINED ? ALL.default : null);
if(COMBINED){ const [d,x] = ALL.default.split('|'); state.depth=d; state.set=x; }
state.colorBy = D.factors[0].key;
const isOn = s => !state.off.has(D.samples[s]);
const nOn  = () => { let n=0; for(let s=0;s<NS;s++) if(isOn(s)) n++; return n; };

/* ---------- which embedding is showing ---------- */
function currentEmb(){
  const want = (f,c)=>Object.values(emb).find(e=>e.label===f && e.corrected===c);
  return want(state.family, state.corrected) || want(state.family,false) || Object.values(emb)[0];
}
function hasCorrected(f){ return Object.values(emb).some(e=>e.label===f && e.corrected); }

/* ---------- colour assignment ---------- */
function factorOf(key){ return D.factors.find(f=>f.key===key); }

function colorModel(){
  if(isGene(state.colorBy)){
    const g = geneOf(state.colorBy), v = geneCodes(g);
    if(!v) return null;
    const hi = MK.geneMax[MK.genes.indexOf(g)] || 1;
    const colors = [];
    for(let i=0;i<16;i++) colors.push(exprColor(i/15));
    const levels = [];
    for(let i=0;i<16;i++) levels.push((i*hi/15).toFixed(2));
    const slot = MK.slot;
    return {kind:'ramp', gene:g, hi, levels, colors,
            codeOf:i=>{ const k=slot[i]; return k<0 ? 65535 : v[k]; },
            sampleCode:null};
  }
  const f = factorOf(state.colorBy);
  if(!f) return null;
  // An ordinal factor (a binned number, e.g. organoid age) walks the ordered
  // named-colour ramp so low -> high still reads as a progression; everything
  // else takes the categorical named-colour order.
  const ord = !!f.ordinal;
  const pal = ord ? ordinal() : series();
  const levels = f.levels;
  const colors = levels.map((_,i)=> ord && levels.length>1
      ? pal[Math.round(i*(pal.length-1)/(levels.length-1))]
      : pal[i % pal.length]);
  let codeOf, sampleCode;
  if(f.scope==='cell' && f.key==='sample'){ codeOf = i=>SAMP[i]; sampleCode = s=>s; }
  else if(f.scope==='cell'){
    const c = cellF[f.key].codes; codeOf = i=>c[i];
    // pseudobulk view: the per-sample summary of the same quantity, if we have it
    const sv = D.sample_values[f.key];
    sampleCode = sv ? (s=>{ const v = sv[s]; return (v==null)?65535:v; }) : null;
  }
  else {
    const vals = D.sample_values[f.key];
    const idx = new Uint16Array(NS);
    for(let s=0;s<NS;s++){
      const v = vals[s];
      const p = f.by_code ? (v==null?65535:v) : levels.indexOf(v);
      idx[s] = (p==null||p<0)?65535:p;
    }
    codeOf = i=>idx[SAMP[i]]; sampleCode = s=>idx[s];
  }
  return {kind:'categorical', ordinal:ord, levels, colors, codeOf, sampleCode};
}

/* ---------- points currently drawn ---------- */
function points(){
  if(state.level==='sample'){
    const p = D.pseudobulk;
    const idx=[]; for(let s=0;s<NS;s++) if(isOn(s)) idx.push(s);
    return {x:p.x, y:p.y, idx, sampleOf:s=>s, ax:p.ax, ay:p.ay, n:NS};
  }
  const e = currentEmb();
  // In gene mode only the cells that carry expression are drawn: painting the
  // rest grey would bury the signal under cells that simply were not measured
  // into this layer.
  const gene = isGene(state.colorBy) && MK;
  const idx=[];
  for(let i=0;i<SAMP.length;i++){
    if(!isOn(SAMP[i])) continue;
    if(gene && MK.slot[i]<0) continue;
    idx.push(i);
  }
  return {x:e.x, y:e.y, idx, sampleOf:i=>SAMP[i], ax:e.ax, ay:e.ay, n:SAMP.length};
}

/* ---------- canvas ---------- */
const cv = document.getElementById('cv'), ctx = cv.getContext('2d');
let W=0,H=0,DPR=1, P=null, M=null, tr={k:1,x:0,y:0};

function resize(){
  const r = cv.parentElement.getBoundingClientRect();
  DPR = Math.min(devicePixelRatio||1, 2);
  W = Math.max(80, r.width); H = Math.max(80, r.height);
  cv.width = W*DPR; cv.height = H*DPR;
  ctx.setTransform(DPR,0,0,DPR,0,0);
  draw();
}

function fit(){
  const pad = state.level==='sample' ? 54 : 26;
  if(!P.idx.length){ state.view={sx:1,sy:1,ox:0,oy:0}; return; }
  let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;
  for(const i of P.idx){ const x=P.x[i],y=P.y[i];
    if(x<x0)x0=x; if(x>x1)x1=x; if(y<y0)y0=y; if(y>y1)y1=y; }
  const dx=(x1-x0)||1, dy=(y1-y0)||1;
  const s = Math.min((W-2*pad)/dx, (H-2*pad)/dy);
  state.view = {s, x0, y0, dx, dy, pad,
                ox:(W-s*dx)/2 - s*x0, oy:(H-s*dy)/2 - s*y0};
}
const px = x => state.view.s*x + state.view.ox;
const py = y => H - (state.view.s*y + state.view.oy);
const sx = x => (px(x)-W/2)*tr.k + W/2 + tr.x;
const sy = y => (py(y)-H/2)*tr.k + H/2 + tr.y;

function draw(){
  if(state.sheet!=='embedding'){
    ctx.clearRect(0,0,W,H);
    ctx.fillStyle = css('--plot'); ctx.fillRect(0,0,W,H);
    if(state.sheet==='celltypes') drawBars(); else drawHeat();
    return;
  }
  P = points(); M = colorModel();
  if(!state.view) fit();
  ctx.clearRect(0,0,W,H);
  ctx.fillStyle = css('--plot'); ctx.fillRect(0,0,W,H);
  if(!P.idx.length){
    ctx.fillStyle = css('--ink-3'); ctx.font='13px "IBM Plex Sans",sans-serif';
    ctx.textAlign='center'; ctx.fillText('No samples selected', W/2, H/2);
    ctx.textAlign='start'; updateHud(); return;
  }
  const cell = state.level==='cell';
  const r = cell ? Math.max(0.8, Math.min(2.4, 1.6*Math.sqrt(tr.k))) : 6.5;
  const dimC = isDark()? 'rgba(150,145,135,.16)':'rgba(120,112,100,.14)';
  const iso = state.isolate;

  // dimmed pass first so isolated points sit on top
  if(iso!==null){
    ctx.fillStyle = dimC;
    for(const i of P.idx){ if(codeFor(i)===iso) continue;
      ctx.beginPath(); ctx.arc(sx(P.x[i]), sy(P.y[i]), r, 0, 6.283); ctx.fill(); }
  }
  ctx.globalAlpha = cell ? (iso!==null?0.95:0.72) : 1;
  const buckets = new Map();
  for(const i of P.idx){
    const c = codeFor(i); if(iso!==null && c!==iso) continue;
    let a = buckets.get(c); if(!a) buckets.set(c, a=[]);
    a.push(i);
  }
  // ascending code order, so on a gene the brightly expressing cells land on
  // top of the cells that do not express it rather than under them
  for(const c of [...buckets.keys()].sort((a,b)=>a-b)){
    const arr = buckets.get(c);
    ctx.fillStyle = colorFor(c);
    ctx.beginPath();
    for(const i of arr){ const X=sx(P.x[i]), Y=sy(P.y[i]);
      if(X<-8||X>W+8||Y<-8||Y>H+8) continue;
      ctx.moveTo(X+r, Y); ctx.arc(X, Y, r, 0, 6.283); }
    ctx.fill();
  }
  ctx.globalAlpha = 1;
  if(!cell){                                   // sample labels on the pseudobulk view
    ctx.font = '10.5px "IBM Plex Mono",monospace';
    ctx.fillStyle = css('--ink-2'); ctx.textAlign='center';
    for(const i of P.idx){ const c=codeFor(i); if(iso!==null&&c!==iso) continue;
      ctx.fillText(D.samples[i], sx(P.x[i]), sy(P.y[i])-9); }
    ctx.textAlign='start';
  }
  updateHud();
}
function codeFor(i){
  if(!M) return 0;
  if(state.level==='sample') return M.sampleCode ? M.sampleCode(i) : 65535;
  return M.codeOf(i);
}
function colorFor(c){
  if(!M) return '#888';
  if(c==null||c<0||c===65535) return isDark()?'#5a5449':'#c9c2b6';
  return M.colors[c % M.colors.length];
}

/* ================= sheet 2: cell-type composition per sample ================
   The same selection and the same colours as the UMAP, read as composition
   instead of position. Counted over every cell in the joint object, not the
   drawn subsample, so a bar is the sample's real composition. */

let BARS = null;          // hit-test rectangles from the last draw
function selectedSamples(){
  const idx=[]; for(let s=0;s<NS;s++) if(isOn(s)) idx.push(s);
  return idx;
}
function orderSamples(idx){
  const key = state.qcOrder;
  if(key==='sample') return idx.slice().sort((a,b)=>D.samples[a].localeCompare(
      D.samples[b], undefined, {numeric:true}));
  const det = s => (D.detail[D.samples[s]]||{});
  if(key==='age') return idx.slice().sort((a,b)=>{
    const x=parseFloat(det(a).age_week_nominal), y=parseFloat(det(b).age_week_nominal);
    if(isNaN(x)&&isNaN(y)) return 0; if(isNaN(x)) return 1; if(isNaN(y)) return -1;
    return x-y || D.samples[a].localeCompare(D.samples[b], undefined, {numeric:true});
  });
  return idx.slice().sort((a,b)=>{            // batch, then id inside the batch
    const x=String(det(a).organoid_batch||'~'), y=String(det(b).organoid_batch||'~');
    return x.localeCompare(y) || D.samples[a].localeCompare(D.samples[b],
      undefined, {numeric:true});
  });
}
function drawBars(){
  BARS = [];
  const note = (m)=>{ ctx.fillStyle=css('--ink-3');
    ctx.font='13px "IBM Plex Sans",sans-serif'; ctx.textAlign='center';
    ctx.fillText(m, W/2, H/2); ctx.textAlign='start'; };
  if(!COMP){ note('This run has no cell-type composition table.'); return; }
  const idx = orderSamples(selectedSamples());
  if(!idx.length){ note('No samples selected'); return; }

  const types = COMP.types, conf = state.qcMode==='conf';
  const L=58, R=16, T=36, B=76;      // T clears the count readout in the corner
  const pw = Math.max(1, W-L-R), ph = Math.max(1, H-T-B);
  const bw = pw/idx.length, gap = Math.min(3, bw*0.18), w = Math.max(1, bw-gap);

  // y axis
  ctx.strokeStyle = css('--line'); ctx.fillStyle = css('--ink-3');
  ctx.font='10.5px "IBM Plex Sans",sans-serif'; ctx.textAlign='right';
  const top = conf ? Math.max(0.2, Math.min(1, maxConf(idx)*1.15)) : 1;
  for(let t=0;t<=4;t++){
    const y = T+ph - ph*t/4, v = top*t/4;
    ctx.beginPath(); ctx.moveTo(L,y); ctx.lineTo(W-R,y); ctx.stroke();
    ctx.fillText(conf? v.toFixed(2) : (state.qcMode==='prop'? (v*100).toFixed(0)+'%' : ''),
                 L-6, y+3.5);
  }
  ctx.textAlign='start';

  const maxN = state.qcMode==='count'
    ? Math.max(1, ...idx.map(s=>COMP.counts[s].reduce((a,b)=>a+b,0))) : 1;
  if(state.qcMode==='count'){
    ctx.textAlign='right'; ctx.fillStyle=css('--ink-3');
    for(let t=0;t<=4;t++) ctx.fillText(Math.round(maxN*t/4).toLocaleString(),
                                       L-6, T+ph-ph*t/4+3.5);
    ctx.textAlign='start';
  }

  idx.forEach((s,k)=>{
    const x = L + k*bw + gap/2;
    const row = COMP.counts[s], tot = row.reduce((a,b)=>a+b,0);
    if(conf){
      const v = confOf(s), h = ph*Math.min(1, v/top);
      ctx.fillStyle = v>=0.25 ? css('--good') : (v>=0.12 ? css('--warn') : css('--ink-3'));
      ctx.fillRect(x, T+ph-h, w, h);
      BARS.push({x, y:T+ph-h, w, h, s, t:-1, v});
    } else {
      let acc = 0;
      const scale = state.qcMode==='prop' ? (tot||1) : maxN;
      for(let t=0;t<types.length;t++){
        const n = row[t]; if(!n) continue;
        const h = ph*n/scale, y = T+ph-acc-h;
        ctx.globalAlpha = (state.isolate!==null && state.isolate!==t) ? 0.16 : 1;
        ctx.fillStyle = ctColor(t);
        ctx.fillRect(x, y, w, h);
        BARS.push({x, y, w, h, s, t, v:n, tot});
        acc += h;
      }
      ctx.globalAlpha = 1;
    }
    // sample id, rotated, whenever the bars are wide enough to read
    if(bw >= 7){
      ctx.save();
      ctx.translate(x+w/2, T+ph+7); ctx.rotate(-Math.PI/2.6);
      ctx.fillStyle = css('--ink-3');
      ctx.font = Math.min(10.5, Math.max(7, bw*0.85))+'px "IBM Plex Mono",monospace';
      ctx.textAlign='right'; ctx.fillText(D.samples[s], 0, 3);
      ctx.restore(); ctx.textAlign='start';
    }
  });

  document.getElementById('shown').innerHTML =
    `<b>${idx.length}</b> of ${NS} samples &middot; `
    + `<b>${idx.reduce((a,s)=>a+COMP.counts[s].reduce((p,q)=>p+q,0),0).toLocaleString()}</b> cells`;
}
function confOf(s){
  if(!COMP.score) return 0;
  const row = COMP.counts[s], sc = COMP.score[s];
  let n=0, acc=0;
  for(let t=0;t<row.length;t++) if(row[t] && sc[t]!=null){ acc+=sc[t]*row[t]; n+=row[t]; }
  return n? acc/n : 0;
}
function maxConf(idx){ return Math.max(0.01, ...idx.map(confOf)); }

/* ================= sheet 3: the marker panels as a heatmap =================
   Rows are the genes that scored the types, grouped under the type they mark;
   columns are the assigned types. A clean labelling puts the bright block on
   the diagonal. Aggregated over every cell of the selected samples. */

let HEAT = null;
function heatRows(){
  if(!MK) return [];
  const rows = [];
  for(const [t, gs] of Object.entries(MK.panels)){
    if(state.mkPanel!=='all' && state.mkPanel!==t) continue;
    rows.push({group:t});
    for(const g of gs) rows.push({group:t, gene:g, gi:MK.genes.indexOf(g)});
  }
  return rows;
}
/* Pooled value per (gene, cell type) over the selected samples. The stored
   per-sample means are re-weighted by cell count, so the pooled number is the
   mean over exactly those cells and not a mean of means. */
function heatMatrix(rows){
  const nT = MK.types.length, G = MK.genes.length, sel = selectedSamples();
  const genes = rows.filter(r=>r.gene);
  const val = genes.map(()=>new Float64Array(nT));
  const cnt = new Float64Array(nT);
  const pct = state.mkValue==='pct';
  const src = pct ? MK.aggPct : MK.aggMean;
  const denom = pct ? 255 : 255;
  for(const s of sel){
    for(let t=0;t<nT;t++){
      const n = MK.aggN[s*nT+t]; if(!n) continue;
      cnt[t] += n;
      const base = (s*nT+t)*G;
      genes.forEach((r,ri)=>{ val[ri][t] += src[base+r.gi]/denom*n; });
    }
  }
  genes.forEach((r,ri)=>{ for(let t=0;t<nT;t++) val[ri][t] = cnt[t]? val[ri][t]/cnt[t] : NaN; });
  // mean is stored on each gene's own 0..geneMax scale, so it is already 0..1
  return {genes, val, cnt};
}
function drawHeat(){
  HEAT = null;
  const note = (m)=>{ ctx.fillStyle=css('--ink-3');
    ctx.font='13px "IBM Plex Sans",sans-serif'; ctx.textAlign='center';
    ctx.fillText(m, W/2, H/2); ctx.textAlign='start'; };
  if(!MK){ note('This run carries no marker-gene matrix — rerun the joint step.'); return; }
  const rows = heatRows();
  if(!rows.length){ note('No marker rows to show'); return; }
  const {genes, val, cnt} = heatMatrix(rows);
  if(!genes.length){ note('No marker rows to show'); return; }

  const types = MK.types;
  const labels = types.map((t,ti)=>t.replace(/_/g,' ')+' ('+fmtN(cnt[ti]||0)+')');
  ctx.font='10.5px "IBM Plex Sans",sans-serif';
  // the header block is as tall as the longest rotated label needs, so a long
  // type name is never sheared off the top of the canvas
  const lw = Math.max(...labels.map(s=>ctx.measureText(s).width));
  const L = 126, R = 58, B = 18;
  const T = Math.min(Math.max(60, lw*Math.sin(Math.PI/3)+22), Math.max(70, H*0.42));
  const ch = Math.max(6.5, Math.min(20, (H-T-B)/rows.length));
  const cw = Math.max(9, Math.min(64, (W-L-R)/types.length));
  const X0 = L + Math.max(0, (W-L-R-types.length*cw)/2);   // centre the grid

  // column headers: the type name over its own colour chip, same colour as the UMAP
  types.forEach((t,ti)=>{
    const x = X0 + ti*cw;
    ctx.fillStyle = ctColor(ti);
    ctx.fillRect(x+1, T-7, cw-2, 4);
    ctx.save(); ctx.translate(x+cw/2, T-12); ctx.rotate(-Math.PI/3);
    ctx.fillStyle = css(cnt[ti]? '--ink-2' : '--ink-3');
    ctx.textAlign='left';
    ctx.fillText(labels[ti], 0, 0);
    ctx.restore(); ctx.textAlign='start';
  });
  // legend for the absolute-level gutter on the right
  ctx.fillStyle = css('--ink-3'); ctx.font='9px "IBM Plex Sans Condensed",sans-serif';
  ctx.save(); ctx.translate(X0+types.length*cw+8, T-10); ctx.rotate(-Math.PI/3);
  ctx.fillText('ABSOLUTE LEVEL', 0, 0); ctx.restore();

  let ri = 0;
  const cells = [];
  rows.forEach((r, k)=>{
    const y = T + k*ch;
    if(!r.gene){                                  // panel header row
      ctx.fillStyle = css('--ink-3');
      ctx.font='9.5px "IBM Plex Sans Condensed","IBM Plex Sans",sans-serif';
      ctx.textAlign='right';
      ctx.fillText(r.group.replace(/_/g,' ').toUpperCase(), X0-8, y+ch*0.72);
      ctx.textAlign='start';
      const ti = types.indexOf(r.group);
      if(ti>=0){ ctx.fillStyle = ctColor(ti); ctx.fillRect(X0-5, y+2, 3, ch-4); }
      ctx.strokeStyle = css('--line'); ctx.beginPath();
      ctx.moveTo(X0, y+0.5); ctx.lineTo(X0+types.length*cw, y+0.5); ctx.stroke();
      return;
    }
    const row = val[ri];
    // each gene is scaled against its own best column, which is what turns the
    // grid into the marker table: "where is this gene highest?"
    let hi = 0; for(let t=0;t<types.length;t++) if(isFinite(row[t])) hi=Math.max(hi,row[t]);
    ctx.font='10.5px "IBM Plex Mono",monospace';
    ctx.fillStyle = css('--ink-2'); ctx.textAlign='right';
    if(ch>=8.5) ctx.fillText(r.gene, X0-12, y+ch*0.76);
    ctx.textAlign='start';
    for(let t=0;t<types.length;t++){
      const v = row[t];
      const u = (!isFinite(v)||hi<=0) ? 0 : (state.mkRowScale ? v/hi : Math.min(1,v));
      ctx.fillStyle = isFinite(v) ? exprColor(u) : css('--panel-2');
      ctx.fillRect(X0+t*cw+0.5, y+0.5, cw-1, ch-1);
      cells.push({x:X0+t*cw, y, w:cw, h:ch, gene:r.gene, type:types[t],
                  v:isFinite(v)?v:null, hi, n:cnt[t], group:r.group});
    }
    // Row scaling makes every row's best column bright, including a row that is
    // faint everywhere. This gutter carries the level the scaling divided out,
    // so a gene that never really fires is visibly a short bar.
    const gx = X0 + types.length*cw + 8;
    ctx.fillStyle = css('--line');
    ctx.fillRect(gx, y+ch*0.34, 34, Math.max(1.5, ch*0.32));
    ctx.fillStyle = exprColor(Math.min(1, hi));
    ctx.fillRect(gx, y+ch*0.34, 34*Math.min(1, hi), Math.max(1.5, ch*0.32));
    ri++;
  });
  HEAT = {cells, L:X0, T, cw, ch, rows:rows.length};
  document.getElementById('shown').innerHTML =
    `<b>${genes.length}</b> markers &times; <b>${types.length}</b> types &middot; `
    + `<b>${selectedSamples().length}</b> of ${NS} samples`;
}
const fmtN = n => n>=1e6 ? (n/1e6).toFixed(1)+'M' : n>=1000 ? (n/1000).toFixed(0)+'k'
                 : String(Math.round(n));

function updateHud(){
  document.getElementById('axx').textContent = P.ax || '';
  document.getElementById('axy').textContent = P.ay || '';
  const nS = nOn();
  document.getElementById('shown').innerHTML =
    state.level==='cell'
      ? `<b>${P.idx.length.toLocaleString()}</b> cells from <b>${nS}</b> of ${NS} samples`
      : `<b>${P.idx.length}</b> of ${NS} samples`;
}

/* ---------- hover ---------- */
const tip = document.getElementById('tip');
function showTip(mx, my, html){
  tip.innerHTML = html; tip.classList.add('on');
  const tw = tip.offsetWidth, th = tip.offsetHeight;
  tip.style.left = Math.min(W-tw-8, Math.max(8, mx+14))+'px';
  tip.style.top  = Math.min(H-th-8, Math.max(8, my+14))+'px';
}
cv.addEventListener('mousemove', ev=>{
  const r = cv.getBoundingClientRect();
  const mx = ev.clientX-r.left, my = ev.clientY-r.top;

  if(state.sheet==='celltypes'){
    const b = (BARS||[]).find(o=>mx>=o.x && mx<=o.x+o.w && my>=o.y && my<=o.y+o.h);
    if(!b){ tip.classList.remove('on'); return; }
    const id = D.samples[b.s], det = D.detail[id]||{};
    let body;
    if(b.t<0){
      body = `<dt>Mean score</dt><dd>${b.v.toFixed(3)}</dd>`;
    } else {
      body = `<dt>${COMP.types[b.t].replace(/_/g,' ')}</dt>`
           + `<dd>${b.v.toLocaleString()} (${(100*b.v/b.tot).toFixed(1)}%)</dd>`
           + `<dt>Cells</dt><dd>${b.tot.toLocaleString()}</dd>`;
      if(COMP.score && COMP.score[b.s][b.t]!=null)
        body += `<dt>Mean score</dt><dd>${COMP.score[b.s][b.t].toFixed(3)}</dd>`;
    }
    if(det.organoid_batch!==undefined) body += `<dt>Batch</dt><dd>${det.organoid_batch}</dd>`;
    if(det.age_week_nominal!==undefined) body += `<dt>Age</dt><dd>${det.age_week_nominal}</dd>`;
    showTip(mx, my, `<div class="sid mono">${id}</div><dl>${body}</dl>`);
    return;
  }
  if(state.sheet==='markers'){
    const c = HEAT && HEAT.cells.find(o=>mx>=o.x && mx<=o.x+o.w && my>=o.y && my<=o.y+o.h);
    if(!c){ tip.classList.remove('on'); return; }
    const hi = MK.geneMax[MK.genes.indexOf(c.gene)]||1;
    const lab = state.mkValue==='pct' ? 'Expressing' : 'Mean expression';
    const shown = c.v==null ? '—'
      : (state.mkValue==='pct' ? (c.v*100).toFixed(1)+'%' : (c.v*hi).toFixed(2));
    showTip(mx, my,
      `<div class="sid mono">${c.gene}</div><dl>`
      + `<dt>Marker for</dt><dd>${c.group.replace(/_/g,' ')}</dd>`
      + `<dt>In cells called</dt><dd>${c.type.replace(/_/g,' ')}</dd>`
      + `<dt>${lab}</dt><dd>${shown}</dd>`
      + `<dt>Row peak</dt><dd>${state.mkValue==='pct'
            ? (c.hi*100).toFixed(1)+'%' : (c.hi*hi).toFixed(2)}</dd>`
      + `<dt>Cells</dt><dd>${fmtN(c.n)}</dd></dl>`);
    return;
  }

  let best=-1, bd = state.level==='cell' ? 90 : 400;
  for(const i of P.idx){
    if(state.isolate!==null && codeFor(i)!==state.isolate) continue;
    const dx=sx(P.x[i])-mx, dy=sy(P.y[i])-my, d=dx*dx+dy*dy;
    if(d<bd){ bd=d; best=i; }
  }
  if(best<0){ tip.classList.remove('on'); return; }
  const s = P.sampleOf(best), id = D.samples[s], det = D.detail[id]||{};
  const rows = [['Organoid age','age_week_nominal'],['Batch','organoid_batch'],
                ['Experiment','experiment_date'],['RT enzyme','rt_enzyme']]
    .filter(([,k])=>det[k]!==undefined)
    .map(([l,k])=>`<dt>${l}</dt><dd>${det[k]}</dd>`).join('');
  let extra='';
  if(state.level==='cell'){
    const ct = cellF['predicted_cell_type'];
    if(ct) extra += `<dt>Cell type</dt><dd>${ct.levels[ct.codes[best]]}</dd>`;
    if(isGene(state.colorBy) && M && M.kind==='ramp'){
      const c = M.codeOf(best);
      extra += `<dt>${M.gene}</dt><dd>${(c*M.hi/15).toFixed(2)}</dd>`;
    }
  } else if(det.n_cells_in_joint!==undefined){
    extra += `<dt>Cells</dt><dd>${det.n_cells_in_joint}</dd>`;
  }
  showTip(mx, my, `<div class="sid mono">${id}</div><dl>${rows}${extra}</dl>`);
});
cv.addEventListener('mouseleave', ()=>tip.classList.remove('on'));

/* ---------- pan & zoom ---------- */
cv.addEventListener('wheel', ev=>{
  if(state.sheet!=='embedding') return;          // the other sheets do not pan
  ev.preventDefault();
  const r=cv.getBoundingClientRect(), mx=ev.clientX-r.left, my=ev.clientY-r.top;
  const f = ev.deltaY<0 ? 1.14 : 1/1.14, k2 = Math.max(1, Math.min(60, tr.k*f));
  const g = k2/tr.k;
  tr.x = mx - g*(mx - tr.x); tr.y = my - g*(my - tr.y); tr.k = k2;
  if(tr.k===1){tr.x=0;tr.y=0;}
  draw();
},{passive:false});
let drag=null;
cv.addEventListener('mousedown',e=>{ if(state.sheet!=='embedding') return;
  drag={x:e.clientX,y:e.clientY,tx:tr.x,ty:tr.y};cv.style.cursor='grabbing';});
addEventListener('mouseup',()=>{drag=null;cv.style.cursor='crosshair';});
addEventListener('mousemove',e=>{ if(!drag)return;
  tr.x=drag.tx+(e.clientX-drag.x); tr.y=drag.ty+(e.clientY-drag.y); draw(); });
document.getElementById('reset').onclick=()=>{tr={k:1,x:0,y:0}; state.view=null; draw();};

/* ---------- sample rail ---------- */
const rail = document.getElementById('rail');
function groupsOf(){
  const key='organoid_batch', vals=D.sample_values[key];
  const g=new Map();
  for(let s=0;s<NS;s++){ const k = vals? (vals[s]||'unknown') : 'all samples';
    if(!g.has(k)) g.set(k,[]); g.get(k).push(s); }
  return [...g.entries()].sort((a,b)=>a[0].localeCompare(b[0]));
}
function buildRail(){
  const q = document.getElementById('q').value.trim().toLowerCase();
  rail.innerHTML='';
  for(const [g, list] of groupsOf()){
    const vis = list.filter(s=>!q || D.samples[s].toLowerCase().includes(q));
    if(!vis.length) continue;
    const h=document.createElement('div'); h.className='grp'; h.textContent=g;
    rail.appendChild(h);
    for(const s of vis){
      const row=document.createElement('label');
      row.className='srow'+(isOn(s)?'':' off');
      const cb=document.createElement('input'); cb.type='checkbox'; cb.checked=isOn(s);
      cb.onchange=()=>{ const id=D.samples[s];
                        if(cb.checked) state.off.delete(id); else state.off.add(id);
                        row.classList.toggle('off',!cb.checked);
                        draw(); buildLegend(); };
      const sw=document.createElement('i'); sw.className='swatch';
      sw.style.background = sampleColor(s);
      const nm=document.createElement('span'); nm.className='mono'; nm.textContent=D.samples[s];
      const n=document.createElement('span'); n.className='n';
      n.textContent = (D.detail[D.samples[s]]||{}).n_cells_in_joint || '';
      row.append(cb,sw,nm,n); rail.appendChild(row);
    }
  }
}
function sampleColor(s){
  const m = M || colorModel();
  if(!m || !m.sampleCode) return css('--ink-3');
  const c = m.sampleCode(s);
  return (c==null||c<0||c===65535) ? css('--ink-3') : m.colors[c % m.colors.length];
}
document.getElementById('q').oninput = buildRail;
document.getElementById('all').onclick=()=>{
  for(let s=0;s<NS;s++) state.off.delete(D.samples[s]); buildRail(); draw(); buildLegend();};
document.getElementById('none').onclick=()=>{
  for(let s=0;s<NS;s++) state.off.add(D.samples[s]); buildRail(); draw(); buildLegend();};
document.getElementById('inv').onclick=()=>{
  for(let s=0;s<NS;s++){ const id=D.samples[s];
    if(state.off.has(id)) state.off.delete(id); else state.off.add(id); }
  buildRail(); draw(); buildLegend();};

/* ---------- legend ---------- */
function rampLegend(box, colors, lo, hi, caption){
  const r=document.createElement('div'); r.className='ramp';
  r.style.background = 'linear-gradient(90deg,'+colors.join(',')+')';
  const e=document.createElement('div'); e.className='rampends';
  e.innerHTML = `<span>${lo}</span><span>${hi}</span>`;
  box.append(r, e);
  if(caption){ const c=document.createElement('p'); c.className='note';
    c.style.borderTop='0'; c.textContent=caption; box.appendChild(c); }
}
function buildLegend(){
  const box=document.getElementById('legend'); box.innerHTML='';

  if(state.sheet==='markers'){
    rampLegend(box, expr().slice(), state.mkRowScale? 'lowest' : '0',
               state.mkRowScale? "this gene's best type" : 'highest',
               state.mkValue==='pct'
                 ? 'Share of cells in the column that detect the gene at all.'
                 : 'Mean log-normalised expression, each row scaled against its own '
                 + 'strongest column. A clean labelling lights up the block that '
                 + 'shares the row group’s name.');
    const head=document.createElement('div'); head.className='lrow head';
    head.textContent='Panels'; box.appendChild(head);
    Object.entries(MK? MK.panels : {}).forEach(([t,gs])=>{
      const row=document.createElement('div'); row.className='lrow';
      const ti = (MK.types||[]).indexOf(t);
      const k=document.createElement('i'); k.className='lkey';
      k.style.background = ti>=0 ? ctColor(ti) : css('--ink-3');
      const s=document.createElement('span'); s.textContent=t.replace(/_/g,' ');
      const n=document.createElement('span'); n.className='n'; n.textContent=gs.length;
      row.onclick=()=>{ state.mkPanel = state.mkPanel===t ? 'all' : t;
                        document.getElementById('mkpanel').value=state.mkPanel; refresh(); };
      row.className += (state.mkPanel!=='all' && state.mkPanel!==t) ? ' dim' : '';
      row.append(k,s,n); box.appendChild(row);
    });
    return;
  }

  if(state.sheet==='celltypes'){
    if(state.qcMode==='conf'){
      const p=document.createElement('p'); p.className='note'; p.style.borderTop='0';
      p.textContent='Mean top marker-panel score of the cells in each sample — how '
        + 'strongly the winning panel actually won. A low bar means the labels in '
        + 'that sample are close calls, whatever the composition says.';
      box.appendChild(p);
      return;
    }
    const types = COMP ? COMP.types : [];
    const sel = selectedSamples();
    const tot = types.map((_,t)=>sel.reduce((a,s)=>a+COMP.counts[s][t],0));
    const grand = tot.reduce((a,b)=>a+b,0)||1;
    types.forEach((t,ti)=>{
      const row=document.createElement('div');
      row.className='lrow'+(state.isolate!==null && state.isolate!==ti?' dim':'');
      row.tabIndex=0; row.title='Click to highlight this type';
      const k=document.createElement('i'); k.className='lkey'; k.style.background=ctColor(ti);
      const s=document.createElement('span'); s.textContent=t.replace(/_/g,' ');
      const n=document.createElement('span'); n.className='n';
      n.textContent = (100*tot[ti]/grand).toFixed(1)+'%';
      const pick=()=>{ state.isolate = state.isolate===ti?null:ti; draw(); buildLegend(); };
      row.onclick=pick; row.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();pick();}};
      row.append(k,s,n); box.appendChild(row);
    });
    return;
  }

  const m = M || colorModel(); if(!m) return;
  if(m.kind==='ramp'){
    rampLegend(box, m.colors.filter((_,i)=>i%2===0).concat([m.colors[15]]),
               '0', m.hi.toFixed(1),
               `Log-normalised ${m.gene}. Only the ${MK.nCells.toLocaleString()} cells `
               + 'carrying the gene layer are drawn; switch the colouring back to a '
               + 'factor to see every cell.');
    const p = panelOf(m.gene);
    if(p){ const row=document.createElement('div'); row.className='lrow head';
      row.textContent = 'Scores '+p.replace(/_/g,' '); box.appendChild(row); }
    return;
  }
  const counts = new Map();
  for(const i of P.idx){ const c=codeFor(i); counts.set(c,(counts.get(c)||0)+1); }
  m.levels.forEach((lv,ci)=>{
    const n = counts.get(ci)||0; if(!n && m.levels.length>12) return;
    const row=document.createElement('div');
    row.className='lrow'+(state.isolate!==null && state.isolate!==ci?' dim':'');
    row.tabIndex=0;
    row.title='Click to show only this group';
    const k=document.createElement('i'); k.className='lkey'; k.style.background=m.colors[ci%m.colors.length];
    const t=document.createElement('span'); t.textContent=lv;
    const names = paletteNames(m.ordinal);
    if(names){ const j = m.ordinal && m.levels.length>1
        ? Math.round(ci*(names.length-1)/(m.levels.length-1)) : ci % names.length;
      k.title = names[j]; }
    const c=document.createElement('span'); c.className='n'; c.textContent=n.toLocaleString();
    const pick=()=>{ state.isolate = state.isolate===ci?null:ci; draw(); buildLegend(); };
    row.onclick=pick; row.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();pick();}};
    row.append(k,t,c); box.appendChild(row);
  });
}

/* ---------- controls ---------- */
function seg(id, opts, get, set){
  const el=document.getElementById(id); el.innerHTML='';
  opts.forEach(([val,label])=>{
    const b=document.createElement('button'); b.textContent=label;
    b.setAttribute('aria-pressed', String(get()===val));
    b.onclick=()=>{ set(val); refresh(); };
    el.appendChild(b);
  });
}
/* The colour menu: the factors first, then every gene that scored a type,
   grouped under the type it scores so the list reads as the panel table. */
function fillColorMenu(){
  const sel=document.getElementById('color');
  sel.innerHTML='';
  D.factors.forEach(f=>{ const o=document.createElement('option');
    o.value=f.key; o.textContent=f.label; sel.appendChild(o); });
  if(MK && MK.nCells){
    Object.entries(MK.panels).forEach(([t,gs])=>{
      const og=document.createElement('optgroup');
      og.label = 'Marker · '+t.replace(/_/g,' ');
      gs.forEach(g=>{ const o=document.createElement('option');
        o.value=GENE_PREFIX+g; o.textContent=g; og.appendChild(o); });
      sel.appendChild(og);
    });
  }
  const valid = isGene(state.colorBy)
    ? (MK && MK.raw && MK.raw[geneOf(state.colorBy)])
    : D.factors.some(f=>f.key===state.colorBy);
  if(!valid) state.colorBy = D.factors[0].key;
  sel.value = state.colorBy;
}
function fillPanelMenu(){
  const sel=document.getElementById('mkpanel');
  sel.innerHTML='';
  const add=(v,l)=>{const o=document.createElement('option');o.value=v;o.textContent=l;
    sel.appendChild(o);};
  add('all','All panels');
  Object.keys(MK? MK.panels : {}).forEach(t=>add(t, t.replace(/_/g,' ')));
  if(state.mkPanel!=='all' && !(MK && MK.panels[state.mkPanel])) state.mkPanel='all';
  sel.value = state.mkPanel;
}
function switchDataset(){
  const key = state.depth+'|'+state.set;
  if(!ALL.datasets[key]){                       // that combination was not built
    document.getElementById('missing').hidden = false;
    return false;
  }
  document.getElementById('missing').hidden = true;
  useDataset(key);
  fillColorMenu(); fillPanelMenu();
  state.isolate=null; state.view=null; tr={k:1,x:0,y:0};
  return true;
}

function paintHeader(){
  const dl = COMBINED ? (ALL.depths.find(d=>d[0]===state.depth)||[])[1] : null;
  const sub = document.getElementById('subtitle');
  const nct = (D.cell_fields.predicted_cell_type||{levels:[]}).levels.length;
  let txt = `${D.n_samples} samples · ${nct} scored cell types`;
  if(MK) txt += ` · ${MK.genes.length} marker genes`;
  if(D.n_cells < D.n_cells_total)
    txt += ` · showing ${D.n_cells.toLocaleString()} of `
         + `${D.n_cells_total.toLocaleString()} cells, sampled evenly across samples`;
  sub.textContent = txt;
  const eb = document.getElementById('eyebrow');
  if(eb && dl) eb.textContent = 'BD Rhapsody short reads · ' + dl;

  const box = document.getElementById('rankrow'); if(!box) return;
  box.innerHTML='';
  (D.ranking||[]).slice(0,4).forEach(r=>{
    const w = Math.max(2, Math.min(100, r.share*100));
    const d=document.createElement('div'); d.className='rank';
    d.innerHTML = `<span class="lab">${r.factor}</span>`
                + `<span class="bar"><i style="width:${w.toFixed(0)}%"></i></span>`
                + `<span class="val">${(r.share*100).toFixed(0)}%</span>`;
    box.appendChild(d);
  });
}

const FOOT = {
  embedding: ['Hover a point for its sample ID',
              'Pseudobulk view labels every sample',
              'Harmony is shown for comparison, not used for the QC numbers'],
  celltypes: ['Composition is counted over every cell, not the drawn subsample',
              'Untick a sample on the left to drop it',
              'Click a type in the legend to follow it across samples'],
  markers:   ['Rows are the panels that assign the labels',
              'Each row is scaled against its own strongest column',
              'Aggregated over every cell of the selected samples']
};
const SIDENOTE = {
  embedding: 'Click a legend entry to show only that group. With more than three '
           + 'groups on screen, colour alone cannot be told apart reliably — hover '
           + 'a point for its sample ID and values.',
  celltypes: 'These are the automatic labels, not ground truth: a type whose share '
           + 'swings between samples of the same age and batch is a labelling '
           + 'artefact more often than biology. Check it against the score view.',
  markers:   'This is the marker table the labels came from. Read down a block: if '
           + 'the genes that define a type are brightest somewhere else, that type '
           + 'is being mislabelled. The gutter on the right is each row’s '
           + 'absolute level — a short bar means the row is faint everywhere and '
           + 'its bright cell is only bright relative to itself.'
};
function sheetUI(){
  const s = state.sheet;
  document.querySelectorAll('.ctl.emb').forEach(e=>e.style.display = s==='embedding'?'':'none');
  document.querySelectorAll('.ctl.qc').forEach(e=>e.style.display = s==='celltypes'?'':'none');
  document.querySelectorAll('.ctl.mk').forEach(e=>e.style.display = s==='markers'?'':'none');
  document.getElementById('reset').style.display = s==='embedding'?'':'none';
  document.getElementById('zoomhint').style.display = s==='embedding'?'':'none';
  document.getElementById('axx').style.display = s==='embedding'?'':'none';
  document.getElementById('axy').style.display = s==='embedding'?'':'none';
  document.getElementById('sidenote').textContent = SIDENOTE[s];
  document.getElementById('foot').innerHTML =
    FOOT[s].map(t=>`<span>${t}</span>`).join('');
  document.getElementById('legendlab').textContent =
    s==='celltypes' ? (state.qcMode==='conf' ? 'Labelling score' : 'Cell type')
    : s==='markers' ? (state.mkValue==='pct' ? 'Cells expressing' : 'Mean expression')
    : ((factorOf(state.colorBy)||{}).label
       || (isGene(state.colorBy)? geneOf(state.colorBy) : ''));
}
function refresh(){
  const fams=[...new Set(Object.values(emb).map(e=>e.label))];
  const sheets = [['embedding','Embedding']];
  if(COMP) sheets.push(['celltypes','Cell types']);
  if(MK)   sheets.push(['markers','Markers']);
  if(!sheets.some(s=>s[0]===state.sheet)) state.sheet='embedding';
  seg('sheet', sheets, ()=>state.sheet, v=>{ state.sheet=v; state.isolate=null; });
  if(COMBINED){
    seg('depth', ALL.depths, ()=>state.depth,
        v=>{ state.depth=v; switchDataset(); });
    seg('set', ALL.sets, ()=>state.set,
        v=>{ state.set=v; switchDataset(); });
  }
  paintHeader();
  // a gene has no pseudobulk twin, so picking one drops back to single cells
  if(isGene(state.colorBy) && state.level==='sample') state.level='cell';
  seg('lvl', [['cell','Single cell'],['sample','Pseudobulk']],
      ()=>state.level, v=>{state.level=v; state.view=null; tr={k:1,x:0,y:0};});
  seg('fam', fams.map(f=>[f,f]), ()=>state.family,
      v=>{state.family=v; state.view=null; tr={k:1,x:0,y:0};});
  seg('qcorder', [['sample','Sample'],['batch','Batch'],['age','Age']],
      ()=>state.qcOrder, v=>{state.qcOrder=v;});
  seg('qcmode', [['prop','Proportion'],['count','Cells'],['conf','Score']],
      ()=>state.qcMode, v=>{state.qcMode=v; state.isolate=null;});
  seg('mkval', [['mean','Mean'],['pct','% expressing']],
      ()=>state.mkValue, v=>{state.mkValue=v;});
  sheetUI();
  const corr=document.getElementById('corrwrap');
  const showCorr = state.sheet==='embedding' && state.level==='cell'
                && hasCorrected(state.family);
  corr.style.display = showCorr?'':'none';   // after sheetUI, which shows every .emb
  if(showCorr) seg('corr', [[false,'Uncorrected'],[true,'Harmony']],
      ()=>state.corrected, v=>{state.corrected=v; state.view=null;});
  else state.corrected=false;
  const f0 = factorOf(state.colorBy)||{};
  const nt = document.getElementById('summarynote');
  if(state.sheet==='embedding' && state.level==='sample' && f0.scope==='cell'
     && f0.sample_summary){
    nt.textContent = 'Per sample: '+f0.sample_summary+'.'; nt.hidden=false;
  } else if(state.sheet==='embedding' && state.level==='sample' && f0.scope==='cell'){
    nt.textContent = 'This is a per-cell measure with no per-sample summary — '
                   + 'switch to the single-cell view.'; nt.hidden=false;
  } else { nt.textContent=''; nt.hidden=true; }
  draw(); buildRail(); buildLegend();
}
fillColorMenu(); fillPanelMenu();
const sel=document.getElementById('color');
sel.onchange=()=>{ state.colorBy=sel.value; state.isolate=null; refresh(); };
document.getElementById('mkpanel').onchange=e=>{ state.mkPanel=e.target.value; refresh(); };

addEventListener('resize', resize);
matchMedia('(prefers-color-scheme: dark)').addEventListener('change', ()=>{refresh();});
resize(); refresh();
"""


def render(payload, artifact=False, combined=False):
    if combined:
        first = payload["datasets"][payload["default"]]
        depth_ctl = ('<div class="ctl"><span>Depth</span><div class="seg" id="depth"></div></div>\n'
                     '    <div class="ctl"><span>Samples</span><div class="seg" id="set"></div></div>\n    ')
        return _page(payload, first, depth_ctl, artifact,
                     depth_label=payload["depths"][0][1])
    return _page(payload, payload, "", artifact,
                 depth_label=("native depth" if payload.get("depth", "raw") == "raw"
                              else f'downsampled to {payload["depth"][2:]} UMIs/cell'))


def _page(payload, first, depth_ctl, artifact, depth_label):
    depth = first.get("depth", "raw")
    n_ct = len(first["cell_fields"].get("predicted_cell_type", {}).get("levels", []))

    ranks = "".join(
        f'<div class="rank"><span class="lab">{r["factor"]}</span>'
        f'<span class="bar"><i style="width:{max(2, min(100, r["share"]*100)):.0f}%"></i></span>'
        f'<span class="val">{r["share"]*100:.0f}%</span></div>'
        for r in first.get("ranking", [])[:4])
    ranks_block = (f'<div class="ranks"><span class="cap">Variance explained '
                   f'(pseudobulk)</span><div class="rankrow" id="rankrow">{ranks}</div></div>')

    sampled = ""
    if first["n_cells"] < first["n_cells_total"]:
        sampled = (f' &middot; showing {first["n_cells"]:,} of '
                   f'{first["n_cells_total"]:,} cells, sampled evenly across samples')
    n_mk = len((first.get("markers") or {}).get("genes", []))
    mk_txt = f' &middot; {n_mk} marker genes' if n_mk else ''
    subtitle = (f'{first["n_samples"]} samples &middot; {n_ct} scored cell types'
                f'{mk_txt}{sampled}')

    head = ("" if artifact else
            '<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            '<meta name="viewport" content="width=device-width, initial-scale=1">\n')
    tail_open = "" if artifact else "</head>\n<body>\n"
    tail_close = "" if artifact else "</body>\n</html>\n"

    return f"""{head}<title>Retinal Organoid Embedding Explorer</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans+Condensed:wght@600&family=IBM+Plex+Sans:wght@400;500;600&display=swap">
<style>{CSS}</style>
{tail_open}<div class="app">
  <header>
    <div class="hgroup">
      <span class="eyebrow" id="eyebrow">BD Rhapsody short reads &middot; {depth_label}</span>
      <h1>Retinal Organoid Embedding Explorer</h1>
      <span class="subtitle" id="subtitle">{subtitle}</span>
    </div>
    {ranks_block}
  </header>

  <div class="controls">
    <div class="ctl"><span>Sheet</span><div class="seg" id="sheet"></div></div>
    {depth_ctl}<div class="ctl emb"><span>View</span><div class="seg" id="lvl"></div></div>
    <div class="ctl emb"><span>Embedding</span><div class="seg" id="fam"></div></div>
    <div class="ctl emb" id="corrwrap"><span>Batch</span><div class="seg" id="corr"></div></div>
    <div class="ctl emb"><span>Colour by</span><select id="color" aria-label="Colour points by"></select></div>
    <div class="ctl qc"><span>Order by</span><div class="seg" id="qcorder"></div></div>
    <div class="ctl qc"><span>Show</span><div class="seg" id="qcmode"></div></div>
    <div class="ctl mk"><span>Value</span><div class="seg" id="mkval"></div></div>
    <div class="ctl mk"><span>Rows</span><select id="mkpanel" class="gsel"
      aria-label="Which marker panels to show"></select></div>
  </div>

  <div class="main">
    <aside class="rail">
      <div class="rail-head">
        <span class="eyebrow">Samples</span>
        <input type="search" id="q" placeholder="Filter by ID…" aria-label="Filter samples">
        <div class="rail-actions">
          <button class="mini" id="all">All</button>
          <button class="mini" id="none">None</button>
          <button class="mini" id="inv">Invert</button>
        </div>
      </div>
      <div class="scroll" id="rail"></div>
    </aside>

    <div class="plotwrap">
      <canvas id="cv"></canvas>
      <div class="hud"><span id="shown"></span></div>
      <button class="mini resetbtn" id="reset">Reset view</button>
      <p class="missing" id="missing" hidden>This depth and sample set were not
      built together. Pick another combination, or run make_artifact with that
      run added.</p>
      <span class="axis x" id="axx"></span>
      <span class="axis y" id="axy"></span>
      <span class="zoomhint" id="zoomhint">scroll to zoom &middot; drag to pan</span>
      <div id="tip"></div>
    </div>

    <aside class="side">
      <div class="side-head"><span class="eyebrow" id="legendlab"></span>
        <span class="summary" id="summarynote" hidden></span></div>
      <div class="scroll" id="legend"></div>
      <p class="note" id="sidenote">Click a legend entry to show only that group. With
      more than three groups on screen, colour alone cannot be told apart reliably —
      hover a point for its sample ID and values.</p>
    </aside>
  </div>

  <footer id="foot">
    <span>Hover a point for its sample ID</span>
    <span>Pseudobulk view labels every sample</span>
    <span>Harmony is shown for comparison, not used for the QC numbers</span>
  </footer>
</div>
<script>window.__DATA__ = {json.dumps(payload)};</script>
<script>{JS}</script>
{tail_close}"""
