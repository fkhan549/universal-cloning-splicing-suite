"""Interactive plasmid map (SnapGene-viewer style) as a self-contained HTML/JS component.
Circular view -> scroll to zoom -> linear view with bases; drag to pan/select; copy selections."""
import json

import streamlit.components.v1 as components

from .annotate import CORE_MCS_ENZYMES, STANDARD_CLONING_ENZYMES, scan_restriction_sites
from .parser import ENZYMES, case_blocks


def map_data(c, variants, meta, colors):
    sites, seen = [], set()
    ins_span = None
    if meta and "insert_start" in meta and "insert_end" in meta:
        ins_span = (meta["insert_start"], meta["insert_end"])
    else:
        ins_feat = next((f for f in c.features if f.get("label") == "insert"), None)
        if ins_feat:
            ins_span = (ins_feat["start"], ins_feat["end"])

    core_set = set(CORE_MCS_ENZYMES)
    std_set = set(STANDARD_CLONING_ENZYMES)
    for name, pos in (meta or {}).get("sites", []):
        site, cut = ENZYMES[name]
        sites.append(dict(name=name, site=site, pos=pos, start=pos - cut, end=pos - cut + len(site),
                          overhang="5' overhang", meta=True, unique=True,
                          core=True, standard=True, in_insert=False))
        seen.add((name, pos))
    for s in scan_restriction_sites(c.seq, c.circular, mode="all", insert_span=ins_span):
        if (s["unique"] or s["in_insert"]) and (s["name"], s["pos"]) not in seen:
            sites.append(dict(name=s["name"], site=s["site"], pos=s["pos"], start=s["start"], end=s["end"],
                              overhang=s["overhang"], meta=False, unique=s["unique"],
                              core=s["core"] or (s["name"] in core_set),
                              standard=s["standard"] or (s["name"] in std_set),
                              in_insert=s["in_insert"]))
            seen.add((s["name"], s["pos"]))
    blocks = [dict(start=a, end=b, exon=is_up) for a, b, is_up in case_blocks(c.raw, min_len=10)]
    return dict(name=c.id, seq=c.seq, circular=c.circular, colors=colors, sites=sites,
                blocks=blocks,
                features=[f for f in c.features if f["type"] != "source"],
                variants=[dict(id=v.id, pos=v.pos, ref=v.ref, alt=v.alt) for v in variants])


def render_map(c, variants, meta, colors, height=660):
    html = HTML.replace("__DATA__", json.dumps(map_data(c, variants, meta, colors)).replace("</", "<\\/"))
    components.html(html, height=height, scrolling=False)


HTML = r'''<!doctype html><html><head><meta charset="utf-8"><style>
html,body{margin:0;height:100%;background:transparent;font-family:ui-monospace,Menlo,monospace;color:#ccc;user-select:none}
#bar,#info{display:flex;gap:6px;align-items:center;flex-wrap:wrap;padding:4px 2px;font-size:12px}
button,input[type=text],select{background:transparent;color:inherit;border:1px solid currentColor;border-radius:3px;padding:3px 8px;font:inherit;cursor:pointer}
select option{background:#0B111E;color:#E2E8F0}
button:disabled{opacity:.35;cursor:default} input[type=text]{cursor:text;width:190px}
#svg{width:100%;height:calc(100vh - 74px);display:block;cursor:grab} #svg:active{cursor:grabbing}
</style></head><body>
<div id="bar"><button id="bmode"></button><button id="zi">＋</button><button id="zo">－</button>
<input type="text" id="go" placeholder="Go to bp, or find sequence ⏎"><label><input type="checkbox" id="cut"> unique cutters</label><select id="enzmode" title="Restriction enzyme set"><option value="standard" selected>Enzymes: Standard Cloning (~70)</option><option value="core">Enzymes: Core MCS (25)</option><option value="all">Enzymes: All Commercial NEB</option></select><span id="pos" style="opacity:.6"></span></div>
<svg id="svg"></svg>
<div id="info"><span id="seltxt"></span><button id="c1">Copy</button><button id="c2">Copy rev. comp.</button><button id="c3">Copy FASTA</button><span id="msg" style="opacity:.8"></span></div>
<script>
const D=__DATA__,L=D.seq.length,C=D.colors,NS='http://www.w3.org/2000/svg',svg=document.getElementById('svg');
const $=i=>document.getElementById(i),CMP={A:'T',T:'A',G:'C',C:'G'},BC={A:'#34d399',C:'#60a5fa',G:'#fbbf24',T:'#f87171'};
const PAL=['#f59e0b','#a78bfa','#34d399','#f472b6','#60a5fa','#fb7185','#fbbf24','#2dd4bf'];
document.body.style.color=C.tx;
let mode='circ',vs=0,ve=L,sel=null,selName='',drag=null,W=800,H=500,showAll=false,enzMode='standard',geo={bt:0,bb:0},hoverFi=null,pinFi=null,rafId=null,arcEls=[];
const feats=D.features.map((f,i)=>Object.assign({},f,{color:f.label==='insert'?C.ac:(f.type==='primer_bind'?'#e879f9':PAL[i%PAL.length])}));
const fmt=n=>Math.round(n).toLocaleString(),clamp=(x,a,b)=>Math.max(a,Math.min(b,x));
const rc=s=>s.split('').reverse().map(c=>CMP[c]||'N').join('');
function lanes(items){const o=items.map((_,i)=>i).sort((a,b)=>items[a].start-items[b].start),ends=[],r=[];
 for(const i of o){let l=ends.findIndex(e=>e<=items[i].start);if(l<0){l=ends.length;ends.push(0)}ends[l]=items[i].end;r[i]=l}return r}
const fl=lanes(feats);
function niceStep(x){const e=Math.pow(10,Math.floor(Math.log10(Math.max(x,1))));for(const m of [1,2,5,10])if(m*e>=x)return m*e;return 10*e}
function el(n,a,p,t){const e=document.createElementNS(NS,n);for(const k in a)e.setAttribute(k,a[k]);if(t!==undefined)e.textContent=t;(p||svg).appendChild(e);return e}
const tip=f=>`${f.label} (${f.type}) ${f.start+1}..${f.end}, ${f.end-f.start} bp, strand ${f.strand<0?'-':'+'}`;
function render(){svg.innerHTML='';W=Math.max(svg.clientWidth||820,mode==='circ'?820:700);H=svg.clientHeight||520;svg.setAttribute('viewBox',`0 0 ${W} ${H}`);
 mode==='circ'?drawCirc():drawLin();$('bmode').textContent=mode==='circ'?'Linear view':'Circular view';info()}
function drawCirc(){
 const TOP_H=82,cx=W/2,cy=TOP_H+(H-TOP_H-16)/2,R=Math.max(82,Math.min((W-450)/2,(H-TOP_H-68)/2));
 const P=(a,r)=>{const t=2*Math.PI*a/L-Math.PI/2;return[cx+r*Math.cos(t),cy+r*Math.sin(t)]};
 const arc=(a0,a1,r0,r1)=>{const g=(a1-a0)/L>.5?1:0,p=[P(a0,r1),P(a1,r1),P(a1,r0),P(a0,r0)];return `M${p[0]}A${r1},${r1} 0 ${g} 1 ${p[1]}L${p[2]}A${r0},${r0} 0 ${g} 0 ${p[3]}Z`};
 geo.R=R;geo.cx=cx;geo.cy=cy;arcEls=[];
 const defs=el('defs');
 const flt=el('filter',{id:'arc-glow',x:'-35%',y:'-35%',width:'170%',height:'170%'},defs);
 el('feGaussianBlur',{stdDeviation:'3.5',result:'blur'},flt);
 const mrg=el('feMerge',{},flt);el('feMergeNode',{in:'blur'},mrg);el('feMergeNode',{in:'SourceGraphic'},mrg);
 el('circle',{cx,cy,r:R,fill:'none',stroke:C.tx,'stroke-opacity':.45,'stroke-width':1.5});
 const st=niceStep(L/12);for(let p=0;p<L;p+=st){const a=P(p,R),b=P(p,R+6),t=P(p,R+17);
  el('line',{x1:a[0],y1:a[1],x2:b[0],y2:b[1],stroke:C.tx,'stroke-opacity':.5});
  el('text',{x:t[0],y:t[1]+3,'text-anchor':'middle','font-size':9,fill:C.tx,'fill-opacity':.45},null,fmt(p))}
 feats.forEach((f,i)=>{const l=fl[i],d=el('path',{d:arc(f.start,Math.max(f.end,f.start+L*.004),R-16*l-14,R-16*l),fill:f.color,'fill-opacity':.85,cursor:'pointer'});
  d.dataset.fi=i;arcEls[i]=d});
 if(sel)el('path',{d:arc(sel[0],Math.max(sel[1],sel[0]+L*.003),R+2,R+9),fill:C.ac});
 const items=[];
 feats.forEach((f,i)=>items.push({a:(f.start+f.end)/2,t:`${f.label} (${f.start+1}..${f.end})`,c:f.color,k:'fi',v:i}));
 const enzMatch=s=>enzMode==='all'||(enzMode==='core'?s.core:s.standard)||s.meta;
 D.sites.forEach((s,i)=>{if(enzMatch(s)&&((showAll&&s.unique)||s.meta))items.push({a:s.pos,t:`${s.name} (${s.pos+1})`,c:C.tx,k:'si',v:i})});
 D.variants.forEach((v,i)=>items.push({a:v.pos,t:v.id,c:'#ef4444',k:'vi',v:i}));
 const sides={'1':[],'-1':[]};items.forEach(it=>{it.p=P(it.a,R+8);sides[it.p[0]>=cx?'1':'-1'].push(it)});
 for(const s of [1,-1]){const arr=sides[s].sort((x,y)=>x.p[1]-y.p[1]);let prev=TOP_H+10;arr.forEach(it=>{it.y=Math.max(it.p[1],prev+13);prev=it.y});
  let nx=H-22;for(let i=arr.length-1;i>=0;i--){arr[i].y=Math.min(arr[i].y,nx);nx=arr[i].y-13}
  arr.forEach(it=>{const lx=cx+s*(R+Math.max(46,R*0.36)),q=P(it.a,R+2);
   el('polyline',{points:`${q} ${it.p} ${lx},${it.y}`,fill:'none',stroke:it.c,'stroke-opacity':.45});
   const t=el('text',{x:lx+s*4,y:it.y+3,'text-anchor':s>0?'start':'end','font-size':10.5,fill:it.c,cursor:'pointer'},null,it.t);t.dataset[it.k]=it.v})}
 el('text',{x:cx,y:cy-6,'text-anchor':'middle','font-size':14,'font-weight':700,fill:C.ac},null,D.name.length>26?D.name.slice(0,25)+'…':D.name);
 el('text',{x:cx,y:cy+12,'text-anchor':'middle','font-size':12,fill:C.tx},null,`${fmt(L)} bp`);
 el('text',{x:cx,y:cy+30,'text-anchor':'middle','font-size':9.5,fill:C.tx,'fill-opacity':.5},null,'hover arc to inspect · click insert to zoom');
 el('g',{id:'inspector'});drawInspector();}
function drawInspector(){
 const g=$('inspector');if(!g||mode!=='circ')return;g.innerHTML='';
 const bw=Math.min(W-36,680),bx=(W-bw)/2,by=4,bh=72,fi=hoverFi!==null?hoverFi:pinFi;
 arcEls.forEach((a,i)=>{if(!a)return;const on=i===fi;
  if(on){a.setAttribute('filter','url(#arc-glow)');a.setAttribute('fill-opacity','1')}
  else{a.removeAttribute('filter');a.setAttribute('fill-opacity',fi===null?'.85':'.55')}});
 if(fi===null||!feats[fi]){
  el('rect',{x:bx,y:by,width:bw,height:bh,rx:7,fill:'#131C2E','fill-opacity':.55,stroke:C.tx,'stroke-opacity':.22,'stroke-dasharray':'4 3'},g);
  el('text',{x:W/2,y:by+bh/2+4,'text-anchor':'middle','font-size':11,fill:C.tx,'fill-opacity':.5},g,'Hover any plasmid feature arc to inspect linear span · Click insert to zoom');
  return}
 const f=feats[fi],len=Math.max(1,f.end-f.start),mid=(f.start+f.end)/2;
 const t=2*Math.PI*mid/L-Math.PI/2,ax=geo.cx+geo.R*Math.cos(t),ay=geo.cy+geo.R*Math.sin(t);
 const boxBottomY=by+bh;
 const boxAnchorX=clamp(ax<geo.cx?ax+56:ax-56,bx+36,bx+bw-36);
 const elbowY=Math.max(boxBottomY+24,ay-Math.max(36,(ay-boxBottomY)*0.48));
 const pts=`${ax.toFixed(1)},${ay.toFixed(1)} ${ax.toFixed(1)},${elbowY.toFixed(1)} ${boxAnchorX.toFixed(1)},${boxBottomY}`;
 el('polyline',{points:pts,fill:'none',stroke:f.color,'stroke-width':4,'stroke-opacity':.28,'stroke-linecap':'round','stroke-linejoin':'round'},g);
 el('polyline',{points:pts,fill:'none',stroke:'#F8FAFC','stroke-width':1.6,'stroke-linecap':'round','stroke-linejoin':'round'},g);
 el('circle',{cx:ax,cy:ay,r:3.5,fill:f.color,stroke:'#0B111E','stroke-width':1.2},g);
 el('circle',{cx:boxAnchorX,cy:boxBottomY,r:3,fill:'#F8FAFC'},g);
 el('rect',{x:bx,y:by,width:bw,height:bh,rx:7,fill:'#131C2E','fill-opacity':.96,stroke:f.color,'stroke-width':1.4},g);
 el('text',{x:bx+12,y:by+18,'font-size':12,'font-weight':700,fill:f.color},g,f.label);
 const tag=f.label==='insert'?'CLONED INSERT':f.type.replace(/_/g,' ').toUpperCase();
 el('text',{x:bx+18+f.label.length*7.4,y:by+18,'font-size':9,fill:C.tx,'fill-opacity':.65},g,tag);
 el('text',{x:bx+bw-12,y:by+18,'text-anchor':'end','font-size':11,fill:'#E2E8F0'},g,`${fmt(f.start+1)}..${fmt(f.end)} · ${fmt(len)} bp · ${f.strand<0?'-':'+'} strand`);
 const barX=bx+12,barY=by+26,barW=bw-24,barH=21;
 el('rect',{x:barX,y:barY,width:barW,height:barH,rx:4,fill:'#0B111E',stroke:f.color,'stroke-width':1.5},g);
 const ovBlocks=(D.blocks||[]).filter(b=>b.end>f.start&&b.start<f.end);
 let summaryParts=[];
 if(ovBlocks.length>1){
  let exN=0,inN=0;
  ovBlocks.forEach(b=>{const s0=Math.max(b.start,f.start),s1=Math.min(b.end,f.end),blen=s1-s0;
   const rx=barX+(s0-f.start)/len*barW,rw=Math.max(2,blen/len*barW);
   el('rect',{x:rx,y:barY+2,width:rw,height:barH-4,rx:2,fill:b.exon?f.color:'#334155','fill-opacity':b.exon?.88:.55},g);
   const lblTxt=b.exon?`Exon (${blen} bp)`:(inN===0?"5' Intron":"3' Intron");
   if(b.exon){exN++;summaryParts.push(`Exon (${blen} bp)`)}else{summaryParts.push(`${inN===0?"5'":"3'"} Intron (${blen} bp)`);inN++}
   if(rw>52)el('text',{x:rx+rw/2,y:barY+14,'text-anchor':'middle','font-size':9.5,'font-weight':b.exon?700:500,fill:b.exon?'#0B111E':'#CBD5E1'},g,lblTxt)});
 }else{el('rect',{x:barX+2,y:barY+2,width:barW-4,height:barH-4,rx:2,fill:f.color,'fill-opacity':.25},g);
  el('text',{x:W/2,y:barY+14,'text-anchor':'middle','font-size':10,'font-weight':600,fill:'#E2E8F0'},g,`${f.label} (${fmt(len)} bp) ${f.strand<0?'<<<':'>>>'}`)}
 const enzMatch=s=>enzMode==='all'||(enzMode==='core'?s.core:s.standard)||s.meta;
 const inSites=D.sites.filter(s=>enzMatch(s)&&(!showAll||s.unique||s.meta)&&s.pos>=f.start&&s.pos<=f.end);
 inSites.forEach(s=>{const sx=barX+(s.pos-f.start)/len*barW;
  el('line',{x1:sx,x2:sx,y1:barY,y2:barY+barH,stroke:'#94A3B8','stroke-width':1,'stroke-opacity':.7},g)});
 const inVars=D.variants.filter(v=>v.pos>=f.start&&v.pos<=f.end);
 inVars.forEach(v=>{const vx=barX+(v.pos-f.start)/len*barW;
  el('line',{x1:vx,x2:vx,y1:barY-2,y2:barY+barH+2,stroke:'#FACC15','stroke-width':1.8},g);
  el('text',{x:vx,y:barY-3,'text-anchor':'middle','font-size':8.5,'font-weight':700,fill:'#FACC15'},g,v.id.split('_')[0])});
 el('text',{x:bx+12,y:by+62,'font-size':9,fill:'#64748B'},g,`${fmt(f.start+1)} bp`);
 el('text',{x:bx+bw-12,y:by+62,'text-anchor':'end','font-size':9,fill:'#64748B'},g,`${fmt(f.end)} bp`);
 const midItems=[...summaryParts];
 if(inVars.length)midItems.push('Variants '+inVars.map(v=>v.id.split('_')[0]).join(', '));
 if(!midItems.length)midItems.push(`${inSites.length} enzyme site(s) in span`);
 el('text',{x:W/2,y:by+62,'text-anchor':'middle','font-size':9,fill:'#94A3B8'},g,midItems.join(' · '));
}
function drawLin(){
 const M=24,pw=W-2*M,span=ve-vs,ppb=pw/span,X=b=>M+(b-vs)*ppb;
 const enzMatch=s=>enzMode==='all'||(enzMode==='core'?s.core:s.standard)||s.meta;
 const vis=D.sites.map((s,i)=>[s,i]).filter(([s])=>enzMatch(s)&&(showAll||s.meta||s.in_insert)&&s.pos>=vs&&s.pos<=ve).sort((a,b)=>a[0].pos-b[0].pos);
 const ends=[],pl=[];vis.forEach(([s,i])=>{const lbl=`${s.name} (${s.pos+1})`,w=lbl.length*6.9,x0=clamp(X(s.pos)-3,M,Math.max(M,W-w-12));let l=ends.findIndex(e=>e+14<=x0);
  if(l<0){if(ends.length>=7)return;l=ends.length;ends.push(0)}ends[l]=x0+w;pl.push([s,i,l,x0,w,lbl])});
 const topOff=Math.max(70,Math.round((H-(Math.max(1,ends.length)*15+230))/2));
 const ry=topOff+24+Math.max(1,ends.length)*15+10,sy=ry+44,bt=ry+22,bb=sy+28;geo.bt=bt;geo.bb=bb;geo.ppb=ppb;
 if(sel&&sel[1]>vs&&sel[0]<ve){const a=X(Math.max(sel[0],vs)),b=X(Math.min(sel[1],ve));el('rect',{x:a,y:ry-8,width:Math.max(b-a,2),height:bb-ry+10,fill:C.ac,'fill-opacity':.22})}
 pl.forEach(([s,i,l,x0,w,lbl])=>{const y=topOff+18+l*15,sx=X(s.pos);el('line',{x1:sx,y1:ry,x2:clamp(sx,x0,x0+w),y2:y+3,stroke:C.tx,'stroke-opacity':.4});
  const t=el('text',{x:x0,y,'font-size':11,'font-weight':700,fill:C.tx,cursor:'pointer'},null,lbl);t.dataset.si=i});
 el('line',{x1:M,x2:W-M,y1:ry,y2:ry,stroke:C.tx,'stroke-width':1.5});
 const st=niceStep(70/ppb);for(let p=Math.ceil(vs/st)*st;p<=ve;p+=st){el('line',{x1:X(p),x2:X(p),y1:ry,y2:ry+6,stroke:C.tx});
  el('text',{x:X(p),y:ry+18,'text-anchor':'middle','font-size':10,fill:C.tx,'fill-opacity':.7},null,fmt(p))}
 if(ppb>=7){const fs=Math.min(15,ppb/.65);for(let i=Math.max(0,Math.floor(vs));i<Math.min(L,Math.ceil(ve));i++){const ch=D.seq[i],x=X(i)+ppb/2;
  el('text',{x,y:sy,'text-anchor':'middle','font-size':fs,'font-family':'monospace',fill:BC[ch]||C.tx},null,ch);
  el('text',{x,y:sy+fs+3,'text-anchor':'middle','font-size':fs,'font-family':'monospace',fill:C.tx,'fill-opacity':.4},null,CMP[ch]||'N')}}
 else{el('rect',{x:M,y:sy-8,width:pw,height:6,fill:C.tx,'fill-opacity':.3});el('rect',{x:M,y:sy,width:pw,height:6,fill:C.tx,'fill-opacity':.15})}
 const fy=sy+48,linEnds=[];
 feats.forEach((f,i)=>{if(f.end<vs||f.start>ve)return;const x0=Math.max(X(f.start),M-2),x1=Math.min(X(f.end),W-M+2),w=Math.max(x1-x0,3);
  const lx0=Math.max(x0,M),lx1=Math.max(x1,lx0+f.label.length*6.8+12);
  let lane=linEnds.findIndex(e=>e<lx0);if(lane<0){lane=linEnds.length;linEnds.push(0)}linEnds[lane]=lx1;
  const y=fy+lane*40,h=18,t=Math.min(10,w/2);
  const pts=f.strand<0?`${x0+w},${y} ${x0+t},${y} ${x0},${y+h/2} ${x0+t},${y+h} ${x0+w},${y+h}`:`${x0},${y} ${x0+w-t},${y} ${x0+w},${y+h/2} ${x0+w-t},${y+h} ${x0},${y+h}`;
  const p=el('polygon',{points:pts,fill:f.color,'fill-opacity':.88,cursor:'pointer'});p.dataset.fi=i;el('title',{},p,tip(f));
  const tx=el('text',{x:lx0,y:y+h+12,'font-size':10.5,fill:f.color,cursor:'pointer'},null,f.label);tx.dataset.fi=i});
 const varEnds=[],visVars=D.variants.map((v,i)=>[v,i]).filter(([v])=>v.pos>=vs&&v.pos<=ve).sort((a,b)=>a[0].pos-b[0].pos);
 visVars.forEach(([v,i])=>{const x=X(v.pos)+ppb/2,vw=v.id.length*6.5+10;
  let vl=varEnds.findIndex(e=>e<x-vw/2);if(vl<0){vl=varEnds.length;varEnds.push(-1e9)}varEnds[vl]=x+vw/2;
  const ly=ry-16-vl*14;
  const t=el('polygon',{points:`${x-5},${ry-13} ${x+5},${ry-13} ${x},${ry-3}`,fill:'#ef4444',cursor:'pointer'});t.dataset.vi=i;
  el('line',{x1:x,x2:x,y1:ry,y2:bb,stroke:'#ef4444','stroke-opacity':.5});
  if(vl>0)el('line',{x1:x,x2:x,y1:ry-13,y2:ly+2,stroke:'#ef4444','stroke-opacity':.45});
  el('text',{x,y:ly,'text-anchor':'middle','font-size':10.5,fill:'#ef4444'},null,v.id)});
 el('rect',{x:M,y:H-14,width:pw,height:7,fill:C.tx,'fill-opacity':.15});
 el('rect',{x:M+vs/L*pw,y:H-14,width:Math.max(span/L*pw,3),height:7,fill:C.ac});}
function setSel(a,b,name){sel=[clamp(a,0,L),clamp(b,0,L)];selName=name||'';}
function centerOn(bp,sp){mode='lin';sp=clamp(sp,25,L);vs=clamp(bp-sp/2,0,L-sp);ve=vs+sp}
function info(){const has=!!sel&&sel[1]>sel[0];['c1','c2','c3'].forEach(i=>$(i).disabled=!has);
 if(!has){$('seltxt').textContent='Click a feature, enzyme or variant — or drag over the sequence — to select.';return}
 const s=D.seq.slice(sel[0],sel[1]),gc=100*(s.split('').filter(c=>c==='G'||c==='C').length)/s.length;
 $('seltxt').textContent=`${selName?selName+': ':''}${fmt(sel[0]+1)}–${fmt(sel[1])} · ${fmt(s.length)} bp · GC ${gc.toFixed(1)}%`}
function copyText(t,label){const ok=()=>{$('msg').textContent='Copied '+label;setTimeout(()=>$('msg').textContent='',1800)};
 const fb=()=>{const a=document.createElement('textarea');a.value=t;document.body.appendChild(a);a.select();try{document.execCommand('copy')}catch(e){}a.remove();ok()};
 if(navigator.clipboard&&window.isSecureContext)navigator.clipboard.writeText(t).then(ok,fb);else fb()}
const selSeq=()=>D.seq.slice(sel[0],sel[1]);
$('c1').onclick=()=>copyText(selSeq(),'sequence');$('c2').onclick=()=>copyText(rc(selSeq()),'reverse complement');
$('c3').onclick=()=>copyText(`>${D.name}_${sel[0]+1}-${sel[1]}\n${selSeq()}\n`,'FASTA');
document.addEventListener('copy',e=>{if(sel&&sel[1]>sel[0]){e.clipboardData.setData('text/plain',selSeq());e.preventDefault()}});
$('bmode').onclick=()=>{if(mode==='circ')centerOn(sel?(sel[0]+sel[1])/2:0,Math.min(L,600));else mode='circ';render()};
function zoom(f,x){if(mode==='circ'){if(f<1){centerOn(sel?(sel[0]+sel[1])/2:L/2,Math.max(150,L/4))}}else{const sp=ve-vs,b=vs+((x==null?W/2:x)-24)/((W-48)/sp);
 if(f>1&&sp>=L*.9){mode='circ'}else{const ns=clamp(sp*f,25,L);vs=clamp(b-(b-vs)*ns/sp,0,L-ns);ve=vs+ns}}render()}
$('zi').onclick=()=>zoom(.6);$('zo').onclick=()=>zoom(1.6);$('cut').onchange=e=>{showAll=e.target.checked;render()};
$('enzmode').onchange=e=>{enzMode=e.target.value;render()};
svg.addEventListener('wheel',e=>{e.preventDefault();const[x,y]=ptr(e);
 if(mode==='circ'){if(e.deltaY<-2){centerOn(bpCirc(x,y),Math.max(150,L/4));render()}}else zoom(clamp(Math.exp(e.deltaY*.002),.5,2),x)},{passive:false});
$('go').addEventListener('keydown',e=>{if(e.key!=='Enter')return;const v=e.target.value.trim();if(!v)return;
 if(/^\d+$/.test(v)){const p=clamp(+v-1,0,L-1);setSel(p,p+1,'position');centerOn(p,ve-vs<L&&mode==='lin'?ve-vs:200)}
 else{const q=v.toUpperCase().replace(/[^ACGT]/g,''),i=q?D.seq.indexOf(q):-1,j=q?D.seq.indexOf(rc(q)):-1,k=i>=0?i:j;
  if(k<0){$('msg').textContent='Not found on either strand';return}setSel(k,k+q.length,'match'+(i<0?' (reverse strand)':''));centerOn(k+q.length/2,Math.max(q.length*3,120))}
 $('msg').textContent='';render()});
function ptr(e){const r=svg.getBoundingClientRect();return[e.clientX-r.left,e.clientY-r.top]}
function bpCirc(x,y){let t=Math.atan2(y-geo.cy,x-geo.cx)+Math.PI/2;if(t<0)t+=2*Math.PI;return Math.round(t/(2*Math.PI)*L)%L}
const bpLin=x=>clamp(Math.floor(vs+(x-24)/((W-48)/(ve-vs))),0,L-1);
function stopAutoPan(){if(rafId!==null){cancelAnimationFrame(rafId);rafId=null}}
function startAutoPan(){if(rafId!==null)return;
 const step=()=>{
  if(!drag||drag.kind!=='sel'||mode!=='lin'){stopAutoPan();return}
  const M=24,EDGE=48,x=drag.curX,span=ve-vs;let delta=0;
  if(x<M+EDGE){const k=clamp((M+EDGE-x)/EDGE,0,2.5);delta=-k*span*0.024}
  else if(x>W-M-EDGE){const k=clamp((x-(W-M-EDGE))/EDGE,0,2.5);delta=k*span*0.024}
  if(delta!==0&&drag.moved){
   const nvs=clamp(vs+delta,0,L-span);
   if(nvs!==vs){vs=nvs;ve=vs+span;const b1=bpLin(clamp(x,M,W-M));setSel(Math.min(drag.b0,b1),Math.max(drag.b0,b1)+1,'');render()}
  }
  rafId=requestAnimationFrame(step);
 };
 rafId=requestAnimationFrame(step);
}
svg.addEventListener('mousedown',e=>{const[x,y]=ptr(e);drag={x0:x,y0:y,curX:x,curY:y,moved:false,t:e.target,vs0:vs,span:ve-vs};
 if(mode==='circ'){drag.kind='sel';drag.b0=bpCirc(x,y)}
 else if(y>H-24){drag.kind='mini';drag.moved=true;mini(x)}
 else if(e.shiftKey||(y>geo.bt&&y<geo.bb)){drag.kind='sel';drag.b0=bpLin(x);startAutoPan()}else drag.kind='pan';e.preventDefault()});
function mini(x){const sp=ve-vs;vs=clamp((x-24)/(W-48)*L-sp/2,0,L-sp);ve=vs+sp;render()}
window.addEventListener('mousemove',e=>{const[x,y]=ptr(e);
 if(mode==='circ'&&!drag){const fi=e.target&&e.target.dataset&&e.target.dataset.fi!==undefined?+e.target.dataset.fi:null;
  if(fi!==hoverFi){hoverFi=fi;drawInspector()}}
 if(mode==='lin'&&!drag)$('pos').textContent=x>24&&x<W-24?'bp '+fmt(bpLin(x)+1):'';
 if(!drag)return;drag.curX=x;drag.curY=y;if(Math.abs(x-drag.x0)+Math.abs(y-drag.y0)>3)drag.moved=true;if(!drag.moved)return;
 if(drag.kind==='mini')mini(x);
 else if(drag.kind==='sel'){const b1=mode==='circ'?bpCirc(x,y):bpLin(x);setSel(Math.min(drag.b0,b1),Math.max(drag.b0,b1)+1,'');render()}
 else{const nv=clamp(drag.vs0-(x-drag.x0)/geo.ppb,0,L-drag.span);vs=nv;ve=nv+drag.span;render()}});
window.addEventListener('mouseup',()=>{stopAutoPan();if(!drag)return;const d=drag;drag=null;if(d.moved)return;const t=d.t.dataset||{};
 if(t.fi!==undefined){const fi=+t.fi,f=feats[fi];setSel(f.start,f.end,f.label);
  if(mode==='circ'&&f.label==='insert'){const pad=Math.max(20,Math.round((f.end-f.start)*0.12));centerOn((f.start+f.end)/2,(f.end-f.start)+pad*2)}
  else if(mode==='circ'){pinFi=(pinFi===fi?null:fi)}
 }
 else if(t.si!==undefined){const s=D.sites[t.si];setSel(s.start,s.end,s.name+' site'+(s.overhang?' · '+s.overhang:''))}
 else if(t.vi!==undefined){const v=D.variants[t.vi];setSel(v.pos,v.pos+Math.max(v.ref.length,1),v.id)}
 else if(d.kind==='sel'&&mode==='lin')setSel(d.b0,d.b0+1,'');else if(mode==='circ'){sel=null;pinFi=null}render()});
svg.addEventListener('dblclick',e=>{const t=e.target&&e.target.dataset||{};if(t.fi!==undefined){const f=feats[+t.fi];setSel(f.start,f.end,f.label);
 const pad=Math.max(20,Math.round((f.end-f.start)*0.12));centerOn((f.start+f.end)/2,(f.end-f.start)+pad*2);render()}});
window.addEventListener('blur',stopAutoPan);document.addEventListener('mouseleave',e=>{if(e.buttons===0)stopAutoPan()});
window.addEventListener('keydown',e=>{if(e.target.tagName==='INPUT'||mode!=='lin')return;const sp=ve-vs;
 if(e.key==='ArrowLeft'||e.key==='ArrowRight'){vs=clamp(vs+(e.key==='ArrowLeft'?-1:1)*sp*.2,0,L-sp);ve=vs+sp;render()}});
window.addEventListener('resize',render);render();
</script></body></html>'''
