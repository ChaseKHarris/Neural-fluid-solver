// Rebuild the retained-data documentation figures. Optional Node.js utility; no CFD runs.
import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
const root=path.resolve(path.dirname(fileURLToPath(import.meta.url)),'..');
const inputs=[
  "000_single_cylindrical_channel/reference.json",
  "001_heated_lid_cavity/resultsSummary.json",
  "002_heated_annulus/resultsSummary.json",
  "004_heated_wrapped_pin/referenceSection.json",
  "004_heated_wrapped_pin/resultsSummary.json",
  "004_heated_wrapped_pin/helicalResultsSummary.json",
  "006_coupled_plane_wrapped_pin/resultsSummary.json",
  "006_coupled_plane_wrapped_pin/podSummary.json",
  "007_pod_wrapped_pin/resultsSummary.json"
];
function render(d){
  const out={}; const C=["#1762a3","#d66a29","#18816c","#8b58b0"], gray="#475569";
  const esc=s=>String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
  const tx=(x,y,s,opts="")=>`<text x="${x}" y="${y}" ${opts}>${esc(s)}</text>`;
  const line=(x,y,X,Y,opts="")=>`<line x1="${x}" y1="${y}" x2="${X}" y2="${Y}" ${opts}/>`;
  const rect=(x,y,w,h,fill,opts="")=>`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${fill}" ${opts}/>`;
  const circle=(x,y,r,fill,opts="")=>`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" ${opts}/>`;
  const poly=(p,fill,opts="")=>`<polygon points="${p.map(a=>a.map(v=>v.toFixed(2)).join(",")).join(" ")}" fill="${fill}" ${opts}/>`;
  const svg=(w,h,title,sub,body)=>`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" font-family="Arial, sans-serif" font-size="13" fill="#172033"><rect width="100%" height="100%" fill="white"/>${tx(24,30,title,'font-size="21" font-weight="bold"')}${tx(24,53,sub,'fill="#475569" font-size="12"')}${body}</svg>\n`;
  const qcolor=q=>{let stops=[[165,0,38],[244,109,67],[255,255,191],[102,189,99],[0,104,55]],u=Math.max(0,Math.min(1,q))*4,i=Math.min(3,Math.floor(u)),t=u-i;return `rgb(${stops[i].map((v,j)=>Math.round(v+(stops[i+1][j]-v)*t)).join(",")})`};
  const qbar=(x,y,w,label="Mean-ratio quality (1 = best)")=>Array.from({length:100},(_,i)=>rect(x+i*w/100,y,w/100+0.3,12,qcolor(i/99))).join("")+[0,.25,.5,.75,1].map(t=>tx(x+t*w,y+27,t,'text-anchor="middle" font-size="11"')).join("")+tx(x+w/2,y+44,label,'text-anchor="middle" font-size="12"');
  const norm=v=>Math.hypot(...v),sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,t)=>a.map(v=>v*t),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>a[0]*b[1]-a[1]*b[0];
  const triq=(p,t)=>{let a=sub(p[t[1]],p[t[0]]),b=sub(p[t[2]],p[t[0]]);return 2*Math.sqrt(3)*cross(a,b)/(dot(a,a)+dot(b,b)+dot(sub(a,b),sub(a,b)))};
  const rotate=(p,a)=>p.map(([x,y])=>[x*Math.cos(a)-y*Math.sin(a),x*Math.sin(a)+y*Math.cos(a)]);
  function meshPanels(panels,title,caption){
    let w=1000,h=426,body="";
    for(let i=0;i<panels.length;i++){let {p,t,label}=panels[i],x0=25+i*325,y0=91,q=t.map(v=>triq(p,v)),xx=p.map(a=>a[0]),yy=p.map(a=>a[1]),loX=Math.min(...xx),hiX=Math.max(...xx),loY=Math.min(...yy),hiY=Math.max(...yy),s=255/Math.max(hiX-loX,hiY-loY),f=([x,y])=>[x0+148+s*(x-(loX+hiX)/2),y0+128-s*(y-(loY+hiY)/2)];
    body+=t.map((v,k)=>poly(v.map(j=>f(p[j])),qcolor(q[k]),'stroke="#334155" stroke-width=".28"')).join("");
    body+=tx(x0+148,79,label,'text-anchor="middle" font-weight="bold"')+tx(x0+148,358,`${t.length.toLocaleString("en-US")} triangles · min q ${Math.min(...q).toFixed(4)}`,'text-anchor="middle" font-size="12"')}
    body+=qbar(330,373,340,"Transverse triangle quality");
    return svg(w,h,title,caption,body)
  }
  function chart(title,caption,panels){
    const cols=Math.min(2,panels.length),rows=Math.ceil(panels.length/cols),W=1000,H=78+rows*260+42;let b="";
    for(let i=0;i<panels.length;i++){
      const p=panels[i],px=26+(i%cols)*490,py=76+Math.floor(i/cols)*260,ww=420,hh=172,x0=px+50,y0=py+27;
      const points=p.series.flatMap(s=>s.points).filter(a=>a[1]!=null&&Number.isFinite(a[1])&&(!p.logY||a[1]>0));
      const X=x=>p.logX?Math.log10(x):x,Y=y=>p.logY?Math.log10(y):y;
      let xs=points.map(a=>X(a[0])),ys=points.map(a=>Y(a[1])),xl=Math.min(...xs),xh=Math.max(...xs),yl=Math.min(...ys),yh=Math.max(...ys);
      if(p.zero&&!p.logY)yl=0;if(xh===xl){xl-=.5;xh+=.5}if(yh===yl){yl-=.05;yh+=.05}else if(!p.zero){let m=(yh-yl)*.07;yl-=m;yh+=m}
      const xp=x=>x0+(X(x)-xl)/(xh-xl)*ww,yp=y=>y0+hh-(Y(y)-yl)/(yh-yl)*hh,format=v=>Math.abs(v)>=1000?Number(v.toPrecision(3)).toLocaleString("en-US"):Number(v.toPrecision(3)).toString();
      b+=tx(px,py+14,p.title,'font-weight="bold" font-size="14"');
      for(let j=0;j<=4;j++){let t=j/4,y=y0+hh*(1-t),v=yl+t*(yh-yl);b+=line(x0,y,x0+ww,y,'stroke="#dce3eb"')+tx(x0-7,y+4,format(p.logY?10**v:v),'text-anchor="end" font-size="11"')}
      b+=line(x0,y0,x0,y0+hh,`stroke="${gray}"`)+line(x0,y0+hh,x0+ww,y0+hh,`stroke="${gray}"`);
      const ticks=p.ticks||Array.from({length:5},(_,j)=>p.logX?10**(xl+(xh-xl)*j/4):xl+(xh-xl)*j/4);
      for(const x of ticks){b+=line(xp(x),y0+hh,xp(x),y0+hh+4,`stroke="${gray}"`)+tx(xp(x),y0+hh+18,p.labels?.[x]??format(x),'text-anchor="middle" font-size="11"')}
      b+=tx(x0+ww/2,y0+hh+37,p.xLabel||"",'text-anchor="middle" font-size="12"');
      for(let k=0;k<p.series.length;k++){
        const s=p.series[k],a=s.points.filter(v=>v[1]!=null&&Number.isFinite(v[1])&&(!p.logY||v[1]>0)),c=C[k%C.length];
        if(a.length>1&&!s.scatter)b+=`<polyline points="${a.map(v=>`${xp(v[0]).toFixed(2)},${yp(v[1]).toFixed(2)}`).join(" ")}" fill="none" stroke="${c}" stroke-width="2.2"/>`;
        b+=a.map(v=>circle(xp(v[0]),yp(v[1]),3.3,c,'stroke="white" stroke-width=".7"')).join("");
        if(s.label)b+=line(px+12+k*156,py+246,px+29+k*156,py+246,`stroke="${c}" stroke-width="3"`)+tx(px+34+k*156,py+250,s.label,'font-size="10.5"');
      }
    }
    return svg(W,H,title,caption,b)
  }
  const s=(label,points)=>({label,points});
  const pipe=d["000_single_cylindrical_channel/reference.json"];let pbody="";
  for(let i=0;i<pipe.refinement.length;i++){let r=pipe.refinement[i],y=94+i*66,w=670,x=235;pbody+=tx(24,y+18,`${r.cells} cells · Δr ${(r.dr*1e6).toFixed(2)} µm`,'font-weight="bold"');pbody+=Array.from({length:r.cells},(_,j)=>rect(x+j*w/r.cells,y,w/r.cells,29,j%2?"#dbeafe":"#a7d3eb",'stroke="#334155" stroke-width=".5"')).join("");pbody+=tx(x,y+45,"axis",'font-size="11"')+tx(x+w,y+45,"wall",'text-anchor="end" font-size="11"')}
  out["000_single_cylindrical_channel/reviewFigures/radialMesh.svg"]=svg(1000,365,"Radial finite-volume discretization","Reconstructed from reference.json cell counts; 1D shape quality is not applicable.",pbody);
  const cav=d["001_heated_lid_cavity/resultsSummary.json"];
  const cavityMesh=N=>{let p=[],t=[];for(let j=0;j<=N;j++)for(let i=0;i<=N;i++)p.push([i/N,j/N]);for(let j=0;j<N;j++)for(let i=0;i<N;i++){let a=j*(N+1)+i;t.push([a,a+1,a+N+2],[a,a+N+2,a+N+1])}return {p,t,label:`${N} × ${N} subdivisions`}};
  out["001_heated_lid_cavity/reviewFigures/meshPlanes.svg"]=meshPanels([12,24,48].map(cavityMesh),"Cavity mesh refinement","Exact structured-triangle reconstruction from case.json and rectangleTriangles.");
  let q=cav.meshQuality;out["001_heated_lid_cavity/reviewFigures/quality.svg"]=chart("Mesh shape and continuity diagnostic","Uniform right-isosceles triangles; local divergence is a solution metric, not mesh quality.",[{title:"Minimum and first-percentile triangle quality",zero:true,series:[s("minimum",[12,24,48].map(n=>[n,q.min])),s("q01",[12,24,48].map(n=>[n,q.q01]))],ticks:[12,24,48],xLabel:"Subdivisions per side"},{title:"RMS divergence at t = 10 s (1/s)",zero:true,series:["laminar","sst"].map(k=>s(k,cav.rows.filter(a=>a[0]===k&&a[2]===.25).map(a=>[a[1],a[9]]))),ticks:[12,24,48],xLabel:"Subdivisions per side"}]);
  const ann=d["002_heated_annulus/resultsSummary.json"];
  const annMesh=(name)=>{let [nr,nt,nz]=ann.mesh[name],p=[],t=[];for(let i=0;i<=nr;i++)for(let j=0;j<nt;j++){let r=.00381+(.008-.00381)*i/nr,a=j*2*Math.PI/nt;p.push([r*Math.cos(a),r*Math.sin(a)])}let ix=(i,j)=>i*nt+j%nt;for(let i=0;i<nr;i++)for(let j=0;j<nt;j++)t.push([ix(i,j),ix(i+1,j),ix(i+1,j+1)],[ix(i,j),ix(i+1,j+1),ix(i,j+1)]);return {p,t,label:`${name} · ${nr}r × ${nt}θ × ${nz}z`}};
  out["002_heated_annulus/reviewFigures/meshPlanes.svg"]=meshPanels(["coarse","medium","fine"].map(annMesh),"Annular prism cross-sections","Reconstructed from executed radial/angular counts and annularPrisms connectivity.");
  out["002_heated_annulus/reviewFigures/quality.svg"]=chart("Annulus mesh quality","Measured stored minima; cell count is the full volume prism count.",[{title:"Triangle and prism mean ratio",zero:true,series:[s("triangle",Object.values(ann.mesh).map(a=>[a[4],a[5]])),s("prism",Object.values(ann.mesh).map(a=>[a[4],a[6]]))],ticks:Object.values(ann.mesh).map(a=>a[4]),xLabel:"Prisms"},{title:"Minimum scaled Jacobian",zero:true,series:[s("prism",Object.values(ann.mesh).map(a=>[a[4],a[7]]))],ticks:Object.values(ann.mesh).map(a=>a[4]),xLabel:"Prisms"}]);
  const ref=d["004_heated_wrapped_pin/referenceSection.json"],base=ref.points,t=ref.cells;
  out["004_heated_wrapped_pin/reviewFigures/meshPlanes.svg"]=meshPanels([0,16,32].map(i=>({p:rotate(base,2*Math.PI*i/(ref.axialStations-1)),t,label:`z = ${(1000*ref.pitch*i/(ref.axialStations-1)).toFixed(2)} mm`})),"Measured wrapped-pin transverse mesh","Stored 004 reference section, rigid screw mapping at three actual stations.");
  function prismq(lo,hi){
    let a=sub(lo[1],lo[0]),b=sub(lo[2],lo[0]),da=sub(sub(hi[1],hi[0]),a),db=sub(sub(hi[2],hi[0]),b),dz=hi[0][2]-lo[0][2],q=1;
    for(let t of [0,.5,1]){let u=add(a,mul(da,t)),v=add(b,mul(db,t)),w=mul(sub(mul(v,2),u),1/Math.sqrt(3)),det=dz*cross(u,v)*2/Math.sqrt(3);
      for(let k=0;k<3;k++){let z=sub(hi[k],lo[k]);q=Math.min(q,3*Math.max(det,0)**(2/3)/(dot(u,u)+dot(w,w)+dot(z,z)))}}return q
  }
  function poorPlot(section,tri,span,slabs,rotation,title,caption){
    let n=section.length,p=[],values=[],cells=[];
    for(let k=0;k<=slabs;k++){let xy=rotate(section,rotation*k/slabs);p.push(...xy.map(a=>[...a,span*k/slabs]))}
    for(let k=0;k<slabs;k++)for(let T of tri){let ids=[...T.map(i=>i+k*n),...T.map(i=>i+(k+1)*n)];cells.push(ids);values.push(prismq(ids.slice(0,3).map(i=>p[i]),ids.slice(3).map(i=>p[i])))}
    let threshold=.45,visible=values.filter(v=>v<threshold).length;
    while(visible>2500&&threshold>.30){threshold=Math.round((threshold-.025)*1000)/1000;visible=values.filter(v=>v<threshold).length}
    const faces=new Map();
    for(let i=0;i<cells.length;i++){if(values[i]>=threshold)continue;for(let indices of [[0,1,2],[3,4,5],[0,1,4,3],[1,2,5,4],[2,0,3,5]]){let f=indices.map(j=>cells[i][j]),key=[...f].sort((a,b)=>a-b).join(",");if(faces.has(key))faces.delete(key);else faces.set(key,{f,q:values[i]})}}
    const project=([x,y,z])=>[x*.82-y*.57+z*.16,-x*.26-y*.38-z*.95],projected=p.map(project),xs=projected.map(a=>a[0]),ys=projected.map(a=>a[1]),xl=Math.min(...xs),xh=Math.max(...xs),yl=Math.min(...ys),yh=Math.max(...ys),scale=Math.min(560/(xh-xl),440/(yh-yl)),f=i=>[440+(projected[i][0]-(xl+xh)/2)*scale,302+(projected[i][1]-(yl+yh)/2)*scale];
    let b="";for(let z of [0,slabs]){let ids=Array.from({length:n},(_,j)=>j+z*n);const a=ids.map(i=>f(i));b+=`<rect x="${Math.min(...a.map(x=>x[0]))}" y="${Math.min(...a.map(x=>x[1]))}" width="${Math.max(...a.map(x=>x[0]))-Math.min(...a.map(x=>x[0]))}" height="${Math.max(...a.map(x=>x[1]))-Math.min(...a.map(x=>x[1]))}" fill="none" stroke="#94a3b8" stroke-dasharray="5 4"/>`}
    const ff=[...faces.values()].sort((a,b)=>a.f.reduce((s,i)=>s+p[i][0]*.57+p[i][1]*.82,0)/a.f.length-b.f.reduce((s,i)=>s+p[i][0]*.57+p[i][1]*.82,0)/b.f.length);
    b+=ff.map(a=>poly(a.f.map(f),qcolor(a.q),'stroke="#334155" stroke-width=".18"')).join("");
    b+=tx(25,86,`q < ${threshold.toFixed(3)}: ${visible.toLocaleString("en-US")} / ${cells.length.toLocaleString("en-US")} cells`,'font-weight="bold"')+tx(25,107,`Minimum q = ${Math.min(...values).toFixed(5)}`)+tx(25,128,"All higher-quality cells transparent.")+tx(25,149,"No cells removed from CFD.")+tx(25,170,"Orthographic projection; geometry scale preserved.")+qbar(275,548,330,"Prism mean-ratio quality");
    return svg(900,610,title,caption,b)
  }
  out["004_heated_wrapped_pin/reviewFigures/poorCells3D.svg"]=poorPlot(base,t,ref.pitch,ref.axialStations-1,2*Math.PI,"Wrapped-pin 3D quality hotspots","Computed from the retained first layer and the 65-station physical screw sweep.");
  let af=annMesh("fine");out["002_heated_annulus/reviewFigures/poorCells3D.svg"]=poorPlot(af.p,af.t,.0254,7,0,"Fine annulus: 3D quality filter","Reconstruction of the executed 4 × 28 × 7 prism mesh.");
  const full=d["004_heated_wrapped_pin/resultsSummary.json"],hel=d["004_heated_wrapped_pin/helicalResultsSummary.json"],closures=["laminar","prescribed_sst","k_omega_sst"],names=["Laminar","Prescribed SST","Transported SST"],labels={0:"Laminar",1:"Prescribed",2:"Transported"};
  out["004_heated_wrapped_pin/reviewFigures/closureComparison.svg"]=chart("Developing 3D closure comparison","Measured common mesh; 50 kW/m². Each closure solved independently.",[
    {title:"Pressure drop (Pa)",zero:true,ticks:[0,1,2],labels,series:[{points:full.cases.map((r,i)=>[i,r.meanStaticPressureDropPa]),scatter:true}]},
    {title:"Peak wall rise above inlet (K)",zero:true,ticks:[0,1,2],labels,series:[{points:full.cases.map((r,i)=>[i,r.maxPinTemperatureK-293.15]),scatter:true}]},
    {title:"Bulk rise (K)",zero:true,ticks:[0,1,2],labels,series:[{points:full.cases.map((r,i)=>[i,r.bulkRiseK]),scatter:true}]},
    {title:"Elapsed solve time (s)",zero:true,ticks:[0,1,2],labels,series:[{points:full.cases.map((r,i)=>[i,r.elapsedSeconds]),scatter:true}]}
  ]);
  const helseries=key=>closures.map((c,i)=>s(names[i],hel.cases.filter(a=>a.case===c&&a.converged).map(a=>[a.triangles,key==="rise"?a.maxPinTemperatureK-293.15:a[key]])));
  out["004_heated_wrapped_pin/reviewFigures/helicalConvergence.svg"]=chart("Fully developed helical 2D3C refinement","Fixed polygonal section. Nonconverged transported SST case excluded. Thermal convergence not established.",[
    {title:"Pressure drop (Pa)",logX:true,series:helseries("pressureDropPa"),ticks:[236,944,3776,15104],xLabel:"Transverse triangles"},
    {title:"Peak pin rise (K)",logX:true,series:helseries("rise"),ticks:[236,944,3776,15104],xLabel:"Transverse triangles"},
    {title:"RMS divergence (1/s)",logX:true,series:helseries("divergenceRMS"),ticks:[236,944,3776,15104],xLabel:"Transverse triangles"}
  ]);
  const mapped=d["006_coupled_plane_wrapped_pin/resultsSummary.json"],seriesError=k=>closures.map((c,i)=>s(names[i],mapped.cases.filter(a=>a.closure===c).sort((a,b)=>a.planes-b.planes).map(a=>[a.planes,a.errorVersus257Percent[k]])));
  out["006_coupled_plane_wrapped_pin/reviewFigures/axialErrors.svg"]=chart("Mapped axial refinement: error versus 257 planes","Finest comparator is not grid-converged. 49 planes uses targeted nonuniform spacing.",["pressure","outletVelocity","peakTemperatureRise","temperatureRiseField"].map((k,i)=>({title:["Pressure drop error (%)","Outlet velocity error (%)","Peak wall rise error (%)","Thermal field rise error (%)"][i],zero:true,series:seriesError(k),xLabel:"Axial planes",ticks:[5,33,65,129,257]})));
  const pod=d["006_coupled_plane_wrapped_pin/podSummary.json"];const pnames=["U","U rotating","p","T rise","k","ω"],plabels=Object.fromEntries(pnames.map((v,i)=>[i,v]));
  out["006_coupled_plane_wrapped_pin/reviewFigures/holdout.svg"]=chart("Alternate-plane POD holdout","Projection is an oracle diagnostic; cubic coefficients are interpolated from training planes.",[{title:"Relative field error (%)",zero:true,ticks:[0,1,2,3,4,5],labels:plabels,series:[s("projection",pod.results.map((a,i)=>[i,100*a.holdout.relativeL2])),s("cubic modal",pod.results.map((a,i)=>[i,100*a.holdout.cubicModalInterpolationL2])),s("linear direct",pod.results.map((a,i)=>[i,100*a.holdout.directLinearInterpolationL2]))]},{title:"Retained holdout modes",zero:true,ticks:[0,1,2,3,4,5],labels:plabels,series:[{points:pod.results.map((a,i)=>[i,a.holdout.modes]),scatter:true}]}]);
  const rom=d["007_pod_wrapped_pin/resultsSummary.json"];
  out["007_pod_wrapped_pin/reviewFigures/selectedComparison.svg"]=chart("Fastest passing steady POD settings","Reference = same coarse Cartesian 004 mesh; selected timings exclude basis training.",[
    {title:"Solve time (s)",zero:true,ticks:[0,1,2],labels,series:[s("Full order",rom.selected.map((a,i)=>[i,a.referenceSeconds])),s("POD",rom.selected.map((a,i)=>[i,a.elapsedSeconds]))]},
    {title:"Total free unknowns (sum of systems)",zero:true,ticks:[0,1,2],labels,series:[s("Full order",rom.selected.map((a,i)=>[i,a.referenceUnknowns])),s("POD",rom.selected.map((a,i)=>[i,a.freeUnknowns]))]},
    {title:"Observed full-order / POD solve time",zero:true,ticks:[0,1,2],labels,series:[{points:rom.selected.map((a,i)=>[i,a.speedup]),scatter:true}]},
    {title:"Peak pin rise (K)",zero:true,ticks:[0,1,2],labels,series:[s("Full order",rom.selected.map((a,i)=>[i,a.referencePeakPinC-20])),s("POD",rom.selected.map((a,i)=>[i,a.peakPinC-20]))]}
  ]);
  function setup(three){
    const pitch=12.7,r=3.81,wr=.75,orbit=4.46,centers=three?[[0,0],[pitch/2,pitch*Math.sqrt(3)/2],[-pitch/2,pitch*Math.sqrt(3)/2]]:[[0,0]];
    let cx=centers.reduce((s,a)=>s+a[0],0)/centers.length,cy=centers.reduce((s,a)=>s+a[1],0)/centers.length,pts=centers.map(a=>[a[0]-cx,a[1]-cy]),ap=three?Math.max(...pts.flatMap(([x,y])=>Array.from({length:6},(_,i)=>x*Math.cos(i*Math.PI/3)+y*Math.sin(i*Math.PI/3))))+5.21+1.2:5.61,scale=three?9.1:23,b="";
    for(let i=0;i<3;i++){let x0=164+i*332,y0=218,ang=i*Math.PI/2,f=([x,y])=>[x0+scale*x,y0-scale*y];b+=tx(x0,79,`z = ${[0,12.7,25.4][i]} mm · phase ${i*90}°`,'text-anchor="middle" font-weight="bold"');if(three)b+=poly(Array.from({length:6},(_,j)=>f([ap/Math.cos(Math.PI/6)*Math.cos(Math.PI/6+j*Math.PI/3),ap/Math.cos(Math.PI/6)*Math.sin(Math.PI/6+j*Math.PI/3)])),"#e4f1f8",'stroke="#334155" stroke-width="2"');else b+=circle(x0,y0,ap*scale,"#e4f1f8",'stroke="#334155" stroke-width="2"');for(let j=0;j<pts.length;j++){let a=pts[j],v=f(a),w=f(add(a,[orbit*Math.cos(ang),orbit*Math.sin(ang)]));b+=circle(...v,r*scale,"#f4bc7c",'stroke="#9a4b14" stroke-width="1.7"')+circle(...w,wr*scale,"#64748b",'stroke="#334155"');if(three)b+=tx(v[0],v[1]+4,["1,1","2,1","2,2"][j],'text-anchor="middle" font-size="11"');}}
    b+=rect(24,377,952,120,"#f1f5f9",'rx="8"')+tx(42,402,"INLET  z = 0",'font-weight="bold"')+tx(42,424,"Water · 0.8 m/s mean skewed axial flow · 293.15 K · 5% turbulence intensity")+tx(42,451,"HEATED PIN  250 kW/m²  |  WIRE + DUCT  adiabatic, no slip",'font-weight="bold"')+tx(42,475,"OUTLET  z = 25.4 mm · zero gauge traction  |  pitch 50.8 mm · OD 7.62 / wire 1.50 mm");
    return svg(1000,515,three?"Three-pin triangular lattice — half-pitch setup":"Single wrapped pin — half-pitch setup","Geometry/BC schematic from CoolingCase dimensions; tangent-junction fill omitted from illustration.",b)
  }
  out["008_single_pin_cooling_reference/reviewFigures/setup.svg"]=setup(false);
  out["009_three_pin_cooling_reference/reviewFigures/setup.svg"]=setup(true);
  return out;
}
const data=Object.fromEntries(inputs.map(p=>[p,JSON.parse(fs.readFileSync(path.join(root,p),'utf8'))]));
for(const [p,content] of Object.entries(render(data))){const dest=path.join(root,p);fs.mkdirSync(path.dirname(dest),{recursive:true});fs.writeFileSync(dest,content);}
