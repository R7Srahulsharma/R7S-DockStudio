"use strict";
/* Actual-coordinate offline cartoon renderer. No invented bonds or residues. */
window.DockCartoon=(()=>{
 const AA=new Set("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL MSE SEC PYL HID HIE HIP CYX ASH GLH LYN".split(" "));
 const PALETTE=["#59c3ed","#67d7a4","#d3a8f1","#f0b55b","#8da3fc","#f28da6","#53d8d7","#c7d96f"];
 const CPK={C:"#57c86c",N:"#4f80ef",O:"#ef4e55",S:"#e9c94a",P:"#eea04e",H:"#eeeeee",F:"#8cdb79",CL:"#38db47",BR:"#a54d39",I:"#aa79d0",ZN:"#a5a5b9",MG:"#8be04e",CA:"#86b66a",FE:"#cc743e",CU:"#b97850"};
 const plus=(a,b)=>a.map((v,i)=>v+b[i]),sub=(a,b)=>a.map((v,i)=>v-b[i]),mul=(a,k)=>a.map(v=>v*k),dot=(a,b)=>a.reduce((z,v,i)=>z+v*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]],len=a=>Math.hypot(...a),unit=a=>len(a)>1e-8?mul(a,1/len(a)):[0,0,1],lerp=(a,b,t)=>a.map((v,i)=>v+(b[i]-v)*t);
 function atomElement(a){const t=a.element||a.atom.replace(/[^A-Za-z]/g,"").slice(0,1);return ({A:"C",OA:"O",NA:"N",SA:"S",HD:"H",HS:"H"})[t]||t.toUpperCase()}
 function shade(hex,v){let s=hex.replace("#","");let x=[0,2,4].map(i=>Math.round(Math.min(255,Math.max(0,parseInt(s.slice(i,i+2),16)*v))));return "rgb("+x.join(",")+")"}
 function spectrum(t){const h=Math.min(1,Math.max(0,t))*4;const a=Math.floor(h),x=h-a;const stops=[[66,123,240],[56,199,220],[74,211,122],[232,211,83],[244,94,97]];const b=stops[Math.min(a+1,4)],c=stops[Math.min(a,4)];return "#"+c.map((v,i)=>Math.round(v+(b[i]-v)*x).toString(16).padStart(2,"0")).join("")}
 function cat(a,b,c,d,t){const t2=t*t,t3=t2*t;return b.map((v,i)=>.5*((2*v)+(-a[i]+c[i])*t+(2*a[i]-5*v+4*c[i]-d[i])*t2+(-a[i]+3*v-3*c[i]+d[i])*t3))}
 function build(structure){
   const residues=new Map();const chains=[...new Set(structure.receptor.filter(a=>AA.has(a.res)).map(a=>a.chain))];
   for(const a of structure.receptor){if(!AA.has(a.res))continue;const k=a.chain+"|"+a.resnum; if(!residues.has(k))residues.set(k,{});residues.get(k)[a.atom]=a}
   const segments=[];let seg=[];const caList=[...residues.values()].filter(r=>r.CA);
   const annotation=a=>{const n=parseInt(a.resnum,10);return (structure.secondary_structure||[]).find(q=>q.chain===a.chain&&q.start<=n&&n<=q.end)?.kind||"coil"};
   for(let i=0;i<caList.length;i++){const r=caList[i],a=r.CA;if(seg.length&&(seg.at(-1).a.chain!==a.chain||len(sub(seg.at(-1).a.xyz,a.xyz))>4.65)){segments.push(seg);seg=[]}seg.push({a,oxygen:r.O?.xyz,kind:annotation(a),i,chainIndex:chains.indexOf(a.chain)})}if(seg.length)segments.push(seg);
   return {segments,caList,chains,count:caList.length};
 }
 function colorFor(r,n,mode){return mode==="spectrum"?spectrum(r.i/Math.max(1,n-1)):mode==="secondary"?({helix:"#e984ab",sheet:"#e8c76b",coil:"#6ec9ea"})[r.kind]:PALETTE[(r.chainIndex+PALETTE.length)%PALETTE.length]}
 function render(ctx,cv,structure,opt){
   const w=cv.width,h=cv.height;const hits=[];const rec=structure.receptor,lig=structure.ligand,all=[...rec,...lig];
   if(!all.length)return hits;
   const geom=structure._cartoon||(structure._cartoon=build(structure));
   if(!geom.bounds){const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];for(const a of all)for(let j=0;j<3;j++){lo[j]=Math.min(lo[j],a.xyz[j]);hi[j]=Math.max(hi[j],a.xyz[j])}const center=lo.map((v,i)=>(v+hi[i])/2);let extent=1;for(const a of all)extent=Math.max(extent,len(sub(a.xyz,center)));geom.bounds={center,extent}}
   const c=opt.focus?structure.pose.center:geom.bounds.center;
   const extent=opt.focus?Math.max(...structure.pose.size)/2:geom.bounds.extent;
   const scale=Math.min(w,h)/(2.25*extent)*opt.zoom;
   const cx=Math.cos(opt.rx),sx=Math.sin(opt.rx),cy=Math.cos(opt.ry),sy=Math.sin(opt.ry);function rotated(v){const [x,y,z]=v;const a=x*cy+z*sy,b=-x*sy+z*cy;return [a,y*cx-b*sx,y*sx+b*cx]}
   function project(v){let [x,y,z]=rotated(sub(v,c));return [w/2+x*scale,h/2-y*scale,z]}
   const bg=opt.background||"#101b2b";ctx.fillStyle=bg;ctx.fillRect(0,0,w,h);
   const rgb=[1,3,5].map(i=>parseInt(bg.slice(i,i+2),16));const lightBg=(rgb[0]*.299+rgb[1]*.587+rgb[2]*.114)>140;
   const ink=lightBg?"#182337":"#edf5ff";const primitives=[];
   const representation=opt.preview&&opt.representation!=="ligand-only"?"trace":opt.representation;
   const pocketKeys=geom.pocketKeys||(geom.pocketKeys=new Set((structure.pose_contacts||[]).map(a=>[a.chain,a.residue_number,a.residue].join("|"))));
   const pocketAtoms=geom.pocketAtoms||(geom.pocketAtoms=rec.filter(a=>pocketKeys.has([a.chain,a.resnum,a.res].join("|"))));
   const flush=()=>{primitives.sort((a,b)=>a.z-b.z);primitives.forEach(p=>p.draw());primitives.length=0};
   const radius=(a)=>({C:1.7,N:1.55,O:1.52,S:1.8,P:1.8,F:1.47,CL:1.75,BR:1.85,I:1.98})[atomElement(a)]||1.6;
   const v=Array.from({length:8},(_,i)=>project(structure.pose.center.map((x,j)=>x+((i>>j)&1?structure.pose.size[j]/2:-structure.pose.size[j]/2))));
   if(opt.showGrid&&opt.gridOpacity>0){
     ctx.save();ctx.globalAlpha=opt.gridOpacity/100;ctx.fillStyle=opt.gridColor||"#a78bfa";
     // Paint the visible projection as one silhouette, so overlap does not multiply opacity.
     const pts=v.map(p=>p.slice(0,2)).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
     const turn=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]);
     const hull=[];for(const p of pts){while(hull.length>=2&&turn(hull.at(-2),hull.at(-1),p)<=0)hull.pop();hull.push(p)}
     const base=hull.length;for(const p of pts.slice(0,-1).reverse()){while(hull.length>base&&turn(hull.at(-2),hull.at(-1),p)<=0)hull.pop();hull.push(p)}
     ctx.beginPath();hull.forEach((p,i)=>i?ctx.lineTo(...p):ctx.moveTo(...p));ctx.closePath();ctx.fill();ctx.restore();
   }
   function face(pts,color,normal){const q=pts.map(project);if(q.every(p=>p[0]<-10)||q.every(p=>p[0]>w+10)||q.every(p=>p[1]<-10)||q.every(p=>p[1]>h+10))return;const n=rotated(normal||unit(cross(sub(pts[1],pts[0]),sub(pts[2],pts[0]))));const light=.62+.43*Math.abs(dot(n,unit([-.35,.55,.8])));primitives.push({z:q.reduce((v,p)=>v+p[2],0)/q.length,draw(){ctx.fillStyle=shade(color,light);ctx.strokeStyle=ctx.fillStyle;ctx.lineWidth=.52;ctx.beginPath();q.forEach((p,i)=>i?ctx.lineTo(p[0],p[1]):ctx.moveTo(p[0],p[1]));ctx.closePath();ctx.fill();ctx.stroke()}})}
   function stroke(a,b,color,width){const x=project(a),y=project(b);primitives.push({z:(x[2]+y[2])/2,draw(){ctx.strokeStyle=color;ctx.lineWidth=width;ctx.lineCap="round";ctx.beginPath();ctx.moveTo(x[0],x[1]);ctx.lineTo(y[0],y[1]);ctx.stroke()}})}
   function sphere(a,r,color,clickable=true){const p=project(a.xyz);if(p[0]<-r||p[0]>w+r||p[1]<-r||p[1]>h+r)return;primitives.push({z:p[2]+.01,draw(){if(opt.preview||r<2.5){ctx.fillStyle=color}else{const g=ctx.createRadialGradient(p[0]-r*.32,p[1]-r*.35,r*.07,p[0],p[1],r);g.addColorStop(0,shade(color,1.55));g.addColorStop(.48,color);g.addColorStop(1,shade(color,.46));ctx.fillStyle=g;}ctx.beginPath();ctx.arc(p[0],p[1],r,0,Math.PI*2);ctx.fill();if(clickable)hits.push({x:p[0],y:p[1],r,a})}})}
   if(opt.showProtein&&representation!=="ligand-only"){
     if(["cartoon","cartoon-pocket","trace"].includes(representation)){
       for(const seg of geom.segments){
         if(seg.length===1){sphere(seg[0].a,Math.max(2,scale*.27),colorFor(seg[0],geom.count,opt.colour));continue}
         if(representation==="trace"){for(let i=1;i<seg.length;i++)stroke(seg[i-1].a.xyz,seg[i].a.xyz,colorFor(seg[i],geom.count,opt.colour),Math.max(2,scale*.38));continue}
         seg.meshes=seg.meshes||{};
         let mesh=seg.meshes[opt.colour];
         if(!mesh){mesh=[];seg.meshes[opt.colour]=mesh;
         const sides=[];let previous=null;
         for(let i=0;i<seg.length;i++){
           const r=seg[i],t=unit(sub(seg[Math.min(i+1,seg.length-1)].a.xyz,seg[Math.max(i-1,0)].a.xyz));
           let side=r.oxygen?sub(r.oxygen,r.a.xyz):cross(t,[0,0,1]);side=sub(side,mul(t,dot(side,t)));if(len(side)<.01)side=cross(t,[0,1,0]);side=unit(side);if(previous&&dot(side,previous)<0)side=mul(side,-1);previous=side;sides.push(side);
         }
         const rings=[];const steps=geom.count>800?2:3,ringSize=geom.count>800?5:6;
         for(let i=0;i<seg.length-1;i++){
           const r=seg[i],next=seg[i+1],a=seg[Math.max(0,i-1)].a.xyz,b=r.a.xyz,cc=next.a.xyz,d=seg[Math.min(seg.length-1,i+2)].a.xyz;
           for(let j=0;j<=steps;j++){if(i>0&&j===0)continue;let t=j/steps,point=cat(a,b,cc,d,t),tangent=unit(sub(cat(a,b,cc,d,Math.min(1,t+.025)),cat(a,b,cc,d,Math.max(0,t-.025))));
             let side=unit(lerp(sides[i],sides[i+1],t));side=unit(sub(side,mul(tangent,dot(side,tangent))));const normal=unit(cross(tangent,side));const kind=t<.5?r.kind:next.kind;
             let width=kind==="sheet"?1.10:kind==="helix"?.92:.30,thickness=kind==="coil"?.30:.15;
             if(r.kind==="sheet"&&next.kind!=="sheet"){width=t<.55?1.35:Math.max(.18,1.35*(1-t)/.45)}
             const pts=Array.from({length:ringSize},(_,k)=>{const theta=2*Math.PI*k/ringSize;return plus(point,plus(mul(side,Math.cos(theta)*width),mul(normal,Math.sin(theta)*thickness)))});
             rings.push({pts,color:colorFor(t<.5?r:next,geom.count,opt.colour)});
           }
         }
         for(let i=1;i<rings.length;i++)for(let k=0;k<ringSize;k++){const j=(k+1)%ringSize;{const pts=[rings[i-1].pts[k],rings[i-1].pts[j],rings[i].pts[j],rings[i].pts[k]];mesh.push([pts,rings[i].color,unit(cross(sub(pts[1],pts[0]),sub(pts[2],pts[0])))])}}}
         for(const f of mesh)face(...f);
       }
       // CA hit targets and non-protein atoms, including retained metal ions.
       for(const seg of geom.segments)for(const r of seg){const p=project(r.a.xyz);hits.push({x:p[0],y:p[1],r:Math.max(3,scale*.45),a:r.a})}
       for(const a of (geom.otherAtoms||(geom.otherAtoms=rec.filter(a=>!AA.has(a.res)&&atomElement(a)!=="H"))))sphere(a,Math.max(2,Math.min(7,scale*.44)),CPK[atomElement(a)]||"#b2acbc")
     }else if(["atoms","spacefill"].includes(representation)) for(const a of rec)if(atomElement(a)!=="H")sphere(a,representation==="spacefill"?Math.max(2,scale*radius(a)):Math.max(1.4,Math.min(5,scale*.30)),CPK[atomElement(a)]||"#abb8cc");
     if(["pocket","cartoon-pocket"].includes(representation))for(const a of pocketAtoms)if(atomElement(a)!=="H")sphere(a,Math.max(2.5,Math.min(14,scale*.65)),CPK[atomElement(a)]||"#abb8cc");
   }
   if(opt.highlightLigand)flush();
   const key=v=>v.map(x=>Number(x).toFixed(3)).join("|"),byPos=geom.ligandByPos||(geom.ligandByPos=new Map(lig.map(a=>[key(a.xyz),a])));
   const factor=opt.ligandScale||1.4, style=opt.ligandStyle||"ball-stick";
   const lc=a=>opt.ligandColour==="element"?(CPK[atomElement(a)]||"#abb8cc"):(opt.ligandSolid||"#fbbf24");
   if(opt.showNative)for(const a of structure.native_ligand||[])if(atomElement(a)!=="H")sphere(a,Math.max(3,Math.min(13,scale*.63))*factor,"#f78bd4");
   if(opt.showLigand!==false){
     if(["ball-stick","sticks"].includes(style))for(const bond of structure.ligand_bonds||[]){
       const a=byPos.get(key(bond[0])),b=byPos.get(key(bond[1]));if(!a||!b)continue;
       const m=lerp(bond[0],bond[1],.5),wid=Math.max(2,Math.min(11,scale*.42))*factor;
       stroke(bond[0],m,lc(a),wid);stroke(m,bond[1],lc(b),wid)
     }
     for(const a of lig)if(atomElement(a)!=="H")sphere(a,(style==="spacefill"?Math.max(3,scale*radius(a)):style==="sticks"?Math.max(2,Math.min(8,scale*.25)):style==="atoms"?Math.max(3,Math.min(10,scale*.43)):Math.max(3.5,Math.min(13,scale*.62)))*factor,lc(a));
   }
   flush();
   if(opt.showGrid){ctx.strokeStyle=opt.gridColor||"#a78bfa";ctx.globalAlpha=.9;ctx.lineWidth=1.5;ctx.setLineDash([5,4]);for(let i=0;i<8;i++)for(let j=0;j<3;j++)if(!(i&(1<<j))){const q=v[i],r=v[i|(1<<j)];ctx.beginPath();ctx.moveTo(q[0],q[1]);ctx.lineTo(r[0],r[1]);ctx.stroke()}ctx.setLineDash([]);ctx.globalAlpha=1}
   if(opt.showHBonds&&!opt.preview){for(const b of structure.hydrogen_bonds?.bonds||[]){const a=project(b.donor.xyz),z=project(b.acceptor.xyz);ctx.strokeStyle=lightBg?"#007d87":"#67e8f9";ctx.lineWidth=2.5;ctx.setLineDash([5,4]);ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(z[0],z[1]);ctx.stroke();ctx.setLineDash([]);const x=(a[0]+z[0])/2,y=(a[1]+z[1])/2;ctx.font="bold 12px system-ui";const label=b.id+" · "+b.DA_A.toFixed(2)+" Å";ctx.strokeStyle=bg;ctx.lineWidth=4;ctx.strokeText(label,x+4,y-5);ctx.fillStyle=ink;ctx.fillText(label,x+4,y-5)}}
   for(const [j,col,label] of [[0,"#f87171","X"],[1,"#34d399","Y"],[2,"#60a5fa","Z"]]){const target=[0,0,0];target[j]=1;let [x,y]=rotated(target);ctx.strokeStyle=col;ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(46,49);ctx.lineTo(46+x*26,49-y*26);ctx.stroke();ctx.fillStyle=col;ctx.font="12px system-ui";ctx.fillText(label,46+x*32,49-y*32)}
   if(opt.showProtein&&opt.colour==="chain"){ctx.font="11px system-ui";let x=14,y=79;for(let i=0;i<Math.min(geom.chains.length,8);i++){ctx.fillStyle=PALETTE[i%PALETTE.length];ctx.fillRect(x,y-8,8,8);ctx.fillStyle=ink;ctx.fillText("Chain "+(geom.chains[i]||"—"),x+13,y);y+=15}}
   return hits;
 }
 return {render,build};
})();
