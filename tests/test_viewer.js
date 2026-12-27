/* Offline rendering smoke test: all supported choices, including grid, ligand,
   native overlay and H-bond labels. Not a browser visual or speed benchmark. */
const assert=require("node:assert/strict");
const fs=require("node:fs");
const vm=require("node:vm");
const context={window:{}};
vm.createContext(context);
vm.runInContext(fs.readFileSync(require("node:path").join(__dirname,"../static/cartoon.js"),"utf8"),context);
const a=(atom,res,resnum,xyz,element)=>({atom,res,resnum:String(resnum),xyz,element,chain:"A"});
const receptor=[];
for(let i=0;i<31;i++){const x=i*3.4,y=Math.sin(i)*.8;receptor.push(a("CA","ALA",i,[x,y,0],"C"),a("O","ALA",i,[x,y+1,0],"OA"));}
const ligand=[a("C1","LIG",1,[30,0,2],"C"),a("O1","LIG",1,[31,1,2],"OA")];
const structure={receptor,ligand,ligand_bonds:[[ligand[0].xyz,ligand[1].xyz]],native_ligand:[a("N1","NAT",1,[32,2,3],"N")],pose:{center:[30,0,0],size:[22,22,22]},pose_contacts:[{chain:"A",residue:"ALA",residue_number:"9"}],secondary_structure:[{chain:"A",start:1,end:10,kind:"helix"}],hydrogen_bonds:{bonds:[{id:1,DA_A:3.1,donor:receptor[19],acceptor:ligand[1]}]}};
let circles=0,lines=0,labels=0;
const noop=()=>{};
const ctx={fillRect:noop,createRadialGradient:()=>({addColorStop:noop}),beginPath:noop,moveTo:noop,lineTo:()=>lines++,closePath:noop,fill:noop,stroke:noop,arc:()=>circles++,setLineDash:noop,fillText:()=>labels++,strokeText:noop,save:noop,restore:noop};
for(const representation of ["cartoon","trace","atoms","spacefill","pocket","cartoon-pocket","ligand-only"]){
 for(const preview of [false,true]){
 const hits=context.window.DockCartoon.render(ctx,{width:1000,height:560},structure,{representation,preview,rx:.2,ry:.3,zoom:1,focus:true,showProtein:true,showGrid:true,showLigand:true,highlightLigand:true,ligandColour:"element",ligandStyle:"ball-stick",ligandScale:1.4,gridOpacity:25,background:"#ffffff",showNative:true,showHBonds:true,colour:"chain"});
 assert.ok(hits.length>=2,representation);
 }
}
assert.ok(circles>0&&lines>0&&labels>0);
assert.ok(structure._cartoon.segments[0].meshes.chain.length>0);
console.log("Viewer mock: seven representations × full/preview passed.");
