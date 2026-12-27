"use strict";
// Publication-friendly canvas charts. All values derive from the native DLG parser.
function plotNative(canvas,rows,xKey,yKey,xLabel,yLabel,kind){
 const ctx=canvas.getContext("2d"), w=canvas.width,h=canvas.height;
 ctx.fillStyle="#ffffff";ctx.fillRect(0,0,w,h);ctx.fillStyle="#17243a";ctx.font="26px system-ui";
 if(!rows.length){ctx.fillText("No verified data recovered",60,70);return}
 const values=rows.map(r=>Number(r[yKey])),lo=Math.min(0,...values),hi=Math.max(0,...values);
 const top=45,bottom=h-95,left=120,right=w-38,span=hi-lo||1;
 const y=v=>bottom-(v-lo)/span*(bottom-top),step=(right-left)/rows.length;
 ctx.font="22px system-ui";ctx.textAlign="right";
 for(let i=0;i<=5;i++){const n=lo+span*i/5,yy=y(n);ctx.strokeStyle="#e1e6ec";ctx.lineWidth=1.5;ctx.beginPath();ctx.moveTo(left,yy);ctx.lineTo(right,yy);ctx.stroke();ctx.fillStyle="#40556b";ctx.fillText(Number(n.toFixed(2)).toString(),left-15,yy+7)}
 ctx.strokeStyle="#445568";ctx.lineWidth=2;ctx.beginPath();ctx.moveTo(left,top);ctx.lineTo(left,bottom);ctx.lineTo(right,bottom);ctx.stroke();
 const zero=y(0);ctx.strokeStyle="#9ca8b4";ctx.beginPath();ctx.moveTo(left,zero);ctx.lineTo(right,zero);ctx.stroke();
 for(let i=0;i<rows.length;i++){const xx=left+(i+.5)*step,yy=y(values[i]);ctx.fillStyle=kind==="bar"?"#087e83":"#225aaf";
  if(kind==="bar")ctx.fillRect(xx-step*.30,Math.min(yy,zero),step*.60,Math.max(2,Math.abs(zero-yy)));
  else{ctx.beginPath();ctx.arc(xx,yy,Math.min(7,step*.28),0,Math.PI*2);ctx.fill()}
  if(rows.length<=18||i%Math.ceil(rows.length/12)===0){ctx.textAlign="center";ctx.font="19px system-ui";ctx.fillStyle="#34465a";ctx.fillText(String(rows[i][xKey]),xx,bottom+30)}
 }
 ctx.textAlign="center";ctx.font="24px system-ui";ctx.fillStyle="#17243a";ctx.fillText(xLabel,(left+right)/2,h-28);
 ctx.save();ctx.translate(30,(top+bottom)/2);ctx.rotate(-Math.PI/2);ctx.fillText(yLabel,0,0);ctx.restore();
}
function saveNativeChart(id,name){const cv=document.getElementById(id);cv.toBlob(blob=>{if(blob)saveScientificBlob(blob,name)},"image/png")}
function saveScientificBlob(blob,name){const u=URL.createObjectURL(blob),a=document.createElement("a");a.href=u;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(u),1000)}
let nativeToken=0,nativeData=null;
function scienceTable(headers,rows){return '<table><thead><tr>'+headers.map(h=>'<th>'+esc(h)+'</th>').join("")+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(v=>'<td>'+esc(v??"—")+'</td>').join("")+'</tr>').join("")+'</tbody></table>'}
function renderScience(project,engine){
 const s=project.results,q=s.structure_quality,validation=s.reference_validation,plip=s.engines[engine].plip;
 const raw=q?.input_structure,clean=q?.cleaned_structure;
 $("qualityContent").innerHTML='<h3>Preparation quality</h3>'+(q?scienceTable(["Diagnostic","Input","Cleaned"],[
 ["Standard residues with missing heavy atoms",raw?.standard_residues_with_missing_heavy_atoms?.length,clean?.standard_residues_with_missing_heavy_atoms?.length],
 ["Alternate-location atom records",raw?.alternate_location_records,clean?.alternate_location_records],
 ["Residue numbering jumps",raw?.numbering_jumps?.length,clean?.numbering_jumps?.length],
 ["Metal groups",raw?.metal_groups?.length,clean?.metal_groups?.length],
 ["Protected cofactors",raw?.protected_cofactors?.length,clean?.protected_cofactors?.length]
 ])+'<p class="fine">'+esc(q.warnings.join(" "))+'</p><a class="secondary" href="/api/projects/'+project.id+'/files/prepared/structure_quality.json">Download full diagnostics</a>':'<p class="fine">Preparation diagnostics available for new v0.3 calculations.</p>');
 const ref=validation?.engines?.[engine],vrows=ref?.rank1;
 $("referenceContent").innerHTML='<h3>Native reference redocking</h3>'+(validation?'<p><strong>'+esc(ref?.status||validation.status)+'</strong></p>'+(ref?.status==="evaluated"?scienceTable(["Rank-1 RMSD (Å)","Closest sampled RMSD (Å)","Rank-1 within 2 Å"],[[vrows?.reference_rmsd_A,ref.closest_sampled?.reference_rmsd_A,ref.rank1_within_2A==null?"Not measured":ref.rank1_within_2A?"Yes":"No"]])+'<p class="fine">'+esc(vrows?.method)+'</p>':'<p class="fine">'+esc(ref?.error||validation.reason||"No result for this engine.")+'</p>')+'<p class="fine">'+esc(validation.warnings?.join(" "))+'</p><a class="secondary" href="/api/projects/'+project.id+'/files/validation/reference_validation.json">Reference report JSON</a>':'<p class="fine">No reference control was recorded for this earlier calculation.</p>');
 $("plipContent").innerHTML='<h3>Independent interaction profiling</h3>'+(plip?.status==="evaluated"?scienceTable(["PLIP interaction type","Count"],Object.entries(plip.counts).map(([k,v])=>[k.replaceAll("_"," "),v]))+(plip.interactions?.length?'<div class="scrolltable">'+scienceTable(["Interaction","Residue","Chain","D–A / distance (Å)","Angle (°)"],plip.interactions.map(x=>[x.type.replaceAll("_"," "),[x.restype,x.resnr].filter(Boolean).join(" "),x.reschain,x["dist_d-a"]??x.dist??x.centdist,x.don_angle??x.angle]))+'</div>':"")+'<p class="fine">'+esc(plip.scope)+'</p><a class="secondary" href="/api/projects/'+project.id+'/files/results/'+engine+'/plip/plip_summary.json">PLIP report JSON</a>':'<p class="fine">'+esc(plip?.reason||"Optional local PLIP was not run. Geometric H-bond analysis remains available.")+'</p>');
}
async function loadNativeAttempt(p){
 const token=++nativeToken;nativeData=null;$("nativePanel").hidden=selectedEngine!=="ad4";
 if(selectedEngine!=="ad4")return;
 for(const id of ["nativeDlg","nativeGlg","nativeZip","nativeBestZip"])$(id).hidden=true;
 for(const id of ["nativeCSV","clusterChartSave","energyChartSave"])$(id).disabled=true;
 for(const id of ["nativeMetrics","nativeWarnings","nativeFiles","nativeClusters","nativeRuns"])$(id).innerHTML="";
 $("nativeStatus").textContent="Loading";$("nativeAttempt").textContent="Reading exact native output…";
 plotNative($("clusterChart"),[],"cluster","population","","","bar");plotNative($("energyChart"),[],"run","score","","","point");
 try{
  const path="/projects/"+current+"/native-ad4", query="?pose="+encodeURIComponent(p.file),r=await api(path+query);
  if(token!==nativeToken)return;nativeData=r;
  $("nativeAttempt").textContent=r.attempt;$("nativeStatus").textContent=r.status==="verified_complete"?"Integrity verified":"Review required";
  $("nativeMetrics").innerHTML=[["Requested runs",r.requested_runs],["Recovered runs",r.recovered_runs],["Clustered runs",r.cluster_population],["Clusters",r.cluster_count]].map(([k,v])=>'<div><small>'+esc(k)+'</small><strong>'+esc(v??"—")+'</strong></div>').join("");
  $("nativeWarnings").textContent=(r.warnings.length?r.warnings.join(" "):"All required native files, run/cluster counts and completion markers verified. ")+r.scope+" Native DPF: outlev "+(r.outlev??"unknown")+", write_all "+(r.write_all?"enabled":"not enabled")+", GA evaluations "+(r.parameters?.ga_num_evals??"unknown")+", RMS tolerance "+(r.parameters?.rmstol??"unknown")+" Å.";
  const base="/api/projects/"+current+"/files/"+r.attempt.split("/").map(encodeURIComponent).join("/")+"/";
  $("nativeDlg").href=base+"ligand.dlg";$("nativeDlg").hidden=false;
  if(!r.missing.includes("receptor.glg")){$("nativeGlg").href=base+"receptor.glg";$("nativeGlg").hidden=false}
  $("nativeZip").href="/api"+path+"/archive"+query;$("nativeZip").hidden=false;
  $("nativeBestZip").href="/api"+path+"/archive";$("nativeBestZip").hidden=false;
  $("nativeFiles").innerHTML=r.files.map(f=>'<a class="native-file" href="'+base+encodeURIComponent(f.name)+'">'+esc(f.name)+' <small>'+fileSize(f.bytes)+'</small></a>').join("");
  $("nativeClusters").innerHTML=r.clusters.length?scienceTable(["Cluster","Population","Lowest energy","Mean energy","Best run"],r.clusters.map(c=>[c.cluster,c.population,c.lowest_energy,c.mean_energy,c.best_run])):"No native cluster table recovered.";
  $("nativeRuns").innerHTML=r.runs.length?scienceTable(["Run","Cluster","ΔG","Ki (native)","Intermolecular","vdW/H-bond/desolv.","Electrostatic","Internal","Torsional","Unbound","Cluster RMSD","Reference RMSD","Run seeds"],r.runs.map(x=>[x.run,x.cluster,x.score,x.ki_reported,x.intermolecular,x.vdw_hbond_desolv,x.electrostatic,x.internal,x.torsional,x.unbound,x.cluster_rmsd,x.reference_rmsd,x.run_seed?.join(" / ")])):"No native run records recovered.";
  plotNative($("clusterChart"),r.clusters,"cluster","population","Cluster","Run population","bar");plotNative($("energyChart"),r.runs,"run","score","GA run","Binding score (kcal/mol)","point");
  $("clusterChartSave").disabled=!r.clusters.length;$("energyChartSave").disabled=!r.runs.length;$("nativeCSV").disabled=!r.runs.length;
 }catch(e){if(token===nativeToken){$("nativeStatus").textContent="Unavailable";$("nativeWarnings").textContent=e.message}}
}
function initScientificControls(){
 $("clusterChartSave").onclick=()=>saveNativeChart("clusterChart","AD4-cluster-population.png");
 $("energyChartSave").onclick=()=>saveNativeChart("energyChart","AD4-native-run-energies.png");
 $("nativeCSV").onclick=()=>{if(!nativeData)return;const keys=[...new Set(nativeData.runs.flatMap(Object.keys))],quote=v=>'"'+String(Array.isArray(v)?v.join(" / "):v??"").replaceAll('"','""')+'"';const csv=[keys,...nativeData.runs.map(r=>keys.map(k=>r[k]))].map(r=>r.map(quote).join(",")).join("\n");saveScientificBlob(new Blob([csv],{type:"text/csv"}),"AD4-native-runs.csv")};
}
