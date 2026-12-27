const percent=x=>x.toFixed(1)+"%";
const symbols=["#296d8c","#8fb5c6","#7561a5","#d66319","#b8b8b8"];
const svgNS="http://www.w3.org/2000/svg";
function svgNode(parent,tag,attrs,text){
 const node=document.createElementNS(svgNS,tag);
 for(const [k,v] of Object.entries(attrs))node.setAttribute(k,v);
 if(text!==undefined)node.textContent=text;
 parent.append(node);
 return node;
}
function symbol(parent,index,x,y,size){
 const shape=index===1?"rect":index===2||index===3?"path":"circle";
 const attrs=index===1?{x:x-size,y:y-size,width:2*size,height:2*size}:
   index===2?{d:"M"+x+" "+(y-1.4*size)+"l"+(size*1.3)+" "+size*2.3+"h"+(-2.6*size)+"Z"}:
   index===3?{d:"M"+x+" "+(y-size*1.5)+" l"+(1.5*size)+" "+size*1.5+" l"+(-size*1.5)+" "+size*1.5+" l"+(-size*1.5)+" "+(-1.5*size)+" Z"}:
   {cx:x,cy:y,r:index===4?size*.44:size};
 return svgNode(parent,shape,{...attrs,fill:symbols[index],stroke:"white","stroke-width":.65});
}
function scatter(rows,groups,plural,depth,target=$("figure"),domain=rows){
 const small=target!==$("figure")||matchMedia("(max-width: 650px)").matches;
 const width=small?430:960,height=(small?538:686)-(5-groups.length)*26;
 const left=small?67:91,right=width-24,top=18,bottom=small?300:436;
 const svg=document.createElementNS(svgNS,"svg");
 svg.setAttribute("viewBox","0 0 "+width+" "+height);
 svg.setAttribute("width",width);svg.setAttribute("height",height);
 svg.setAttribute("font-family","Arial, sans-serif");svg.setAttribute("fill","#15191c");
 svg.setAttribute("role","img");svg.setAttribute("aria-label","Relative abundance and variation by sequence");
 svgNode(svg,"rect",{width,height,fill:"white"});
 const label=(x,y,text,size=small?13:17,anchor="middle")=>svgNode(svg,"text",{x,y,"font-size":size,"text-anchor":anchor},text);
 const points=rows.filter(r=>r.cv>0);
 const main=target===$("figure");
 if(main)$("saveFigure").disabled=!points.length;
 if(!points.length){
   target.replaceChildren(el("p","No sequences have a positive SD on the logarithmic scale."));
   return;
 }
 const axis=(field,start,end,vertical)=>{
   let lo=Infinity,hi=-Infinity;
   for(const r of domain){
     if(r[field]<=0)continue;
     const a=Math.log10(r[field]);lo=Math.min(lo,a);hi=Math.max(hi,a);
   }
   const margin=Math.max((hi-lo)*.05,.08,(.55-hi+lo)/2);
   lo-=margin;hi+=margin;
   const pos=v=>start+(end-start)*(Math.log10(v)-lo)/(hi-lo);
   const span=hi-lo;
   const ticks=span<1?[1,1.5,2,3,4,6,8]:span<2.8||vertical&&span<4?[1,3]:[1];
   const stride=Math.ceil(span/(small?5:8));
   for(let i=Math.floor(lo);i<=Math.ceil(hi);i++){
     if(i%stride)continue;
     for(const multiple of ticks){
       const n=vertical && i===1 && multiple===3 && span>=1?25:multiple*10**i;
       if(Math.log10(n)<lo||Math.log10(n)>hi)continue;
       const v=pos(n),t=String(+n.toPrecision(5));
       if(vertical){
         svgNode(svg,"path",{d:"M"+left+" "+v+"h-6",stroke:"#222"});
         label(left-10,v+5,t,small?12:16,"end");
       }else{
         svgNode(svg,"path",{d:"M"+v+" "+bottom+"v6",stroke:"#222"});
         label(v,bottom+(small?21:26),t);
       }
     }
   }
   pos.min=10**lo;pos.max=10**hi;return pos;
 };
 svgNode(svg,"path",{d:"M"+left+" "+top+"V"+bottom+"H"+right,stroke:"#222",fill:"none","stroke-width":1.2});
 const x=axis("mean",left,right,false),y=axis("cv",bottom,top,true);
 const line=[];
 for(let k=0;k<=240;k++){
   const m=x.min*(x.max/x.min)**(k/240);
   const cv=100*Math.sqrt((100-m)/(m*depth));
   if(cv>=y.min&&cv<=y.max)line.push(x(m)+","+y(cv));
 }
 const stroke={stroke:"#524a44","stroke-width":1.65,"stroke-dasharray":"6 4",fill:"none"};
 svgNode(svg,"polyline",{...stroke,points:line.join(" "),"data-sampling":depth});
 const xLabel="Mean estimated relative abundance (%)";
 const yLabel="SD, as % of the mean";
 if(small){
   label((left+right)/2,bottom+48,xLabel,15);
 }else label((left+right)/2,bottom+56,xLabel,21);
 label(-(top+bottom)/2,small?15:24,yLabel,small?14:21).setAttribute("transform","rotate(-90)");
 for(const row of points.slice().reverse()){
   const dot=symbol(svg,main?row.group:[3,4][row.group],x(row.mean),y(row.cv),small?4:5.7);
   dot.dataset.sequence=row.id;
   if(main&&row.group===4)dot.setAttribute("stroke","none");
   else if(main&&row.missing){dot.setAttribute("stroke","#222");dot.setAttribute("stroke-width",1.2)}
   svgNode(dot,"title",{},sequenceLabel(row.id)+" · Mean "+precise(row.mean)+" · SD / mean "+precise(row.cv)+" · Sampling SD / mean "+precise(row.error*100/row.mean));
 }
 groups.forEach(([name,desc],i)=>{
   const yy=bottom+(small?75:88)+i*26;
   symbol(svg,main?i:[3,4][i],left,yy,small?5:6);
   const node=label(left+16,yy+5,name+" · "+desc,small?13:17,"start");
   if((name+desc).length>48 && small){
     node.setAttribute("textLength",right-left-24);node.setAttribute("lengthAdjust","spacingAndGlyphs");
   }
 });
 const yy=bottom+(small?75:88)+groups.length*26;
 svgNode(svg,"path",{...stroke,d:"M"+(left-10)+" "+yy+"h20"});
 label(left+16,yy+5,"Read-sampling error · "+depthText(depth)+" assigned reads",small?13:17,"start");
 target.replaceChildren(svg);
 if(!main)return;
 $("saveFigure").onclick=()=>{
   const a=el("a");a.download="probe-variation.svg";
   a.href=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)],{type:"image/svg+xml"}));
   a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1000);
 };
}
// Equality at a cutoff can differ by a few floating-point units after normalization.
const below=(x,y)=>y-x>8*Number.EPSILON*Math.max(x,y);
const precise=x=>x===0?"0%":Number(x.toPrecision(3))+"%";
function consistency(data,sample,plural,scope){
 const controls=["meanCut","lowCut","highCut"].map($);
 const [mean,low,high]=controls.map(n=>n.valueAsNumber);
 const ok=controls.every(n=>n.validity.valid)&&low<high;
 $("cutWarning").hidden=ok;
 const comparison=sample?data.comparisons[sample]:data.average;
 for(const id of ["results","dependent","settingsEffect","groupsTable","groupCaption","variationSection","resultsSummary"])$(id).hidden=!ok||!comparison;
 $("paragraph").textContent=comparison?"":"No comparison with assigned reads in every finished run.";
 if(!ok||!comparison)return;
 const noun=plural.slice(0,-1),dependent=nice(noun)+"-dependent";
 const groups=[["Consistent","SD up to "+low+"% of the mean"],["Moderate","SD above "+low+"% through "+high+"% of the mean"],
   ["Smaller than read-sampling error","SD above "+high+"%, up to sampling SD"],
   [dependent,"SD above "+high+"% and above sampling SD"],["Low abundance","Mean below "+mean+"%"]];
 const values=sample?data.samples[sample].map(([id,,v,sources])=>[id,v[0],v[1],v[5],sources,null]):comparison.rows;
 const rows=values.map(([id,m,sd,means,sources,sampleSD])=>{
   const error=sources[0],cv=100*sd/m;
   const group=below(100*m,mean)?4:!below(low,cv)?0:!below(high,cv)?1:!below(error,sd)?2:3;
   const missing=typeof comparison.causes[id]==="string";
   const between=sd?Math.min(100,100*(sources[1]/sd)**2):null;
   return {id,missing,between,mean:m*100,sd:100*sd,means,cv,group,error:100*error,sources,sampleSD}
 }).sort((a,b)=>b.mean-a.mean||a.id.localeCompare(b.id));
 const bins=groups.map((_,i)=>rows.filter(r=>r.group===i));
 const shares=bins.map(bin=>bin.reduce((n,r)=>n+r.mean,0));
 $("consistencyTitle").textContent="Consistency across "+plural;
 const count=(n,word)=>n+(n===1?" sequence was ":" sequences were ")+word;
 const naming=([workflow,key])=>workflow+" "+settingName(key).replace(/^[A-Z](?=[a-z])/,x=>x.toLowerCase());
 const top=comparison.changes.map((value,i)=>[value,naming(data.settings[i])]).sort((a,b)=>b[0]-a[0]).slice(0,3);
 const settingSummary=top.length?"Largest matched changes in relative abundance were "+top.map(([v,k])=>k+" ("+precise(v)+")").join(", ")+".":data.sizes.every(n=>n===1)?"No settings were varied.":"No settings had matched comparisons.";
 $("paragraph").replaceChildren(
   el("p",count(bins[0].length,"consistent across "+plural)+" ("+percent(shares[0])+" of reads)."),
   el("p",count(bins[3].length,dependent.toLowerCase())+" ("+percent(shares[3])+" of reads)."),
   el("p",settingSummary),
   el("p",count(bins[2].length,"below read-sampling error above the "+high+"% SD cutoff")+" ("+percent(shares[2])+" of reads).")
 );
 $("summaryScope").textContent=scope;
 data.priority=new Set(bins[3].map(r=>r.id));
 table($("groupsTable"),["Group","Definition","Sequences","Share of reads"],groups.map(([name,def],i)=>{
   const cell=el("span");symbol(svgNode(cell,"svg",{width:21,height:20,"aria-hidden":true}),i,10,10,5.5);cell.append(name);
   return [cell,def,bins[i].length,percent(shares[i])];
 }));
 $("groupCaption").textContent=rows.length+" sequences. Each row is one group. The mean cutoff of "+mean+"% applies first. Shares use assigned reads. Smaller than read-sampling error. These differences are still caused by the pipeline. They are small compared with the uncertainty from sequencing depth. "+scope;
 variation(rows,groups,data,comparison,plural,scope,mean);
 const zeros=rows.filter(r=>!r.cv).length;
 $("legend").textContent="Each point is one sequence. SD is the variation between "+plural+", not measurement error. Both axes use log scales. The x-axis shows mean abundance and the y-axis shows SD relative to it. The line uses harmonic mean depth. Groups use each sample’s own depth. At or above the mean cutoff, a dark outline marks sequences undetected in at least one "+noun+". "+scope+(zeros?" Sequences with zero SD appear only in the tables ("+zeros+").":"");

 function cause(r){
   const code=Object.hasOwn(comparison.causes,r.id)?comparison.causes[r.id]:null;
   const why=typeof code==="number"?"changed by "+naming(data.settings[code]):code||"not determined";
   return (r.between>50?"mostly workflow · ":"")+why;
 }
 $("dependentTitle").textContent=dependent+" sequences";
 const toggle=$("showDependent");
 function show(all){
   const shown=all?bins[3]:bins[3].slice(0,20);
   if(shown.length)table($("dependentTable"),["Sequence",...data.workflows,"Mean ± SD","Sampling SD","% between workflows","Cause"],
     shown.map(r=>[r.id+(r.missing?" *":""),...r.means.map(x=>precise(100*x)),precise(r.mean)+" ± "+precise(r.sd),precise(r.error),r.between==null?"—":percent(r.between),cause(r)]));
   else $("dependentTable").replaceChildren();
   toggle.hidden=bins[3].length<=20;
   toggle.textContent=all?"Show first 20":"Show all "+bins[3].length;
   toggle.setAttribute("aria-expanded",String(all));toggle.onclick=()=>show(!all);
 }
 show(false);
 $("dependentNote").textContent=bins[3].length?"Each row is one "+dependent.toLowerCase()+" sequence, ordered by mean estimated relative abundance. Abundances use assigned reads. % between workflows is the share of variance across pipelines. * Undetected in at least one "+noun+". "+scope:"No sequences meet both cutoffs.";
 $("settingsEffect").hidden=!data.settings.length;
 if(data.settings.length){
   table($("settingRows"),["Setting","Options compared","Mean change in relative abundance"],data.settings.map((setting,i)=>[naming(setting),setting[2].join(", "),precise(comparison.changes[i])]));
   $("settingNote").textContent="Each row compares pairs differing only in the named setting. Change is half the sum of absolute differences in relative abundance, averaged over matched pairs. "+scope;
 }
}
const sampleLabels=new Map(Object.entries(p.sample_labels||{}));
const sampleName=id=>sampleLabels.has(id)?sampleLabels.get(id)+" ("+id+")":id;
const per100=v=>v==null?"Unavailable":v>0&&v<0.05?"<0.1":String(Number(v.toFixed(1)));
function pairTable(pairs){
 const pageSize=50,query=$("pairQuery");
 let page=0, matches=pairs;
 function show(){
   const start=page*pageSize;
   const rows=matches.slice(start,start+pageSize).map(([a,b,x])=>[sampleName(a),sampleName(b),per100(x)]);
   table($("pairList"),["Sample","Compared with","Difference per 100"],rows);
   $("pairCount").textContent=rows.length?(start+1)+"–"+(start+rows.length)+" of "+matches.length:"No matching pairs";
   $("pairBack").disabled=page===0;
   $("pairNext").disabled=start+rows.length>=matches.length;
 }
 query.value="";
 query.oninput=()=>{
   const term=query.value.toLowerCase().trim();
   matches=term?pairs.filter(([a,b])=>[a,b].some(id=>sampleName(id).toLowerCase().includes(term))):pairs;
   page=0;show();
 };
 $("pairBack").onclick=()=>{page--;show()};
 $("pairNext").onclick=()=>{page++;show()};
 show();
}
function heatmap(ids,pairs){
 const distances=new Map(ids.map(id=>[id,new Map()]));
 for(const [a,b,x] of pairs){
   distances.get(a).set(b,x);
   distances.get(b).set(a,x);
 }
 const grid=$("pairGrid"),matrix=el("table"),header=matrix.createTHead().insertRow();
 grid.classList.toggle("dense",ids.length>6||ids.some(id=>sampleName(id).length>15));
 header.append(el("th","Sample"));
 for(const id of ids){
   const th=el("th",sampleName(id));th.scope="col";header.append(th);
 }
 const body=matrix.createTBody();
 for(const id of ids){
   const row=body.insertRow(),th=el("th",sampleName(id));th.scope="row";row.append(th);
   for(const other of ids){
     const x=distances.get(id).get(other),cell=row.insertCell();
     cell.textContent=id===other?"—":x==null?"N/A":per100(x);
     cell.title=sampleName(id)+" and "+sampleName(other)+" · "+(id===other?"Same sample":per100(x));
     if(x==null)continue;
     cell.style.backgroundColor=matrixColor(x/100);
     cell.style.color=x>=71.5?"white":"black";
   }
 }
 grid.replaceChildren(matrix);
}
function amount(x,metric){
 const value=metric===2?100*x:x;
 if(metric===2&&value>0&&value<.05)return "<0.1%";
 return value.toLocaleString("en-US",{minimumFractionDigits:1,maximumFractionDigits:1})+(metric===2?"%":"");
}
function meanSD(row,metric){
 const [mean,sd]=row[metric];
 return amount(mean,metric)+" ± "+amount(sd,metric);
}
function sequencePlot(rows,metric,workflows,sample){
 const plot=$("sequencePlot"),key=$("markerKey"),lineColor=["#0072B2","#D55E00","#009E73","#A84B82","#484C80","#814403"];
 plot.replaceChildren();
 key.replaceChildren(el("span","┃ Mean   ├─┤ ± 1 SD"));
 workflows.forEach((name,i)=>{
   const item=el("span",name),dot=el("i");
   dot.dataset.shape=i%lineColor.length;dot.style.background=lineColor[i%lineColor.length];item.prepend(dot);key.append(item);
 });
 $("sequenceTitle").textContent="Most abundant sequences · "+rows.length;
 const data=rows.map(row=>row[metric]);
 const low=Math.min(0,...data.map(([mean,sd])=>mean-sd));
 const top=Math.max(...data.map(([mean,sd,,,,means])=>Math.max(mean+sd,...means)))||1;
 const scale=10**Math.floor(Math.log10(top/4));
 const step=Math.ceil(top/4/scale)*scale,high=4*step;
 const grid=[0,1,2,3,4].map(i=>100*(i*step-low)/(high-low)+"%");
 const position=x=>100*(x-low)/(high-low)+"%";
 function line(name,value){
   const row=el("div"),track=el("div"),label=el("span",name);
   row.className="seqLine";track.className="seqTrack";label.title=name;
   row.append(label,track,el("span",value));plot.append(row);
   return track;
 }
 const axis=line("Sequence","Mean ± SD");
 axis.parentNode.classList.add("seqAxis");
 for(let i=0;i<=4;i++){
   const tick=el("span",amount(i*step,metric));tick.style.left=grid[i];axis.append(tick);
 }
 for(const row of rows){
   const [mean,sd,,,,means]=row[metric],track=line(sequenceLabel(row[0]),meanSD(row,metric));
   if(row[0].length>32){
     const label=track.previousElementSibling;
     label.textContent=(rows.indexOf(row)+1)+". "+row[0].slice(0,8)+"…"+row[0].slice(-6);
   }
   track.title=sample+" · "+sequenceLabel(row[0])+" · "+meanSD(row,metric);

   const bar=el("span"),center=el("span");
   bar.className="sdBar";bar.style.left=position(mean-sd);bar.style.width=200*sd/(high-low)+"%";
   center.className="seqMean";center.style.left=position(mean);track.append(bar,center);
   means.forEach((x,i)=>{
     const dot=el("span");dot.className="workflowMean";
     dot.dataset.shape=i%lineColor.length;dot.style.background=lineColor[i%lineColor.length];dot.style.left=position(x);
     dot.style.top=50+(i-(means.length-1)/2)*Math.min(28,72/means.length)+"%";
     dot.title=sample+" · "+sequenceLabel(row[0])+" · "+workflows[i]+" · "+amount(x,metric);
     track.append(dot);
   });
 }
}
function sequenceSection(d,views,refresh,plural){
 const sets=[p.sequences?.[d],p.merged_sequences?.[d]];
 $("matrix").hidden=$("sequences").hidden=!sets[0];
 if(!sets[0])return;
 const select=$("sequenceSample"),metric=$("sequenceMetric"),resolution=$("sequenceView");
 const search=$("sequenceQuery"),sort=$("sequenceSort"),previous=select.value;
 const ids=Object.keys(sets[0].samples);
 select.replaceChildren(...ids.map(id=>new Option(sampleName(id),id)));
 if(ids.includes(previous))select.value=previous;
 resolution.replaceChildren(...views.map((v,i)=>new Option(v.name,i)));
 $("matrixResolution").hidden=$("sequenceResolution").hidden=!sets[1];
 resolution.selectedIndex=sets[1]?$("sampleView").selectedIndex:0;
 if(select.dataset.study!==d){
   search.value=$("matrixSearch").value="";select.dataset.study=d;
 }
 let selected=null;
 const matrix=matrixSection(sets,(id,feature,info)=>{
   select.value=id;search.value="";selected=feature;
   show();
   const note=$("cellSelection");
   note.textContent=info.replaceAll("\n"," · ");note.hidden=false;
   note.scrollIntoView({block:"center"});
 });
 function show(){
   const data=sets[resolution.selectedIndex]||sets[0],s=select.value,m=Number(metric.value);
   const rows=[...data.samples[s]].sort((a,b)=>b[2][0]-a[2][0]);
   const total=matrix.indexes[resolution.selectedIndex].size;
   const name=sampleName(s),[mean,sd]=p.sample_depths[d][s];
   $("cellSelection").hidden=true;
   $("sequenceDepth").textContent=name+" · Sampling depth "+depthText(mean)+" ± "+depthText(sd)+" assigned reads (mean ± SD).";
   sequencePlot(rows.slice(0,15),m,data.workflows,name);
   $("sequenceCaption").textContent="Each row shows one sequence in "+name+". The horizontal axis shows "+(m===2?"estimated relative abundance (%)":"sampled counts")+". Markers show workflow means for "+data.workflows.join(", ")+". Bars show one SD on either side of the mean across "+plural+".";
   $("matrixMissing").textContent="Gray means no "+plural.slice(0,-1)+" reported the sequence in that sample.";
   function list(){
     const term=search.value.trim().toLowerCase();
     const entries=rows.filter(row=>sequenceLabel(row[0]).toLowerCase().includes(term));
     if(sort.value==="sd")entries.sort((a,b)=>b[m][1]-a[m][1]);
     $("sequenceHelp").textContent=(total-rows.length)+" of "+total+" sequences hidden because no "+plural.slice(0,-1)+" found them in this sample. "+(term?entries.length+" matches. ":"")+"SD / mean and variance shares use "+(m===2?"relative abundance":"counts")+". A dash means zero variance.";
     const container=$("sequenceRows");
     table(container,["Sequence","Count, mean ± SD","Relative abundance, mean ± SD","SD / mean","% from workflow","% from settings","Found by"],entries.map(row=>{
       const [,,ratio,between,within,means]=row[m];
       const missing=data.workflows.filter((w,i)=>means[i]===0);
       const found=el("span",(means.length-missing.length)+" of "+means.length+(means.length===1?" workflow":" workflows"));
       if(missing.length)found.append(el("small","Not found by "+missing.join(", ")+". The mean hides this split."));
       return [row[0],meanSD(row,1),meanSD(row,2),ratioText(ratio),shareText(between),shareText(within),found];
     }));
     const index=entries.findIndex(r=>r[0]===selected);
     container.scrollTop=container.scrollLeft=0;
     if(index>=0){
       const tr=container.querySelector("tbody").rows[index];tr.classList.add("selected");
       container.scrollTop=tr.offsetTop-container.querySelector("thead").offsetHeight;
     }
   }
   sort.onchange=list;search.oninput=list;list();
 }
 const updateSamples=$("sampleView").onchange;
 function sync(){
   selected=null;
   $("sampleView").selectedIndex=resolution.selectedIndex;
   $("matrixView").value=String(resolution.selectedIndex);
   $("matrixMetric").value=metric.value;
   $("resolution").selectedIndex=resolution.selectedIndex;
   updateSamples();refresh();if($("matrixSort").value!=="dependent")matrix.draw();show();
 }
 select.onchange=()=>{selected=null;show()};
 metric.onchange=resolution.onchange=sync;
 $("matrixMetric").onchange=()=>{metric.value=$("matrixMetric").value;sync()};
 $("matrixView").onchange=$("sampleView").onchange=event=>{
   resolution.selectedIndex=event.target.selectedIndex;sync();
 };
 sync();
}
function sampleSection(d,views){
 const depths=new Map(Object.entries(p.sample_depths?.[d]||{}));
 const sampling=new Map((p.sampling||[]).map(r=>[r.sample,r.analyzed]));
 const ids=[...new Set([...depths.keys(),...sampling.keys()])].filter(id=>!p.sequences[d]?.excluded?.includes(id));
 $("yourSamples").hidden=!ids.length;
 if(!ids.length)return;
 const select=$("sampleView"),previous=select.value;
 select.replaceChildren(...views.map((v,i)=>new Option(v.name,i)));
 select.hidden=views.length<2;
 if(previous==="1"&&views.length>1)select.value=previous;
 function show(){
   const points=views[select.selectedIndex]?.a||new Map(),pairs=[],nearest=new Map();
   const values=k=>new Map((points.get(k)?.members||[]).map(([s,_,v])=>[s,v]));
   const workflow=values("workflows"),settings=values("settings");
   function consider(id,other,x){
     if(!nearest.has(id)||x<nearest.get(id).x)nearest.set(id,{other,x});
   }
   for(const row of points.values())for(const item of row.members){
     const [a,b,x]=item;
     if(!b)continue;
     pairs.push(item);consider(a,b,x);consider(b,a,x);
   }
   const partial=pairs.length<ids.length*(ids.length-1)/2;
   const unit=sampling.size?(report.settings.amplicon_length?"read pairs analyzed":"reads analyzed"):"assigned reads (mean ± SD)";
   $("sampleScale").textContent="Changes are shown per 100 reads. Sampling depth shows "+unit+".";
   const rows=ids.map(id=>{
     const x=workflow.get(id),match=nearest.get(id);
     const depth=sampling.has(id)?decimal(sampling.get(id)):depths.has(id)?depths.get(id).map(depthText).join(" ± "):"Unavailable";
     const change=x==null?"No workflow comparison.":"Switching workflow changes "+per100(x)+" of every 100 reads.";
     const near=match?"Its closest "+(partial?"compared ":"")+"sample, "+sampleName(match.other)+", differs by "+per100(match.x)+(x==null?" of every 100 reads.":"."):ids.length===1?"There is no other sample.":"No sample pair was compared.";
     return [sampleName(id),depth,per100(x),per100(settings.get(id)),change+" "+near];
   });
   const headers=["Sample","Sampling depth","Switch workflow","Change settings","Sample differences"];
   table($("sampleRows"),headers,rows);
   let highlighted=false;
   $("sampleRows").querySelectorAll("tbody tr").forEach((tr,i)=>{
     const id=ids[i];
     for(let j=1;j<=3;j++)tr.cells[j].dataset.label=headers[j];
     if(workflow.has(id)&&nearest.has(id)&&workflow.get(id)>=nearest.get(id).x){
       tr.classList.add("flagged");highlighted=true;
     }
   });
   $("flagKey").hidden=!highlighted;
   const large=ids.length>30, note=$("pairNote");
   $("pairSearch").hidden=!large||!pairs.length;
   $("pairList").hidden=!large||!pairs.length;
   $("pairGrid").hidden=large||!pairs.length;
   if(!pairs.length){
     note.textContent=ids.length===1?"One sample. No pairs to compare.":"No pairwise differences were saved for these samples.";return;
   }
   note.textContent="0 identical";
   if(!large){const scale=el("span");scale.className="scale";note.append(scale)}
   else note.append(" · ");
   note.append("100 nothing shared");
   if(partial)note.append(". Only saved comparisons are used. "+(large?"Other pairs are omitted.":"N/A means the pair was not compared."));
   if(large){
     $("pairSearch").ontoggle=()=>{
       $("pairList").replaceChildren();
       if($("pairSearch").open)pairTable(pairs);
     };
     $("pairSearch").ontoggle();
   }else heatmap(ids,pairs);
 }
 select.onchange=show;show();
}
let studyEvents;
function results(d,pick){
 studyEvents?.abort();studyEvents=new AbortController();
 $("previewNotes").textContent=(p.previewNotes||[]).join(" ");
 const info=report.summary.studies?.[d],base=p.sequences[d],merged=p.merged_sequences[d];
 const runs=pick("runs").filter(r=>r.role==="choice"),finished=runs.filter(r=>r.status==="finished");
 const excluded=base?.excluded||[],ids=Object.keys(base?.samples||{});
 const workflows=base?.workflows||info?.workflows||[];
 const plural=finished.length===workflows.length?"workflows":"pipelines";
 document.body.dataset.comparison=plural;
 const allIds=base?.sampleIds||ids;
 const samples=allIds.length+" "+(allIds.length===1?"sample":"samples");
 const who=workflows.join(", ");
 const views=[];
 for(const [set,figure,name] of [[base,p.figure?.[d],"Counted separately"],[merged,p.merged_figure?.[d],"Merged at 97%"]]){
   if(!set)continue;
   const data=figure||{points:[],findings:{}};
   const a=new Map();
   for(const r of data.points)if(r.panel==="a")a.set(r.key,{...r,members:r.members.filter(([s,t])=>!excluded.includes(s)&&!excluded.includes(t))});
   views.push({...data,name,a});
 }
 const available=!!base?.average;
 for(const id of ["consistency","dependent","results","settingsEffect","matrix","sequences","retentionSection","resultsSummary","variationSection","diversity","agreement"])$(id).hidden=!available;
 $("resolution").parentElement.hidden=!merged||!available;
 $("population").parentElement.hidden=!available||ids.length===1;
 $("studyStats").hidden=!available;
 $("studyStats").replaceChildren();
 $("designNote").textContent="";
 $("limits").hidden=false;
 // Legacy diagnostic tables describe the original, unfiltered study.
 $("details").hidden=excluded.length>0;
 $("matrixFoot").textContent="* At least one workflow never reported this sequence in this sample.";
 $("findingsPanel").hidden=!report.settings.case;
 if(!available){
   $("yourSamples").hidden=true;
   $("designNote").textContent=excluded.length?"No non-mock samples with comparable sequences.":"No comparable sequence counts in finished main runs.";
   $("limitsText").textContent=info?.text||"No finished main runs.";
   return;
 }
 function stat(k,v){const item=el("div");item.append(el("span",k),el("strong",v));$("studyStats").append(item)}
 const sampled=new Map((p.sampling||[]).map(r=>[r.sample,r.analyzed]));
 const raw=allIds.every(s=>sampled.has(s));
 const depths=allIds.map(s=>raw?sampled.get(s):p.sample_depths[d][s][0]);
 const lo=depthText(Math.min(...depths)),hi=depthText(Math.max(...depths));
 stat("Samples",allIds.length);
 stat("Sampling depth",lo+(lo===hi?"":"–"+hi)+(raw?(report.settings.amplicon_length?" read pairs":" reads"):" assigned reads"));
 stat("Workflows",workflows.length);
 stat("Finished pipelines",finished.length);
 if(info?.blocked&&!excluded.length)stat("Independent "+(report.settings.block_name||"sampling unit")+"s",info.units);
 const note=[who+".",...(report.summary.mode==="Synthetic"?["Synthetic data."]:[])];
 if(base.sampleIds)note.push("Sequence detail and matrix show "+ids.length+" of "+allIds.length+" samples. All samples are in cell_variability.tsv"+(merged?" and merged_cell_variability.tsv":"")+".");
 if(!raw)note.push("Depth is the range of sample means across "+plural+".");
 if(finished.length===1)note.push("Only one run finished. Variation between runs cannot be assessed.");
 if(excluded.length)note.push("Excluded mock samples: "+excluded.map(sampleName).join(", ")+".");
 if(runs.length!==finished.length)note.push((runs.length-finished.length)+" failed or empty runs excluded.");

 if(!report.settings.case)note.push((info?.text.includes("No groups supplied")?"No groups supplied. ":"")+"Findings were not tested.");
 $("designNote").textContent=note.join(" ");
 $("limitsText").textContent="Variation is calculated within each sample. Variances are averaged over samples before taking the square root. Workflows have equal weight."+
   (plural==="pipelines"?" Finished pipelines within each workflow have equal weight.":"")+
   " Sampling variance uses p(1 − p) divided by the sample’s mean assigned depth, where p is its mean relative abundance. The line uses a common depth for reference. Group assignments use the individual variances. Sample variation includes read sampling. SD measures spread. It is not a standard error."+
   (merged?" The 97% view combines similar sequences and can conceal differences between close relatives.":"")+
   " A setting is named for nondetection only when its runs exactly match the missing runs. In the average view a run is considered detected if any included sample has the sequence."+
   (base.settings.length?" Named settings show the largest mean absolute change in matched pairs. Other settings can also contribute.":"")+
   " These results describe the samples and settings tested."+(excluded.length?" The original TSV files retain the mock samples.":"");
 if(report.settings.case){
   table($("conclusion"),["Sequences","Held in all","Some","None","Reversed","Incomplete"],
     views.map(v=>[v.name,...["all","some","none","reversed","incomplete"].map(k=>Object.keys(v.findings).length?v.findings[k]||0:"Unavailable")]));
 }
 const selector=$("population"),resolution=$("resolution");
 selector.replaceChildren(new Option("Average over samples",""),...ids.map(id=>new Option(sampleName(id),id)));
 resolution.replaceChildren(...views.map((v,i)=>new Option(v.name,i)));
 const label=()=>resolution.selectedOptions[0]?.text||"Counted separately";
 let previousData;
 function refresh(){
   const selected=selector.value,data=resolution.value==="1"?merged:base;
   const scope=(selected?sampleName(selected):allIds.length===1?sampleName(allIds[0]):"All "+samples)+" · "+who+" · "+label()+".";
   consistency(data,selected,plural,scope);
   if(data!==previousData){
     studyPanels(data,plural,(allIds.length===1?sampleName(allIds[0]):"All "+samples)+" · "+who+" · "+label()+".");
     previousData=data;
   }
   if($("matrixSort").value==="dependent")$("matrixSort").onchange();
   $("matrix").querySelector("h1").textContent=$("matrixMetric").value==="2"?"Relative abundance by sample":"Counts by sample";
   $("matrixCaption").textContent="Rows are sequences and columns are samples. Cells show mean "+($("matrixMetric").value==="2"?"estimated relative abundance":"sampled count")+" across "+plural+". Darker blue indicates higher "+$("matrixColor").selectedOptions[0].text+". "+(base.sampleIds?ids.length+" of "+samples:allIds.length===1?sampleName(allIds[0]):"All "+samples)+" · "+who+" · "+label()+".";
 }
 sampleSection(d,views);
 $("sampleView").selectedIndex=merged?1:0;
 sequenceSection(d,views,refresh,plural);
 selector.onchange=()=>{
   if(selector.value){$("sequenceSample").value=selector.value;$("sequenceSample").onchange()}
   refresh();
 };
 resolution.onchange=()=>{$("matrixView").value=resolution.value;$("matrixView").onchange({target:resolution})};
 for(const id of ["meanCut","lowCut","highCut"])$(id).oninput=refresh;
 $("matrixColor").addEventListener("change",refresh,{signal:studyEvents.signal});
 matchMedia("(max-width: 650px)").addEventListener("change",refresh,{signal:studyEvents.signal});
}

// Quantiles use linear interpolation between neighboring observations.
function quantiles(values){
 const sorted=values.slice().sort((a,b)=>a-b);
 return [0,.25,.5,.75,1].map(q=>{
   const j=q*(sorted.length-1),i=Math.floor(j);
   return sorted[i]+(j-i)*(sorted[Math.ceil(j)]-sorted[i]);
 });
}
function chart(node,w,h,name){
 node.replaceChildren();
 const svg=svgNode(node,"svg",{viewBox:"0 0 "+w+" "+h,role:"img","aria-label":name,
   "font-family":"Arial, sans-serif","font-size":14,fill:"#172735"});
 svgNode(svg,"rect",{width:w,height:h,fill:"white"});
 return svg;
}
function roundStep(range){
 const raw=range/4||1,unit=10**Math.floor(Math.log10(raw));
 return unit*[1,2,5,10].find(n=>unit*n>=raw);
}
function boxPlot(summary){
 const small=matchMedia("(max-width: 650px)").matches;
 const width=small?410:810,left=small?130:170,right=width-32,bottom=summary.length*40+10;
 const svg=chart($("spreadPlot"),width,bottom+52,"Variation by source");
 const peak=Math.max(...summary.map(r=>r[1][4]))||1,step=roundStep(peak),high=step*Math.ceil(peak/step);
 const x=v=>left+(right-left)*v/high;
 summary.forEach(([name,[lo,q1,median,q3,hi]],i)=>{
   const y=28+40*i;
   svgNode(svg,"text",{x:left-12,y:y+5,"text-anchor":"end","font-size":small?12:14},name);
   svgNode(svg,"path",{d:"M"+x(lo)+" "+y+"H"+x(hi)+" M"+x(lo)+" "+(y-5)+"v10 M"+x(hi)+" "+(y-5)+"v10",stroke:"#4a6573"});
   svgNode(svg,"rect",{x:x(q1),y:y-10,width:Math.max(.5,x(q3)-x(q1)),height:20,fill:"#add2df",stroke:"#296d8c"});
   svgNode(svg,"path",{d:"M"+x(median)+" "+(y-10)+"v20",stroke:"#133b51","stroke-width":2});
 });
 svgNode(svg,"path",{d:"M"+left+" "+bottom+"H"+right,stroke:"#172735"});
 for(let i=0;i<=Math.round(high/step);i++)svgNode(svg,"text",{x:x(step*i),y:bottom+18,"text-anchor":"middle"},Number((step*i).toPrecision(3)));
 svgNode(svg,"text",{x:(left+right)/2,y:bottom+42,"text-anchor":"middle"},"SD, as % of the mean");
}
function variation(rows,groups,data,comparison,plural,scope,cut){
 const eligible=rows.filter(r=>r.group!==4),w=data.workflows.length;
 const sources=[["Read sampling",r=>r.error]];
 const panels=[];
 function addPanel(name,points,depth){
   panels.push({name,depth,points:points.map(r=>({...r,group:below(r.error,r.sd)?0:1}))});
 }
 data.workflows.forEach((name,i)=>{
   if(data.sizes[i]<2)return;
   sources.push([name+" settings",r=>100*r.sources[i+2]]);
   const points=rows.filter(r=>r.means[i]>0).map(r=>{
     const sd=100*r.sources[i+2],mean=100*r.means[i];
     return {id:r.id,mean,sd,cv:100*sd/mean,error:100*r.sources[2+w+i]};
   });
   addPanel(name+" settings",points,comparison.workflowDepth[i]);
 });
 if(w>1){
   sources.push(["Workflow",r=>100*r.sources[1]]);
   if(data.sizes.some(n=>n>1))addPanel("Between workflows",rows.map(r=>({...r,sd:100*r.sources[1],cv:10000*r.sources[1]/r.mean})),comparison.depth);
 }
 if(comparison.rows&&(data.sampleIds||Object.keys(data.samples)).length>1)sources.push(["Sample",r=>100*r.sampleSD]);
 const summary=eligible.length?sources.map(([name,sd])=>[name,quantiles(eligible.map(r=>100*sd(r)/r.mean))]):[];
 if(summary.length){
   table($("spreadRows"),["Source","Median SD / mean","Middle 50%","Range"],summary.map(([name,[lo,q1,mid,q3,hi]])=>[name,percent(mid),percent(q1)+" – "+percent(q3),percent(lo)+" – "+percent(hi)]));
   boxPlot(summary);
 }else{$("spreadRows").replaceChildren();$("spreadPlot").replaceChildren()}
 $("spreadCaption").textContent=summary.length?"Each row summarizes "+eligible.length+" sequences with mean abundance ≥ "+cut+"%. The horizontal axis shows SD divided by overall mean abundance. Boxes span the middle 50%, with the median marked and whiskers at the minimum and maximum. "+scope:"No sequences meet the mean cutoff. "+scope;
 const domain=rows.concat(...panels.map(p=>p.points));
 const means=domain.map(r=>r.mean);
 const min=means.reduce((a,b)=>Math.min(a,b),100),max=means.reduce((a,b)=>Math.max(a,b),0);
 for(const depth of [comparison.depth,...panels.map(p=>p.depth)]){
   for(const m of [min,max])if(m>0&&m<100)domain.push({mean:m,cv:100*Math.sqrt((100-m)/(m*depth))});
 }
 scatter(rows,groups,plural,comparison.depth,$("figure"),domain);
 $("workflowPlots").replaceChildren();
 for(const panel of panels){
   const card=el("div"),plot=el("div"),note=el("p");
   note.className="caption";
   note.textContent="Each point is a sequence with positive SD. Both axes are logarithmic. Horizontal position shows mean abundance and vertical position shows SD relative to that mean. "+(panel.name==="Between workflows"?scope:scope.split(" · ")[0]+" · "+panel.name+" · "+$("resolution").selectedOptions[0].text+".");
   card.append(el("h3",panel.name),plot,note);
   $("workflowPlots").append(card);
   scatter(panel.points,[["Above","read-sampling error"],["Within","read-sampling error"]],plural,panel.depth,plot,domain);
 }
}
const metricNames=["Observed sequences","Shannon index","Bray–Curtis distances"];
const averageOf=xs=>xs.reduce((a,b)=>a+b,0)/xs.length;
function ratio(values){
 const lo=Math.min(...values),hi=Math.max(...values);
 return lo>0?(hi/lo).toFixed(2)+"×":hi===0?"All zero":"Minimum zero";
}
function studyPanels(data,plural,scope){
 const {runs,samples,observed,shannon,agreement,distances,ordination}=data.diversity;
 const names=runs.map(([id,w])=>plural==="workflows"?w:w+" · "+id);
 const indices=data.workflows.map(w=>runs.flatMap(([,name],i)=>w===name?[i]:[]));
 const flow=data.retention;
 if(flow.some(([,steps,kept])=>steps.length||kept!=null)){
   table($("readFlow"),["Workflow","Lost at each step","Counted"],flow.map(([name,steps,kept])=>[
     name,steps.map(([key,v])=>nice(key)+" −"+percent(v)).join(" · ")||"No step log",kept==null?"Unknown":percent(kept)
   ]));
   $("retentionCaption").textContent="Each row averages finished runs and samples. Loss uses the reads entering that step. Steps can reuse reads, so losses do not add up. Counted uses the original analyzed reads. "+scope;
 }else{
   $("readFlow").replaceChildren();
   $("retentionCaption").textContent="Input read totals and step logs were unavailable. Retention cannot be calculated from assigned counts alone.";
 }
 function diversityRows(){
   const metric=$("diversityMeasure").selectedIndex,values=metric?shannon:observed;
   table($("diversityRows"),["Sample",...data.workflows,"Highest / lowest"],samples.map((s,i)=>{
     const x=values.map(run=>run[i]);
     return [sampleName(s),...indices.map(ix=>Number(averageOf(ix.map(j=>x[j])).toFixed(metric?3:1))),ratio(x)];
   }));
   $("diversityNote").textContent="Each row is a sample. Workflow columns average "+metricNames[metric].toLowerCase()+" across finished runs without rarefaction. The ratio compares the highest and lowest individual runs."+(metric?" Shannon uses natural logarithms.":"")+" "+scope;
 }
 $("diversityMeasure").onchange=diversityRows;diversityRows();
 $("agreementTitle").textContent="Agreement between "+plural;
 $("correlations").hidden=!agreement.length;
 $("rankUnavailable").hidden=!!agreement.length;
 $("rankUnavailable").textContent=agreement.length?"":"Rank agreement requires at least five samples and two finished runs. This comparison has "+samples.length+" samples and "+runs.length+" runs.";
 if(agreement.length){
   const pairs=new Map();
   runs.forEach(([,w],i)=>{
     for(let j=0;j<i;j++){
       const key=w===runs[j][1]?"Within "+w:"Between workflows";
       if(!pairs.has(key))pairs.set(key,[]);
       pairs.get(key).push([i,j]);
     }
   });
   table($("rankRows"),["Comparison",...metricNames],[...pairs].map(([key,indices])=>[key,...agreement.map(m=>{
     const values=indices.map(([i,j])=>m[i][j]).filter(Number.isFinite);
     if(!values.length)return "Undefined";
     const [lo,,mid,,hi]=quantiles(values).map(v=>v.toFixed(2));
     return mid+(values.length>1?" ("+lo+" – "+hi+")":"");
   })]));
   function heat(){
     const metric=$("rankMetric").selectedIndex,m=agreement[metric],node=$("rankGrid"),dense=runs.length>12;
     node.classList.toggle("dense",dense);
     table(node,["Spearman ρ",...names],m.map((row,i)=>[names[i],...row.map(x=>x==null?"—":dense?"":x.toFixed(2))]));
     node.querySelectorAll("tbody tr").forEach((tr,i)=>{
       for(let j=0;j<runs.length;j++){
         const cell=tr.cells[j+1],x=m[i][j];
         cell.title=names[i]+" vs "+names[j]+" · "+(x==null?"Undefined":x.toFixed(3));
         cell.setAttribute("aria-label",cell.title);
         if(x==null){cell.style.background="#eee";continue}
         cell.style.background=x>=0?matrixColor(x):"hsl(23 75% "+(98-60*Math.abs(x))+"%)";
         cell.style.color=Math.abs(x)>=.715?"white":"black";
       }
     });
     $("rankCaption").textContent="The table shows median Spearman correlation (range) for pairs of "+plural+". Each heatmap cell compares two "+plural+" by "+metricNames[metric].toLowerCase()+" across "+(metric===2?"sample pairs":"samples")+". Orange −1, white 0, blue +1. Constant ranks are undefined and excluded. "+scope;
   }
   $("rankMetric").onchange=heat;heat();
   const details=$("distanceRatios"),target=$("ratioRows");
   details.hidden=!distances.length;
   let start=0;
   function page(){
     target.replaceChildren();
     if(!details.open||!distances.length)return;
     const rows=[];
     let offset=0;
     for(let i=0;i<samples.length&&rows.length<50;i++){
       const end=offset+samples.length-i-1;
       for(let k=Math.max(start,offset);k<end&&rows.length<50;k++){
         const row=distances[k];
         rows.push([sampleName(samples[i]),sampleName(samples[i+1+k-offset]),Math.min(...row).toFixed(3),Math.max(...row).toFixed(3),ratio(row)]);
       }
       offset=end;
     }
     table(target,["Sample","Other sample","Lowest","Highest","Highest / lowest"],rows);
     $("ratioCount").textContent=(start+1)+"–"+(start+rows.length)+" of "+distances.length;
     $("ratioBack").disabled=!start;$("ratioNext").disabled=start+rows.length>=distances.length;
   }
   $("ratioNext").onclick=()=>{start+=50;page()};
   $("ratioBack").onclick=()=>{start-=50;page()};
   details.ontoggle=page;page();
 }
 $("pointColor").onchange=()=>ordinationPlot(ordination,runs,samples,data.workflows,scope);
 $("pointColor").onchange();
}
function ordinationPlot({xy,axes,landmarks,fractions},runs,samples,workflows,scope){
 const bySample=$("pointColor").selectedIndex===1,n=samples.length;
 const labels=bySample?samples.map(sampleName):workflows;
 $("pointKey").replaceChildren();
 $("pointColor").disabled=!axes;
 if(!axes){
   $("ordination").replaceChildren();
   $("ordinationCaption").textContent="No positive coordinate axes were available. "+scope;
   return;
 }
 const palette=["#24688e","#bd5115","#00785f","#745392","#9b3865","#9e7200","#3384a2"];
 const color=i=>palette[i]||"hsl("+((i*137.508)%360)+" 58% 42%)";
 const small=matchMedia("(max-width:650px)").matches;
 const width=small?410:800,height=small?325:405,left=70,bottom=height-58;
 const svg=chart($("ordination"),width,height,"Principal coordinates of Bray–Curtis distances");
 const ranges=[0,1].map(dim=>{
   const a=xy.map(r=>r[dim]);
   return [Math.min(...a),Math.max(...a)];
 });
 const plotWidth=width-left-26,plotHeight=bottom-12;
 const scale=.9*Math.min(plotWidth/(ranges[0][1]-ranges[0][0]),plotHeight/(ranges[1][1]-ranges[1][0]));
 const x=v=>left+plotWidth/2+scale*(v-averageOf(ranges[0]));
 const y=v=>12+plotHeight/2-scale*(v-averageOf(ranges[1]));
 const text=(a,b,label)=>svgNode(svg,"text",{x:a,y:b,"text-anchor":"middle"},label);
 svgNode(svg,"path",{d:"M"+left+" 12V"+bottom+"H"+(width-26),fill:"none",stroke:"#222"});
 for(let dim=0;dim<axes;dim++){
   const center=averageOf(ranges[dim]),half=(dim?plotHeight:plotWidth)*.45/scale,lo=center-half,hi=center+half;
   let step=roundStep(hi-lo);
   if(Math.floor(hi/step)-Math.ceil(lo/step)<2)step/=2;
   for(let i=Math.ceil(lo/step);i<=Math.floor(hi/step);i++){
     const v=i*step,t=Number(v.toPrecision(5));
     const tick=dim?text(left-26,y(v)+4,t):text(x(v),bottom+20,t);
     tick.dataset.axis=dim?"y":"x";
   }
   const label="PCoA "+(dim+1)+" ("+percent(fractions[dim])+")";
   if(dim)text(-bottom/2,14,label).setAttribute("transform","rotate(-90)");
   else text((width+left)/2,bottom+46,label);
 }
 xy.forEach(([a,b],i)=>{
   const [id,w]=runs[Math.floor(i/n)],sample=samples[i%n];
   const dot=svgNode(svg,"circle",{cx:x(a),cy:y(b),r:xy.length>300?3:5,fill:color(bySample?i%n:workflows.indexOf(w)),stroke:"white","stroke-width":.65});
   svgNode(dot,"title",{},sampleName(sample)+" · "+w+" · "+id);
 });
 labels.forEach((label,i)=>{
   const key=el("span",label),mark=el("i");mark.style.background=color(i);key.prepend(mark);$("pointKey").append(key);
 });
 $("ordinationCaption").textContent="Each point is one sample in one finished run. Color identifies the "+(bySample?"sample":"workflow")+". Axes show principal coordinates of Bray–Curtis distances on relative abundances. Percentages use the sum of positive eigenvalues."+(landmarks<xy.length?" Approximate projection from "+landmarks+" landmarks.":"")+" "+scope;
}
