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
 const small=matchMedia("(max-width: 650px)").matches;
 const width=small?430:960,height=small?538:686;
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
   const dot=symbol(svg,row.group,x(row.mean),y(row.cv),small?4:5.7);
   dot.dataset.sequence=row.id;
   svgNode(dot,"title",{},row.id+" · Mean "+precise(row.mean)+" · SD / mean "+precise(row.cv)+" · Sampling SD / mean "+precise(row.error*100/row.mean));
 }
 groups.forEach(([name,desc],i)=>{
   const yy=bottom+(small?75:88)+i*26;
   symbol(svg,i,left,yy,small?5:6);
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
 for(const id of ["results","dependent","settingsEffect","groupsTable","groupCaption"])$(id).hidden=!ok||!comparison;
 $("paragraph").textContent=comparison?"":"No comparison with assigned reads in every finished run.";
 if(!ok||!comparison)return;
 const noun=plural.slice(0,-1),dependent=nice(noun)+"-dependent";
 const groups=[["Consistent","SD up to "+low+"% of the mean"],["Moderate","SD above "+low+"% through "+high+"% of the mean"],
   ["Within sampling error","SD above "+high+"%, up to sampling SD"],
   [dependent,"SD above "+high+"% and above sampling SD"],["Low abundance","Mean below "+mean+"%"]];
 const values=sample?data.samples[sample].map(([id,,v,sources])=>[id,v[0],v[1],v[5],sources,null]):comparison.rows;
 const rows=values.map(([id,m,sd,means,sources,sampleSD])=>{
   const error=sources[0],cv=100*sd/m;
   const group=below(100*m,mean)?4:!below(low,cv)?0:!below(high,cv)?1:!below(error,sd)?2:3;
   return {id,mean:m*100,sd:100*sd,means,cv,group,error:100*error,sources,sampleSD}
 }).sort((a,b)=>b.mean-a.mean||a.id.localeCompare(b.id));
 const bins=groups.map((_,i)=>rows.filter(r=>r.group===i));
 const shares=bins.map(bin=>bin.reduce((n,r)=>n+r.mean,0));
 $("consistencyTitle").textContent="Consistency across "+plural;
 const count=(n,word)=>n+(n===1?" sequence was ":" sequences were ")+word;
 $("paragraph").textContent=count(bins[0].length,"consistent across "+plural)+" ("+percent(shares[0])+" of reads). "+
   count(bins[3].length,dependent.toLowerCase())+" ("+percent(shares[3])+" of reads).";
 table($("groupsTable"),["Group","Definition","Sequences","Share of reads"],groups.map(([name,def],i)=>{
   const cell=el("span");symbol(svgNode(cell,"svg",{width:21,height:20,"aria-hidden":true}),i,10,10,5.5);cell.append(name);
   return [cell,def,bins[i].length,percent(shares[i])];
 }));
 $("groupCaption").textContent=rows.length+" sequences. Each row is one group. The mean cutoff of "+mean+"% applies first. Shares use assigned reads. "+scope;
 scatter(rows,groups,plural,comparison.depth);
 const zeros=rows.filter(r=>!r.cv).length;
 $("legend").textContent="Each point is one sequence. SD is the variation between "+plural+", not measurement error. Both axes use log scales. The horizontal axis shows mean estimated relative abundance and the vertical axis shows SD as a percentage of the mean. The line uses the harmonic mean depth. Groups use each sequence’s sampling variance at each sample’s depth. "+scope+(zeros?" Sequences with zero SD appear only in the tables ("+zeros+").":"");
 const naming=([workflow,key])=>workflow+" · "+settingName(key);
 function cause(r){
   const code=Object.hasOwn(comparison.causes,r.id)?comparison.causes[r.id]:null;
   return typeof code==="number"?"changed by "+naming(data.settings[code]):code||"not determined";
 }
 $("dependentTitle").textContent=dependent+" sequences";
 const toggle=$("showDependent");
 function show(all){
   const shown=all?bins[3]:bins[3].slice(0,20);
   if(shown.length)table($("dependentTable"),["Sequence",...data.workflows,"Mean ± SD","Sampling SD","Cause"],
     shown.map(r=>[r.id,...r.means.map(x=>precise(100*x)),precise(r.mean)+" ± "+precise(r.sd),precise(r.error),cause(r)]));
   else $("dependentTable").replaceChildren();
   toggle.hidden=bins[3].length<=20;
   toggle.textContent=all?"Show first 20":"Show all "+bins[3].length;
   toggle.setAttribute("aria-expanded",String(all));toggle.onclick=()=>show(!all);
 }
 show(false);
 $("dependentNote").textContent=bins[3].length?"Each row is one "+dependent.toLowerCase()+" sequence, ordered by mean estimated relative abundance. Values are percentages of assigned reads. "+scope:"No sequences meet both cutoffs.";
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
   const [mean,sd,,,,means]=row[metric],track=line(row[0],meanSD(row,metric));
   if(row[0].length>32){
     const label=track.previousElementSibling;
     label.textContent=(rows.indexOf(row)+1)+". "+row[0].slice(0,8)+"…"+row[0].slice(-6);
   }
   track.title=sample+" · "+row[0]+" · "+meanSD(row,metric);

   const bar=el("span"),center=el("span");
   bar.className="sdBar";bar.style.left=position(mean-sd);bar.style.width=200*sd/(high-low)+"%";
   center.className="seqMean";center.style.left=position(mean);track.append(bar,center);
   means.forEach((x,i)=>{
     const dot=el("span");dot.className="workflowMean";
     dot.dataset.shape=i%lineColor.length;dot.style.background=lineColor[i%lineColor.length];dot.style.left=position(x);
     dot.style.top=50+(i-(means.length-1)/2)*Math.min(28,72/means.length)+"%";
     dot.title=sample+" · "+row[0]+" · "+workflows[i]+" · "+amount(x,metric);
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
     const entries=rows.filter(row=>row[0].toLowerCase().includes(term));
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
   updateSamples();matrix.draw();show();refresh();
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
   if(large)pairTable(pairs);else heatmap(ids,pairs);
 }
 select.onchange=show;show();
}
let studyEvents;
function results(d,pick){
 studyEvents?.abort();studyEvents=new AbortController();
 const info=report.summary.studies?.[d],base=p.sequences[d],merged=p.merged_sequences[d];
 const runs=pick("runs").filter(r=>r.role==="choice"),finished=runs.filter(r=>r.status==="finished");
 const excluded=base?.excluded||[],ids=Object.keys(base?.samples||{});
 const workflows=base?.workflows||info?.workflows||[];
 const plural=finished.length===workflows.length?"workflows":"pipelines";
 document.body.dataset.comparison=plural;
 const samples=ids.length+" "+(ids.length===1?"sample":"samples");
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
 for(const id of ["consistency","dependent","results","settingsEffect","matrix","sequences"])$(id).hidden=!available;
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
 const raw=ids.every(s=>sampled.has(s));
 const depths=ids.map(s=>raw?sampled.get(s):p.sample_depths[d][s][0]);
 const lo=depthText(Math.min(...depths)),hi=depthText(Math.max(...depths));
 stat("Samples",ids.length);
 stat("Sampling depth",lo+(lo===hi?"":"–"+hi)+(raw?(report.settings.amplicon_length?" read pairs":" reads"):" assigned reads"));
 stat("Workflows",workflows.length);
 stat("Finished pipelines",finished.length);
 if(info?.blocked&&!excluded.length)stat("Independent "+(report.settings.block_name||"sampling unit")+"s",info.units);
 const note=[who+".",...(report.summary.mode==="Synthetic"?["Synthetic data."]:[])];
 if(!raw)note.push("Depth is the range of sample means across "+plural+".");
 if(finished.length===1)note.push("Only one run finished. Variation between runs cannot be assessed.");
 if(excluded.length)note.push("Excluded mock samples: "+excluded.map(sampleName).join(", ")+".");
 if(runs.length!==finished.length)note.push((runs.length-finished.length)+" failed or empty runs excluded.");
 if(!base.settings.length)note.push(runs.length===workflows.length?"No settings were varied.":"No finished runs differed in only one setting.");
 if(!report.settings.case)note.push((info?.text.includes("No groups supplied")?"No groups supplied. ":"")+"Findings were not tested.");
 $("designNote").textContent=note.join(" ");
 $("limitsText").textContent="Variation is calculated within each sample. Variances are averaged over samples before taking the square root. Workflows have equal weight."+
   (plural==="pipelines"?" Finished pipelines within each workflow have equal weight.":"")+
   " SD is the square root of the weighted mean squared deviation. It is not a standard error."+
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
 function refresh(){
   const selected=selector.value,data=resolution.value==="1"?merged:base;
   const scope=(selected?sampleName(selected):ids.length===1?sampleName(ids[0]):"All "+samples)+" · "+who+" · "+label()+".";
   consistency(data,selected,plural,scope);
   $("matrix").querySelector("h1").textContent=$("matrixMetric").value==="2"?"Relative abundance by sample":"Counts by sample";
   $("matrixCaption").textContent="Rows are sequences and columns are samples. Cells show mean "+($("matrixMetric").value==="2"?"estimated relative abundance":"sampled count")+" across "+plural+". Darker blue indicates higher "+$("matrixColor").selectedOptions[0].text+". "+(ids.length===1?sampleName(ids[0]):"All "+samples)+" · "+who+" · "+label()+".";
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
