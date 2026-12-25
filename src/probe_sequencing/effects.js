// The same SVG is shown in the browser and saved by the download button.
const unit=report.settings.block_name||"sampling unit";
const unitPlural=/[^aeiou]y$/i.test(unit)?unit.slice(0,-1)+"ies":unit+(/(s|x|z|ch|sh)$/i.test(unit)?"es":"s");
const comparisons={
 blocks:"Two different "+unitPlural,groups:"Two samples from different groups",samples:"Two different samples",
 same:"Two samples from the same "+unit,reads:"Same sample, a different random set of reads (approximate)",
 workflows:"Same sample, different workflow",settings:"Same sample and workflow, different settings"
};
const categories=["Found by every pipeline, and samples differ more than pipelines","Missed by some pipelines, but samples still differ more","Pipelines differ as much as samples, or more"];
const settingNote="Each row is a separate comparison. They don't add up to 100.";
function settingLabel(workflow,key,configs){
 const name=workflow+" "+settingName(key).replace(/^[A-Z](?=[a-z])/,c=>c.toLowerCase());
 const groups=new Map();
 const methods=new Set((configs.get(workflow)||[]).map(c=>c[key]?.[0]));
 for(const config of configs.get(workflow)||[]){
   if(!config[key])continue;
   const other=JSON.stringify(Object.keys(config).filter(k=>k!==key).sort().map(k=>[k,config[k]]));
   if(!groups.has(other))groups.set(other,new Set());
   const [method,value]=config[key];
   groups.get(other).add(methods.size>1?method+" "+value:value);
 }
 const options=[...new Set([...groups.values()].filter(g=>g.size>1).flatMap(g=>[...g]))];
 return options.length?name+": "+options.slice(0,-1).join(", ")+" or "+options.at(-1):name;
}
const colors=["#00689d","#b44700","#00795d"];
const percent=x=>x.toFixed(1)+"%";
function splitPercent(bins){
 const ticks=bins.map(b=>b.pct*10), units=ticks.map(Math.floor);
 const order=[0,1,2].sort((a,b)=>(ticks[b]-units[b])-(ticks[a]-units[a]));
 const left=1000-units.reduce((a,b)=>a+b,0);
 for(let i=0;i<left;i++)units[order[i]]++;
 return units.map(n=>n/10);
}
function drawFigure(views,configs,dataset){
 const compact=matchMedia("(max-width: 760px)").matches;
 const ns="http://www.w3.org/2000/svg",width=compact?400:960;
 const svg=document.createElementNS(ns,"svg");
 svg.setAttribute("role","img");
 svg.setAttribute("aria-label","Effect of pipeline choice on estimated relative abundance in "+dataset);
 function shape(tag,attrs,text){
   const node=document.createElementNS(ns,tag);
   for(const [k,v] of Object.entries(attrs))node.setAttribute(k,v);
   if(text!==undefined)node.textContent=text;
   svg.append(node);return node
 }
 const label=(x,y,t,size=14,fill="#183448",bold=false)=>shape("text",{x,y,"font-family":"Arial, sans-serif","font-size":size,fill,"font-weight":bold?700:400},t);
 const rect=(x,y,width,height,fill)=>shape("rect",{x,y,width,height,fill,rx:2});
 const bg=rect(0,0,width,1,"white");
 const step=(compact?374:660)/views.length, length=step-(compact?55:78), start=i=>(compact?15:287)+i*step;
 const ctx=document.createElement("canvas").getContext("2d");
 function wrap(x,y,text,space,size=14,fill="#183448",bold=false){
   ctx.font=(bold?"bold ":"")+size+"px Arial";
   const lines=[];
   for(const word of text.split(" ")){
     if(!lines.length||ctx.measureText(lines.at(-1)+" "+word).width>space)lines.push(word);
     else lines[lines.length-1]+=" "+word;
   }
   lines.forEach((line,i)=>{
     const node=label(x,y+i*(size+3),line+(i<lines.length-1?" ":""),size,fill,bold);
     if(ctx.measureText(line).width>space){
       node.setAttribute("textLength",space);node.setAttribute("lengthAdjust","spacingAndGlyphs");
     }
   });
   return (lines.length-1)*(size+3);
 }
 const panels=["a   How different are the results?","b   What happens if I change only one setting?","c   Which reads depend on the pipeline?"];
 let y=32;
 function title(t){
   rect(10,y-18,23,23,"#e3f2ef");
   label(17,y,t[0],16,"#07685e",true);
   y+=wrap(42,y,t.slice(4),width-52,18,"#16394e",true)+30;
 }
 function drawRows(titleText,rows){
   if(!rows.length)return;
   title(titleText);
   y+=Math.max(...views.map((v,i)=>wrap(start(i),y,v.name,step-18,15,colors[i],true)));
   views.forEach((v,i)=>{
     for(const tick of [0,50,100]){
       const x=start(i)+tick*length/100;
       const mark=label(x,y+20,tick+"%",12,"#456272");
       mark.setAttribute("class","axisTick");
       mark.setAttribute("text-anchor","middle");
     }
   });
   y+=45;
   for(const {name,series} of rows){
     const extra=wrap(14,y+4,name,compact?370:250);
     y+=compact?22+extra:extra/2;
     series.forEach((row,i)=>{
       const x=start(i);
       if(!row){label(x,y+5,"Unavailable");return}
       rect(x,y-6,length,12,"#edf3f6");
       rect(x,y-6,length*row.mean/100,12,colors[i]);
       row.values.forEach((v,j)=>{
         const dot=shape("circle",{cx:x+length*v/100,cy:y+((j%5)-2)*1.55,r:3.4,stroke:"white","stroke-width":0.8,fill:"#112e40"});
         const [id,other]=row.members[j], title=document.createElementNS(ns,"title");
         title.textContent=sampleName(id)+(other?" and "+sampleName(other):"")+" · "+percent(v);
         dot.append(title);
       });
       label(x+length+9,y+5,percent(row.mean),14,colors[i],true);
     });
     y+=compact?27:31+extra/2;
   }
   if(titleText===panels[1])y+=wrap(14,y,settingNote,width-28,14,"#456272")+20;
   y+=18;
 }
 drawRows(panels[0],Object.entries(comparisons).map(([key,name])=>({name,series:views.map(v=>v.a.get(key))})).filter(r=>r.series.some(Boolean)));
 const keys=[...new Set(views.flatMap(v=>[...v.b.keys()]))];
 const settings=keys.map(key=>{
   const series=views.map(v=>v.b.get(key)), row=series.find(Boolean);
   return {name:settingLabel(row.workflow,row.key,configs),series};
 }).sort((a,b)=>(b.series[0]?.mean||0)-(a.series[0]?.mean||0));
 drawRows(panels[1],settings);
 if(views.some(v=>v.categories.length)){
   title(panels[2]);
   y+=wrap(14,y-3,"Here, % is the share of all assigned reads.",width-28,14,"#456272")+26;
   for(const v of views){
     if(!v.categories.length)continue;
     const extra=wrap(14,y+5,v.name,compact?370:250,14,"#183448",true);
     y+=compact?26+extra:extra/2;
     let x=compact?14:287;
     const shares=splitPercent(v.categories);
     v.categories.forEach((bin,i)=>{
       const width=bin.pct*(compact?3.72:6.5);
       rect(x,y-13,width,24,colors[i]);
       if(width>54)label(x+width/2,y+4,shares[i]+"%",13,"white",true).setAttribute("text-anchor","middle");
       x+=width;
     });
     y+=compact?38:38+extra/2;
   }
   const col=j=>(compact?36:595)+j*178;
   y+=Math.max(...views.map((v,j)=>wrap(col(j),y,v.name,168,13,"#456272",true)))+25;
   categories.forEach((t,i)=>{
     rect(14,y-12,13,13,colors[i]);
     y+=wrap(36,y,t,compact?350:540);
     if(compact)y+=20;
     views.forEach((v,j)=>{
       if(v.categories.length)label(col(j),y,splitPercent(v.categories)[i]+"% · n = "+v.categories[i].n,13,colors[i],true);
     });
     y+=compact?29:24;
   });
 }
 bg.setAttribute("height",y);
 svg.setAttribute("viewBox","0 0 "+width+" "+y);
 svg.setAttribute("width",width);svg.setAttribute("height",y);
 $("figure").replaceChildren(svg);
 $("saveFigure").onclick=()=>{
   const link=el("a");link.download="probe-effects.svg";
   link.href=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)],{type:"image/svg+xml"}));
   link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000);
 };
 return settings
}
function copyText(id,button){
 const text=$(id);
 $(button).onclick=async()=>{
   try{await navigator.clipboard.writeText(text.textContent);$(button).textContent="Copied"}
   catch{const range=document.createRange();range.selectNodeContents(text);const s=getSelection();s.removeAllRanges();s.addRange(range);$(button).textContent="Text selected · copy with keyboard"}
 };
}
if(report.settings.workflows)matchMedia("(max-width: 760px)").addEventListener("change",()=>render(false));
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
   track.style.background=grid.map(x=>"linear-gradient(#dce6eb,#dce6eb) "+x+" 0 / 1px 100% no-repeat").join(",");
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
function sequenceSection(d,views){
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
   function list(){
     const term=search.value.trim().toLowerCase();
     const entries=rows.filter(row=>row[0].toLowerCase().includes(term));
     if(sort.value==="sd")entries.sort((a,b)=>b[m][1]-a[m][1]);
     $("sequenceHelp").textContent=(total-rows.length)+" of "+total+" sequences hidden because no pipeline found them in this sample. "+(term?entries.length+" matches. ":"")+"SD / mean and variance shares use "+(m===2?"relative abundance":"counts")+". A dash means zero variance.";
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
   updateSamples();matrix.draw();show();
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
 const ids=[...new Set([...depths.keys(),...sampling.keys()])];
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
   const headers=["Sample","Sampling depth","Switch workflow","Change settings","What changed?"];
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
function results(d,pick){
 const info=report.summary.studies?.[d],base=p.figure?.[d],merged=p.merged_figure?.[d];
 const genus=d.endsWith(" · genus"), noun=genus?"genera":"sequences";
 const runs=pick("runs").filter(r=>r.role==="choice"), failed=runs.filter(r=>r.status==="failed").length,empty=runs.filter(r=>r.status==="empty").length;
 const configs=new Map();
 for(const run of runs.filter(r=>r.status==="finished")){
   if(!configs.has(run.workflow))configs.set(run.workflow,[]);
   configs.get(run.workflow).push(JSON.parse(run.configuration));
 }
 const views=[];
 for(const [data,name] of [[base,genus?"Genus assignments":$("exactTitle").textContent],[merged,$("mergedPanel").querySelector("h3").textContent]]){
   if(!data)continue;
   const a=new Map(), b=new Map();
   for(const r of data.points){
     if(r.panel==="a")a.set(r.key,r);
     else b.set(r.workflow+" · "+settingName(r.key),r);
   }
   views.push({...data,name,a,b});
 }
 sampleSection(d,views);
 sequenceSection(d,views);
 $("results").hidden=!info?.samples||!base?.points.length&&!base?.categories.length;
 $("studyStats").replaceChildren();
 $("studyStats").hidden=!info?.samples;
 $("designNote").textContent=info?.samples?"":$("study").textContent;
 $("findingsPanel").hidden=true;
 $("limits").hidden=!info?.samples;
 if(!info?.samples)return;
 const units=info.units+" independent "+(info.units===1?unit:unitPlural);
 const sampling=(p.sampling||[]).map(r=>r.analyzed);
 const range=(lo,hi)=>lo.toLocaleString("en-US")+(hi===lo?"":"–"+hi.toLocaleString("en-US"));
 const depth=sampling.length?range(Math.min(...sampling),Math.max(...sampling))+(report.settings.amplicon_length?" read pairs per sample":" reads per sample"):range(info.minimum,info.maximum)+" assigned reads per sample across pipelines";
 const stat=(name,value)=>{
   const item=el("div");item.append(el("span",name),el("strong",value));$("studyStats").append(item)
 };
 stat("Samples",info.samples);
 if(info.blocked)stat(unitPlural[0].toUpperCase()+unitPlural.slice(1),info.units);
 stat("Workflows",info.workflows.length);
 stat("Pipelines",info.pipelines);
 stat("Sampling depth",depth.split(" per sample")[0]);
 const designStatus=report.settings.case?report.settings.case+" vs "+report.settings.control:
   info.text.includes("No groups supplied")?"No groups supplied. Findings were not tested.":"Findings were not tested.";
 $("designNote").textContent=info.workflows.join(" · ")+"　/　"+designStatus+(failed||empty?"　/　"+failed+" failed · "+empty+" empty":"");
 $("study").textContent+=" "+failed+" failed and "+empty+" empty main runs.";
 $("limitsText").textContent="These results apply only to the samples and settings tested at "+depth+". "+(info.samples===1?"":info.blocked?"We treated the "+info.units+" "+(info.units===1?unit:unitPlural)+" as independent. ":"We assumed the samples were independent. ")+"These results do not tell us which pipeline is most accurate or what to expect in other studies.";
 for(const warning of report.summary.warnings.filter(x=>x.includes("Split-half calibration warning")&&info.workflows.some(w=>x.startsWith(w+" ·")))){
   $("limitsText").append(el("span"," "+warning));
   $("designNote").append(el("span","　/　Calibration warning · see limits."));
 }
 if($("results").hidden)return;
 $("readDefinition").textContent="How many of every 100 reads would have to move to a different "+(genus?"genus":"sequence")+" for two results to match. 0 = identical, 100 = nothing shared. So 25% means 25 of every 100 reads.";
 const settings=drawFigure(views,configs,d);
 const first=views[0].a, ref=["blocks","groups","samples","same"].find(k=>first.has(k));
 const key=first.has("workflows")?"workflows":first.has("settings")?"settings":null;
 const number=x=>x>0&&x<1?"less than 1":x===0?"0":"about "+Math.round(x);
 function sentences(view,keys){
   const lines=[];
   for(const k of keys){
     if(!view.a.has(k))continue;
     const value=number(view.a.get(k).mean)+(lines.length===0||k==="reads"||k==="settings"?" of every 100 reads":"");
     if(k==="workflows")lines.push("Switching workflow changes "+value+" in a sample.");
     else if(k==="settings")lines.push("Changing settings within a workflow changes "+value+" in a sample.");
     else if(k==="reads")lines.push("Drawing a different random set of reads from the same sample changes "+value+" (approximate).");
     else lines.push(comparisons[k]+" differ by "+value+".");
   }
   return lines.join(" ");
 }
 const lead=[key,ref].filter(Boolean);
 if(!lead.length)lead.push("reads");
 $("resultLead").textContent=sentences(views[0],lead);
 $("mergeHint").textContent=merged?"Merging may hide differences between close relatives.":"";
 const paragraphs=[info.text.split(". ")[0].replace(/\.$/,"")+"."+(info.blocked?" The study included "+units+".":"")];
 for(const [j,v] of views.entries()){
   const lines=[v.name+".",sentences(v,[...new Set([...lead,...Object.keys(comparisons)])])];
   if(v.categories.length){
     const [every,some,dependent]=splitPercent(v.categories);
     const c=v.coverage,total=v.categories.reduce((n,b)=>n+b.n,0);
     lines.push("Every pipeline found "+(c.every||0)+" of "+total+" "+(j?"sequence groups":noun)+", accounting for "+percent(c.every_pct||0)+" of assigned reads.");
     lines.push("Samples differed more than pipelines for "+every+"% of reads in "+noun+" found by every pipeline"+(some?" and "+some+"% in those missed by some pipelines":"")+".");
     lines.push("The share of reads for which pipelines differed as much as samples or more was "+dependent+"%.");
   }
   paragraphs.push(lines.join(" "));
 }
 if(settings.length){
   const top=settings.slice(0,3).map(r=>r.name+" — "+r.series.map(v=>v?percent(v.mean):"unavailable").join(" and ")+".");
   paragraphs.push("These settings changed the results most when varied one at a time."+(merged?" The first number counts every sequence separately. The second counts near-identical sequences as one (97%).":"")+"\n"+top.join("\n")+"\n"+settingNote);
 }else paragraphs.push("No two finished pipelines differed in just one setting.");
 if(merged&&base.coverage){
   const c=base.coverage;
   const missing=[];
   if(c.merged)missing.push(c.merged+" "+(c.merged===1?"sequence had":"sequences had")+" a near-identical match in every pipeline that missed "+(c.merged===1?"it.":"them."));
   if(c.not_found)missing.push("At least one pipeline found no near-identical match for "+c.not_found+" "+(c.not_found===1?"sequence.":"sequences."));
   paragraphs.push([...missing,$("mergeHint").textContent].join(" "));
 }
 $("mergingLimit").textContent=merged?"A cluster match is consistent with merging. It cannot establish where individual reads went. Merging can hide real differences between close relatives.":genus?"These comparisons use assigned genera.":"The 97% comparison requires shared DNA sequences and VSEARCH. Named features alone do not support merging.";
 const tested=!!report.settings.case;
 $("findingsPanel").hidden=!tested;
 if(tested){
   const findings=views.map(v=>{
     const f=v.findings;
     if(info.pipelines<2)return v.name+" — one finished pipeline cannot establish whether a finding holds across pipelines.";
     return v.name+" — "+(Object.keys(f).length? (f.all||0)+" were significant in the same direction in every finished pipeline, "+(f.some||0)+" were significant in some, "+(f.none||0)+" in none, "+(f.reversed||0)+" reversed direction and "+(f.incomplete||0)+" had incomplete tests.":"No evaluable findings.");
   });
   if(info.pipelines<2||!views.some(v=>Object.keys(v.findings).length))$("conclusion").textContent=findings[0];
   else table($("conclusion"),["Sequences","Held in all","Some","None","Reversed","Incomplete"],
     views.map(v=>[v.name,...["all","some","none","reversed","incomplete"].map(k=>Object.keys(v.findings).length?v.findings[k]||0:"Unavailable")]));

   paragraphs.push(...findings);
 }else paragraphs.push("Findings were not tested.");
 paragraphs.push($("limitsText").textContent);
 $("paragraph").textContent=paragraphs.join("\n\n");
 const clauses=["Effect of pipeline choice on "+info.samples+" samples in "+d+"."+(info.blocked?" The study included "+units+".":"")];
 if(first.size)clauses.push("a, Difference in estimated relative abundance, measured as half the sum of absolute differences (0% identical, 100% no shared "+noun+"). Between workflows, we average distances between individual pipelines within each workflow pair, then weight workflow pairs equally. Within workflows, we average distances between distinct configurations.");
 if(first.has("reads"))clauses.push("Separate reads are approximated by the split-half difference divided by √2. This estimate may be too high.");
 if(settings.length)clauses.push("b, Mean difference when only one setting changes.");
 if(first.size||settings.length)clauses.push("Points represent samples or sample pairs averaged over eligible pipelines. Bars show means with equal weight per eligible workflow"+(info.blocked?" and per "+unit+" or pair of "+unitPlural+".":" and per sample or sample pair."));
 if(base.categories.length)clauses.push("c, Assigned reads grouped by how "+noun+" varied across pipelines. Counts follow the order of the bars. "+(base.coverage.constant?"Sequences with no variation on either axis are grouped with stable sequences.":""));
 $("legend").textContent=clauses.join(" ");
 $("copyResults").textContent="Copy results";$("copyLegend").textContent="Copy legend";
 copyText("paragraph","copyResults");copyText("legend","copyLegend");
}
