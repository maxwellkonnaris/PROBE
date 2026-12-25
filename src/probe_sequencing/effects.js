// The same SVG is shown in the browser and saved by the download button.
const comparisons={blocks:"Between blocks",groups:"Between groups",samples:"Between samples",same:"Within the same block",reads:"Separate read sets (approx.)",workflows:"Between workflows",settings:"Within workflows"};
const colors=["#08756b","#385295","#b35520"];
const percent=x=>Number(x.toFixed(1))+"%";
function splitPercent(bins){
 const ticks=bins.map(b=>b.pct*10), units=ticks.map(Math.floor);
 const order=[0,1,2].sort((a,b)=>(ticks[b]-units[b])-(ticks[a]-units[a]));
 const left=1000-units.reduce((a,b)=>a+b,0);
 for(let i=0;i<left;i++)units[order[i]]++;
 return units.map(n=>n/10);
}
function drawFigure(views,noun,dataset){
 const ns="http://www.w3.org/2000/svg",width=960;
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
 const step=660/views.length, length=step-78, start=i=>287+i*step;
 const panels=["a   Size of the effect","b   What changes when one setting differs?","c   Which "+noun+" account for the assigned reads?"];
 let y=32;
 function title(t){label(14,y,t,19,"#16394e",true);y+=32}
 function drawRows(titleText,rows){
   if(!rows.length)return;
   title(titleText);
   views.forEach((v,i)=>{
     label(start(i),y,v.name,15,colors[i],true);
     for(const tick of [0,50,100])label(start(i)+tick*length/100-3,y+20,tick+"%",12,"#456272");
   });
   y+=45;
   for(const {name,series} of rows){
     const node=label(14,y+4,name);
     if(name.length>34){node.setAttribute("textLength","254");node.setAttribute("lengthAdjust","spacingAndGlyphs")}
     series.forEach((row,i)=>{
       const x=start(i);
       if(!row){label(x,y+5,"Unavailable");return}
       rect(x,y-6,length,12,"#edf3f6");
       rect(x,y-6,length*row.mean/100,12,colors[i]);
       row.values.forEach((v,j)=>shape("circle",{cx:x+length*v/100,cy:y+((j%5)-2)*1.55,r:3.4,stroke:"white","stroke-width":0.8,fill:"#112e40"}));
       label(x+length+9,y+5,percent(row.mean),14,colors[i],true);
     });
     y+=31;
   }
   y+=18;
 }
 drawRows(panels[0],Object.entries(comparisons).map(([key,name])=>({name,series:views.map(v=>v.a.get(key))})).filter(r=>r.series.some(Boolean)));
 const keys=[...new Set(views.flatMap(v=>[...v.b.keys()]))];
 const settings=keys.map(key=>({name:key,series:views.map(v=>v.b.get(key))})).sort((a,b)=>(b.series[0]?.mean||0)-(a.series[0]?.mean||0));
 drawRows(panels[1],settings);
 if(views.some(v=>v.categories.length)){
   title(panels[2]);
   for(const v of views){
     if(!v.categories.length)continue;
     label(14,y+5,v.name,14,"#183448",true);
     let x=287;
     const shares=splitPercent(v.categories);
     v.categories.forEach((bin,i)=>{
       const width=bin.pct*6.5;
       rect(x,y-13,width,24,colors[i]);
       if(width>54)label(x+width/2-19,y+4,shares[i]+"%",13,"white",true);
       x+=width;
     });
     y+=34;
   }
   [views.some(v=>v.coverage?.constant)?"Reported in every pipeline, sample variation larger or unchanged":"Reported in every pipeline, sample variation larger","Not reported separately in some pipelines, sample variation larger","Pipeline variation at least as large as sample variation"].forEach((t,i)=>{
     rect(14,y-12,13,13,colors[i]);label(36,y,t);
     views.forEach((v,j)=>{if(v.categories.length)label(619+j*165,y,(views.length>1?(j?"97%  ":"Exact  "):"")+splitPercent(v.categories)[i]+"% · n = "+v.categories[i].n,13,colors[i],true)});
     y+=24;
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
function results(d,pick){
 const info=report.summary.studies?.[d],base=p.figure?.[d],merged=p.merged_figure?.[d];
 const genus=d.endsWith(" · genus"), noun=genus?"genera":"sequences";
 const views=[];
 for(const [data,name] of [[base,genus?"Genus assignments":"Exact sequences"],[merged,"Similar sequences merged (97%)"]]){
   if(!data)continue;
   const a=new Map(), b=new Map();
   for(const r of data.points){
     if(r.panel==="a")a.set(r.key,r);
     else b.set(r.workflow+" · "+settingName(r.key),r);
   }
   views.push({...data,name,a,b});
 }
 const runs=pick("runs").filter(r=>r.role==="choice"), failed=runs.filter(r=>r.status==="failed").length,empty=runs.filter(r=>r.status==="empty").length;
 $("results").hidden=!info?.samples||!base?.points.length&&!base?.categories.length;
 $("designNote").textContent="";
 $("findingsPanel").hidden=true;
 $("limits").hidden=!info?.samples;
 if(!info?.samples)return;
 const units=info.blocked?info.units+" independent "+(info.units===1?"block":"blocks")+" as supplied":info.units+" sample units assumed independent (no blocks supplied)";
 const sampling=(p.sampling||[]).map(r=>r.analyzed);
 const range=(lo,hi)=>lo.toLocaleString("en-US")+(hi===lo?"":"–"+hi.toLocaleString("en-US"));
 const depth=sampling.length?range(Math.min(...sampling),Math.max(...sampling))+(report.settings.amplicon_length?" read pairs per sample":" reads per sample"):range(info.minimum,info.maximum)+" assigned reads per sample across pipelines";
 $("designNote").textContent=units+" · Sampling depth of "+depth+" · "+info.workflows.join(", ")+" · "+failed+" failed and "+empty+" empty main runs.";
 $("limitsText").textContent="These results describe only the "+info.samples+" samples and settings tested at a sampling depth of "+depth+". "+(info.blocked?"Independent units are the "+info.units+" supplied blocks. ":"Independence cannot be verified from sample names. ")+"Untested settings and excluded runs are outside this comparison. The results do not establish accuracy or effects in other studies.";
 for(const warning of report.summary.warnings.filter(x=>x.includes("Split-half calibration warning")&&info.workflows.some(w=>x.startsWith(w+" ·")))){
   $("limitsText").append(el("span"," "+warning));
 }
 if($("results").hidden)return;
 const settings=drawFigure(views,noun,d);
 const first=views[0].a, ref=["blocks","groups","samples","same"].find(k=>first.has(k)), key=first.has("workflows")?"workflows":"settings";
 const target={blocks:"blocks",groups:"groups",samples:"samples",same:"samples within the same block"}[ref];
 const subject=key==="workflows"?"between pipelines from different workflows":"between settings within a workflow";
 let lead="Estimated relative abundance in the samples and pipelines tested.";
 if(first.has(key)){
   const phrase=v=>percent(v.a.get(key).mean)+" "+subject+(ref?" versus "+percent(v.a.get(ref).mean)+" between "+target:"");
   lead="Estimated relative abundance differed by "+phrase(views[0])+(merged?" for exact sequences. After merging at 97%, we observed "+phrase(views[1])+".":".");
 }
 $("resultLead").textContent=lead;
 const paragraphs=[lead+" "+info.text.split(". ")[0].replace(/\.$/,"")+". The study included "+units+"."];
 for(const v of views){
   const values=Object.entries(comparisons).filter(([k])=>v.a.has(k)&&k!==key&&(!first.has(key)||k!==ref)).map(([k,t])=>percent(v.a.get(k).mean)+" "+(k==="reads"?"between separate read sets (approximate)":t.toLowerCase()));
   if(values.length)paragraphs.push(v.name+" — mean differences in estimated relative abundance were "+values.join(", ")+".");
 }
 if(settings.length)paragraphs.push("The largest mean differences when only one setting changed were "+settings.slice(0,3).map(r=>r.name+" ("+r.series.map(v=>v?percent(v.mean):"unavailable").join(" and ")+")").join(", ")+(merged?", in exact and merged order.":"."));
 else paragraphs.push("No finished pipeline pair differed in just one setting.");
 for(const v of views){
   if(!v.categories.length)continue;
   const c=v.coverage,total=v.categories.reduce((n,b)=>n+b.n,0), affected=v.categories[2];
   paragraphs.push(v.name+" — "+(c.every||0)+" of "+total+" "+(v===views[0]?noun:"clusters")+" were reported by every pipeline and held "+percent(c.every_pct||0)+" of assigned reads. Pipeline choice accounted for at least as much variation as sample differences for "+affected.n+" ("+percent(affected.pct)+" of assigned reads).");
 }
 if(merged&&base.coverage){
   const c=base.coverage;
   paragraphs.push("Of the sequences not reported separately in every pipeline, "+(c.merged||0)+" had another cluster member wherever missing and "+(c.not_found||0)+" were not found in at least one pipeline even after merging.");
 }
 $("mergingLimit").textContent=merged?"A cluster match is consistent with merging. It cannot establish where individual reads went. Merging can hide real differences between close relatives.":genus?"These comparisons use assigned genera.":"The 97% comparison requires shared DNA sequences and VSEARCH. Named features alone do not support merging.";
 const tested=!!report.settings.case;
 $("findingsPanel").hidden=!tested;
 if(tested){
   const findings=views.map(v=>{
     const f=v.findings;
     if(info.pipelines<2)return v.name+" — one finished pipeline cannot establish whether a finding holds across pipelines.";
     return v.name+" — "+(Object.keys(f).length? (f.all||0)+" retained direction and BH significance in every finished pipeline, "+(f.some||0)+" were significant in some, "+(f.none||0)+" in none, "+(f.reversed||0)+" reversed direction and "+(f.incomplete||0)+" had incomplete tests.":"No evaluable findings.");
   });
   $("conclusion").textContent=findings.join(" ");
   paragraphs.push(...findings);
 }else paragraphs.push("Findings were not tested.");
 paragraphs.push($("limitsText").textContent);
 $("paragraph").textContent=paragraphs.join("\n\n");
 const clauses=["Effect of pipeline choice on "+info.samples+" samples in "+d+". The study included "+units+"."];
 if(first.size)clauses.push("a, Difference in estimated relative abundance, measured as half the sum of absolute differences (0% identical, 100% no shared "+noun+"). Between workflows, we average distances between individual pipelines within each workflow pair, then weight workflow pairs equally. Within workflows, we average distances between distinct configurations.");
 if(first.has("reads"))clauses.push("Separate reads are approximated by the split-half difference divided by √2. This estimate may be too high.");
 if(settings.length)clauses.push("b, Mean difference when only one setting changes.");
 if(first.size||settings.length)clauses.push("Points represent samples or sample pairs averaged over eligible pipelines. Bars show means with equal weight per eligible workflow"+(info.blocked?" and per represented block or block pair.":" and per sample or sample pair."));
 if(base.categories.length)clauses.push("c, Assigned reads grouped by how "+noun+" varied across pipelines. Counts follow the order of the bars. "+(base.coverage.constant?"Sequences with no variation on either axis are grouped with stable sequences.":""));
 $("legend").textContent=clauses.join(" ");
 $("copyResults").textContent="Copy results";$("copyLegend").textContent="Copy legend";
 copyText("paragraph","copyResults");copyText("legend","copyLegend");
}
