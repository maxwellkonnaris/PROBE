// Matrix entries point to the same saved summaries used by the per-sample table.
// Sequential Blues, using the same stops in HTML and SVG.
const ramp=["#f7fbff","#deebf7","#c6dbef","#9ecae1","#6baed6","#4292c6","#2171b5","#08519c","#08306b"];
const stops=ramp.map(hex=>hex.slice(1).match(/../g).map(v=>parseInt(v,16)));
const matrixGray="#dedede";
const ratioText=x=>x===""?"—":Math.round(x*100)+"%";
const shareText=x=>x===""?"—":x.toFixed(1)+"%";
const depthText=x=>Math.round(x).toLocaleString("en-US");
function matrixColor(fraction){
 const t=Math.min(1,fraction)*(stops.length-1),i=Math.min(stops.length-2,Math.floor(t));
 const rgb=stops[i].map((v,j)=>Math.round(v+(stops[i+1][j]-v)*(t-i)));
 return "rgb("+rgb.join(", ")+")";
}
function indexSequences(data){
 const features=new Map();
 for(const [sample,rows] of Object.entries(data.samples)){
   for(const row of rows){
     const id=row[0];
     if(!features.has(id))features.set(id,new Map());
     features.get(id).set(sample,row);
   }
 }
 return features;
}
function matrixCell(row,metric,color,max){
 if(!row)return {text:"0",fill:matrixGray,ink:"#354654",split:false};
 const values=row[metric],value=values[color],fraction=max?value/max:0;
 const split=values[5].some(x=>x===0);
 return {text:amount(values[0],metric),fill:matrixColor(fraction),ink:fraction>=0.715?"white":"black",split};
}
function describeCell(sample,feature,row,metric,workflows){
 const [mean,sd,ratio,between,within,means]=row?.[metric]||[0,0,"","","",workflows.map(()=>0)];
 return [sampleName(sample)+" · "+feature,
   amount(mean,metric)+" ± "+amount(sd,metric)+"   ·   SD / mean "+ratioText(ratio),
   "Workflow "+shareText(between)+"   ·   Settings "+shareText(within),
   ...workflows.map((w,i)=>w+"  "+amount(means[i],metric)),
   ...(!row?["No pipeline reported this sequence in this sample."]:[])].join("\n");
}
function matrixSection(sets,choose){
 const grid=$("matrixGrid"),tip=$("matrixTip"),search=$("matrixSearch");
 const indexes=sets.map(s=>s&&indexSequences(s));
 function hide(){tip.hidden=true}
 grid.onscroll=hide;
 function draw(){
   hide();
   const view=Number($("matrixView").value),metric=Number($("matrixMetric").value),color=Number($("matrixColor").value);
   const data=sets[view],ids=Object.keys(data.samples),dense=ids.length>30,index=indexes[view];
   const term=search.value.trim().toLowerCase(),sortSD=$("matrixSort").value==="sd";
   const candidates=[];
   for(const [feature,cells] of index){
     if(!feature.toLowerCase().includes(term))continue;
     let score=0;
     for(const row of cells.values())score=sortSD?Math.max(score,row[metric][1]):score+row[metric][0];
     candidates.push({feature,cells,score});
   }
   // All rows have the same sample denominator, including implicit zeroes.
   candidates.sort((a,b)=>b.score-a.score||a.feature.localeCompare(b.feature));
   const shown=candidates.slice(0,Number($("matrixLimit").value));
   let max=color===2?1:0;
   if(color===1)for(const {cells} of shown)for(const r of cells.values())max=Math.max(max,r[metric][1]);
   const count=shown.length+" of "+index.size+" sequences · "+ids.length+(ids.length===1?" sample":" samples");
   $("matrixCount").textContent=count+(dense?" · Hover or tap for values":"");
   const scale=color===2?"SD / mean":"SD",end=color===2?"100%+":amount(max,metric);
   const rampBar=el("i");rampBar.style.background=max?"linear-gradient(90deg,"+ramp.join(",")+")":ramp[0];
   $("matrixScale").replaceChildren(el("strong",scale), "0",rampBar,end);
   grid.classList.toggle("dense",dense);
   grid.classList.toggle("vertical",ids.length>6);
   const matrix=el("table"),head=matrix.createTHead().insertRow(),body=matrix.createTBody();
   head.append(el("th","Sequence"));
   for(const id of ids){
     const h=el("th",sampleName(id));h.scope="col";head.append(h);
   }
   for(const entry of shown){
     const tr=body.insertRow(),label=el("th",entry.feature);
     label.scope="row";label.title=entry.feature;
     if(entry.feature.length>32)label.textContent=body.rows.length+". "+entry.feature.slice(0,6)+"…"+entry.feature.slice(-5);
     tr.append(label);
     entry.display=ids.map(id=>{
       const cell=matrixCell(entry.cells.get(id),metric,color,max);
       const td=tr.insertCell(),text=(dense?"":cell.text)+(cell.split?"*":"");
       td.style.backgroundColor=cell.fill;td.style.color=cell.ink;
       const button=el("button",text);
       button.setAttribute("aria-label",sampleName(id)+" · "+entry.feature+" · "+cell.text);
       td.append(button);
       return {...cell,text};
     });
   }
   $("matrixMissing").hidden=!shown.some(entry=>entry.cells.size<ids.length);
   grid.replaceChildren(shown.length?matrix:el("p","No sequences match this search."));
   grid.scrollTop=0;grid.scrollLeft=0;
   function inspect(event){
     const button=event.target.closest("button");
     if(!button)return;
     const td=button.parentNode,entry=shown[td.parentNode.sectionRowIndex],id=ids[td.cellIndex-1];
     const info=describeCell(id,entry.feature,entry.cells.get(id),metric,data.workflows);
     if(event.type==="click"){
       hide();
       grid.querySelector("[aria-pressed]")?.removeAttribute("aria-pressed");
       button.setAttribute("aria-pressed","true");
       choose(id,entry.feature,info);
       return;
     }
     const box=button.getBoundingClientRect();
     tip.textContent=info;tip.hidden=false;
     window.addEventListener("scroll",hide,{once:true});
     tip.style.left=Math.max(6,Math.min(innerWidth-tip.offsetWidth-8,box.left))+"px";
     tip.style.top=Math.max(6,box.bottom+tip.offsetHeight+10>innerHeight?box.top-tip.offsetHeight-6:box.bottom+6)+"px";
   }
   grid.onmouseover=grid.onfocusin=grid.onclick=inspect;
   grid.onmouseout=grid.onfocusout=hide;
   $("saveMatrix").disabled=!shown.length;
   $("saveMatrix").onclick=()=>downloadMatrix(ids.map(sampleName),shown,dense,scale,end,max);
 }
 for(const id of ["matrixLimit","matrixColor","matrixSort"])$(id).onchange=draw;
 search.oninput=draw;
 return {draw,indexes};
}
function downloadMatrix(names,rows,dense,scale,end,max){
 const ns="http://www.w3.org/2000/svg",svg=document.createElementNS(ns,"svg");
 const canvas=document.createElement("canvas").getContext("2d");canvas.font="14px Arial";
 const measure=s=>Math.ceil(canvas.measureText(s).width);
 const left=Math.max(155,...rows.map(r=>measure(r.feature)+36));
 const step=dense?29:Math.max(58,...rows.flatMap(row=>row.display.map(cell=>measure(cell.text)+12)));
 const top=95+names.reduce((v,n)=>Math.max(v,measure(n)),0),bottom=top+rows.length*30;
 const width=Math.max(680,left+names.length*step+22);
 function add(tag,attrs,text){
   const n=document.createElementNS(ns,tag);
   for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
   if(text!==undefined)n.textContent=text;
   svg.append(n);return n;
 }
 const label=(x,y,text,fill="#16394e",anchor="start",size=14)=>add("text",{x,y,fill,"text-anchor":anchor,"font-size":size,"font-family":"Arial, sans-serif"},text);
 svg.setAttribute("width",width);svg.setAttribute("height",bottom+64);
 svg.setAttribute("viewBox","0 0 "+width+" "+(bottom+64));
 add("rect",{width,height:bottom+64,fill:"white"});
 label(16,26,"All samples at a glance","#17212c","start",20).setAttribute("font-weight","bold");
 label(16,51,$("matrixMetric").selectedOptions[0].text+" · "+$("matrixView").selectedOptions[0].text+" · "+names.length+(names.length===1?" sample":" samples"));
 label(16,76,scale+"   0");
 const gradient=add("linearGradient",{id:"sd-ramp"});
 ramp.forEach((color,i)=>gradient.append(add("stop",{offset:i/(ramp.length-1),"stop-color":color})));
 add("rect",{x:132,y:65,width:120,height:11,fill:max?"url(#sd-ramp)":ramp[0]});
 label(263,76,end);
 names.forEach((name,i)=>{
   const x=left+(i+.5)*step+4,y=top-10;
   label(x,y,name).setAttribute("transform","rotate(-90 "+x+" "+y+")");
 });
 rows.forEach(({feature,display},j)=>{
   const y=top+j*30;
   label(16,y+20,feature);
   display.forEach((cell,i)=>{
     const x=left+i*step;
     add("rect",{x,y,width:step-1,height:29,fill:cell.fill});
     if(cell.text)label(x+step/2,y+20,cell.text,cell.ink,"middle",13);
   });
 });
 label(16,bottom+24,$("matrixFoot").textContent);
 label(16,bottom+44,"Gray = no pipeline reported this sequence in this sample.");
 const link=el("a");link.download="probe-matrix.svg";
 link.href=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)],{type:"image/svg+xml"}));
 link.click();setTimeout(()=>URL.revokeObjectURL(link.href),1000);
}
