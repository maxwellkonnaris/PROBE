function uncertaintyView(dataset){
 const views=p.uncertainty,root=$("uncertainty");
 root.hidden=!views?.exact?.[dataset];
 if(root.hidden)return;
 const resolution=$("uResolution"),mode=$("uMode"),sample=$("uSample"),search=$("uSearch"),feature=$("uFeature");
 const slider=$("uMultiplier"),plot=$("uPlot"),stage=$("uStage");
 resolution.options[0].disabled=!views.merged?.[dataset];
 resolution.value=resolution.options[0].disabled?"exact":"merged";
 mode.value=views.exact[dataset].effects?"effect":"abundance";
 const steps=["One pipeline","All pipelines","Error of each pipeline","Full range","Sources of uncertainty","Projection"];
 const colors=["#285c83","#60a5bd","#8562a6","#cc611b","#368270"];
 const sum=xs=>xs.reduce((a,b)=>a+b,0);
 const workflow=$("uWorkflow"),setting=$("uSetting");
 const plain=k=>({trunc_q:"quality cutoff",min_fold:"parent abundance ratio",maxhomop:"homopolymer limit",maxambig:"ambiguous base limit",cut:"cut length",identity:"identity"}[k]||settingName(k).toLowerCase());
 function describe(i){
   const [run,w,std]=runs[i],{values,changes}=view.labels[i];
   const diffs=changes.map(k=>plain(k)+" "+values[k]);
   const label=w+" · "+(std?"standard":diffs.slice(0,2).join(", ")||"settings unavailable")+(diffs.length>2?" +"+(diffs.length-2)+" more":"");
   const tip=w+" · "+Object.keys(values).map(k=>plain(k)+" "+values[k]).join(", ")+" · "+run;
   return {label,tip,marked:std};
 }
 function levels(w,k){
   return [...new Set(view.labels.flatMap(({values},i)=>runs[i][1]===w?[values[k]]:[]))];
 }
 function varied(w){
   return Object.keys(view.labels[runs.findIndex(r=>r[1]===w)].values).filter(k=>levels(w,k).length>1);
 }
 function settingsMenu(){
   setting.replaceChildren(new Option("None",""),...varied(workflow.value).map(k=>new Option(plain(k),k)));
   setting.disabled=setting.options.length===1;
 }
 const decimal=x=>Number(x.toPrecision(3)).toString();
 let step=0,view,panel,runs,stats,effect,names,parts,order,sort,direction;
 const format=x=>x===""?"—":effect?decimal(x):decimal(100*x)+"%";
 const interval=(a,b)=>a===""?"—":format(a)+" to "+format(b);
 function shares(s,m=1){
   const v=s.slice(3,8);
   v[0]/=m;v[1]/=m;
   const total=sum(v);
   return s[8]<2||!total?null:v.map(x=>100*x/total);
 }
 function abundancePoints(j){
   const {counts,depths}=view.samples[sample.value],hits=counts[j];
   const values=new Array(runs.length).fill(0);
   for(let k=0;k<hits.length;k+=2)values[hits[k]]=hits[k+1];
   return depths.map((n,i)=>{
     const v=values[i]/n,z=1.959963984540054,k=z*z/n;
     const h=z*Math.sqrt((v*(1-v)+k/4)/n);
     return [v,v===0?0:(v+k/2-h)/(1+k),v===1?1:(v+k/2+h)/(1+k),0,v*(1-v)/n,0];
   });
 }
 function resetView(){
   view=views[resolution.value][dataset];runs=view.runs;
   const workflows=[...new Set(runs.map(r=>r[1]))].filter(w=>varied(w).length);
   workflow.replaceChildren(...workflows.map(w=>new Option(w,w)));
   if(workflows.length)settingsMenu();else setting.replaceChildren();
   mode.options[0].disabled=!view.effects;
   if(!view.effects)mode.value="abundance";
   const prior=sample.value;
   sample.replaceChildren(...Object.keys(view.samples).map(s=>new Option(sampleName(s),s)));
   if(Object.hasOwn(view.samples,prior))sample.value=prior;
   resetMeasure();
 }
 function resetMeasure(){
   effect=mode.value==="effect";
   sample.parentElement.hidden=effect;
   names=effect?["Biological samples","Counts","Scale","Workflows","Settings"]:["","Read sampling","","Workflows","Settings"];
   parts=effect?[0,1,2,3,4]:[1,3,4];
   panel=effect?view.effects:view.samples[sample.value];
   stats=panel.stats;
   order=stats.map((_,i)=>i);
   const initial=effect?(order.find(i=>stats[i][9]>0&&stats[i][9]<stats[i][8])??order.find(i=>stats[i][8]>=2)??order.find(i=>stats[i][8])??order[0]):0;
   sort=-1; direction=1; step=0; slider.value=1;search.value="";
   filter(initial);
   const {complete,total,valid,medians,found,exclude}=panel.summary;
   const prefix=resolution.value==="merged"?"merged_":"";
   const count=Object.keys(view.samples).length;
   $("uShowing").textContent="Showing "+stats.length+" of "+total+" features. All features are in "+prefix+(effect?"effect":"abundance")+"_uncertainty.tsv."+
     (!effect&&count<view.sampleTotal?" Showing "+count+" of "+view.sampleTotal+" samples.":"");
   $("uSummary").textContent=(effect?exclude+" of "+complete+" complete ranges exclude zero"+(complete<total?" ("+(total-complete)+" incomplete)":"")+". ":
     sampleName(sample.value)+" · "+found+" of "+total+" features found by every pipeline in this sample. ")+
     (valid?"Median shares across "+valid+" complete features: "+parts.map(k=>names[k].toLowerCase()+" "+pct(medians[k])).join(", ")+".":"No complete features with defined shares.");
   $("uLimits").textContent=(effect?report.settings.case+" minus "+report.settings.control+". "+
     (report.settings.da_draws<1000?"Interval endpoints are approximate with "+report.settings.da_draws+" draws. ":""):
     "Read sampling treats reads as independent draws, so it is a minimum. Scale and biological variation are excluded. ")+
     "Intervals are per feature and are not adjusted for testing many features.";
   drawTable();
 }
 function filter(preferred){
   const query=search.value.trim().toLowerCase();
   const ids=order.filter(i=>sequenceLabel(panel.features[i]).toLowerCase().includes(query));
   feature.replaceChildren(...ids.map(i=>new Option(sequenceLabel(panel.features[i]),i)));
   if(ids.includes(preferred))feature.value=preferred;
   feature.disabled=!ids.length;
   stage.hidden=!ids.length;
   if(!ids.length){feature.add(new Option("No matching feature",""));return}
   draw();
 }
 function drawTable(){
   const headers=["Feature",effect?"Effect":"Abundance","Full range",...parts.map(k=>names[k]+" (%)"),"Pipelines with estimate"];
   const records=order.map(j=>{
     const s=stats[j],a=shares(s);
     return {j,values:[sequenceLabel(panel.features[j]),s[0],s[1],...parts.map(k=>a?a[k]:""),s[8]]};
   });
   if(sort>=0)records.sort((a,b)=>{
     const x=a.values[sort],y=b.values[sort];
     return x===y?0:x===""?1:y===""?-1:direction*(sort?x-y:x.localeCompare(y));
   });
   const box=$("uTable");
   table(box,headers,records.map(({j,values})=>{
     const s=stats[j],link=el("button",values[0]),partial=s[8]<runs.length;
     link.title=values[0];
     link.onclick=()=>{search.value="";filter(j);feature.focus()};
     return [link,format(s[0]),interval(s[1],s[2])+(partial?" · incomplete":""),
       ...values.slice(3,-1).map(x=>x===""?"—":x.toFixed(1)+(partial?"*":"")),s[8]+"/"+runs.length];
   }));
   box.querySelectorAll("th").forEach((th,k)=>{
     const button=el("button",headers[k]+(sort===k?(direction>0?" ↑":" ↓"):""));
     button.onclick=()=>{direction=sort===k?-direction:(k===0?1:-1);sort=k;drawTable();box.querySelectorAll("th button")[k].focus()};
     th.setAttribute("aria-sort",sort===k?(direction>0?"ascending":"descending"):"none");
     th.replaceChildren(button);
   });
   box.querySelectorAll("tbody tr").forEach((tr,i)=>{tr.dataset.feature=records[i].j;tr.setAttribute("aria-current",String(tr.dataset.feature===feature.value))});
   if(stats.some(s=>s[8]<runs.length))box.append(el("small","* Incomplete shares use pipelines with estimates only."));
 }
 function forest(rows,extent){
   const a=Math.min(...extent.map(r=>Math.min(r[1],r[0]))),b=Math.max(...extent.map(r=>Math.max(r[2],r[0])));
   const pad=(b-a||1)*.06;
   const lo=effect?a-pad:Math.max(0,a-pad),hi=effect?b+pad:Math.min(1,b+pad);
   const pos=x=>100*(x-lo)/(hi-lo);
   const line=(name,value,tip,badge)=>{
     const row=el("div"),track=el("div");
     row.className="uLine";track.className="uTrack";
     const title=el("span",name);
     if(badge)title.append(el("b",badge));
     if(tip){
       title.className="uLabel";title.tabIndex=0;title.title=tip;title.setAttribute("aria-label",tip);
       title.append(el("small",tip));
     }
     row.append(title,track,el("span",value));plot.append(row);return track;
   };
   const ticks=line("","");ticks.classList.add("uTicks");
   const rough=(hi-lo)/(plot.clientWidth<520?3:5),unit=10**Math.floor(Math.log10(rough));
   const delta=([1,2,2.5,5,10].find(x=>x*unit>=rough)||10)*unit;
   for(let k=Math.ceil(lo/delta),limit=0;k<=Math.floor(hi/delta)&&limit<10;k++,limit++){
     const tick=el("span",format(k*delta));tick.style.left=pos(k*delta)+"%";ticks.append(tick);
   }
   const axis=el("div");axis.className="uLine uAxis";
   axis.append(el("span"),el("strong",effect?"Log2 fold change":"Estimated relative abundance"));plot.prepend(axis);
   for(const {label,point,marked,tip,badge,tint} of rows){
     if(!Array.isArray(point)){line(label,point,tip,badge);continue}
     const [v,l,h]=point;
     const track=line(label,format(v)+"  ["+format(l)+", "+format(h)+"]",tip,badge);
     const svg=svgNode(track,"svg",{"aria-hidden":"true"});
     const color=tint||(marked?"#bd551d":"#286889");
     svgNode(svg,"line",{x1:pos(l)+"%",x2:pos(h)+"%",y1:12,y2:12,stroke:color,"stroke-width":2});
     if(marked)svgNode(svg,"rect",{x:pos(v)+"%",y:8,width:8,height:8,transform:"translate(-4,0)",fill:color});
     else svgNode(svg,"circle",{cx:pos(v)+"%",cy:12,r:4,fill:color});
   }
 }
 function draw(){
   if(feature.disabled)return;
   const j=Number(feature.value),s=stats[j],n=s[8],missing=runs.length-n;
   const m=step===5?Number(slider.value):1;
   const base=effect?view.effects.estimates[j]:abundancePoints(j);
   const projected=base.map(x=>{
     if(!Array.isArray(x)||m===1)return x;
     const [v,l,h,a,b,c]=x;
     const factor=a+b+c?Math.sqrt(((a+b)/m+c)/(a+b+c)):effect?1:1/Math.sqrt(m);
     return [v,v+(l-v)*factor,v+(h-v)*factor];
   });
   $("uColorControls").hidden=step!==1||!workflow.options.length;
   const key=step===1?setting.value:"",levelsHere=key?levels(workflow.value,key):[];
   const rows=runs.map(([,w],i)=>{
     const row={...describe(i),point:projected[i]};
     if(key){
       row.tint="#87929a";
       if(workflow.value===w){
         const value=view.labels[i].values[key];
         row.tint=colors[levelsHere.indexOf(value)%colors.length];
         row.badge=plain(key)+" "+value;
       }
     }
     return row;
   }).sort((a,b)=>a.label.localeCompare(b.label,undefined,{numeric:true}));
   const points=projected.filter(Array.isArray);
   const found=effect?0:base.filter(x=>x[0]>0).length;
   const first=runs.findIndex((r,i)=>r[2]&&Array.isArray(base[i])&&(effect||base[i][0]>0));
   const chosen=first>=0?first:base.findIndex(x=>Array.isArray(x)&&(effect||x[0]>0));
   const selected=chosen>=0?chosen:base.findIndex(Array.isArray);
   const low=Math.min(...points.map(x=>x[1])),high=Math.max(...points.map(x=>x[2]));
   const part=shares(s,m),coverage=n+" of "+runs.length+" pipelines";
   const incomplete=missing?"Incomplete · "+coverage+". ":"";
   const magnitude=effect?"Log2 fold change":"Estimated relative abundance";
   const projectedText="Projection · "+m+"× "+(effect?"biological samples":"sampling depth");
   $("uBack").disabled=step===0;$("uNext").disabled=step===5;
   $("uStep").textContent=(step+1)+" / 6   "+steps[step];
   $("uProjection").hidden=step!==5;
   $("uScaleLabel").textContent=effect?"Biological samples":"Sampling depth";
   $("uFactor").textContent=m+"×";
   plot.replaceChildren();plot.scrollTop=0;
   let caption=effect?"95% intervals from ALDEx3 draws.":"95% Wilson intervals.";
   let text="";
   if(!n){
     text="No estimate in "+runs.length+" finished pipelines.";
     caption="";
     for(const r of rows){
       const label=el("span",r.label);label.className="uLabel";label.tabIndex=0;label.title=r.tip;
       label.append(el("small",r.tip));const line=el("p");line.append(label," · "+r.point);plot.append(line);
     }
   }else if(step===0){
     const chosenRun=describe(selected),x=projected[selected];
     text=(first>=0?"":(effect?"No standard estimate available. ":"No standard pipeline detected this feature. "))+chosenRun.label+" · "+magnitude+" "+format(x[0])+", 95% interval "+interval(x[1],x[2])+".";
     forest([{...chosenRun,point:x}],points);
   }else if(step===4){
     if(!part){text=incomplete+(n<2?"At least two estimates are needed for shares.":"No variation across the measured parts.");caption=""}
     else{
       const bar=el("div"),key=el("div");bar.className="uStack";key.className="uKey";
       for(const k of parts){
         const seg=el("span"),item=el("span"),swatch=el("i");
         seg.style.background=swatch.style.background=colors[k];seg.style.width=part[k]+"%";
         seg.title=names[k]+" "+pct(part[k]);item.append(swatch,seg.title);key.append(item);bar.append(seg);
       }
       plot.append(bar,key);
       const half=1.96*Math.sqrt(sum(s.slice(3,8)));
       text=incomplete+"Approximate combined interval "+interval(s[0]-half,s[0]+half)+". It describes the tested pipelines and is not guaranteed to contain the true value.";
       caption="Preprocessing "+pct(part[3]+part[4])+" · workflows and settings.";
     }
   }else{
     if(step===1){
       text=effect?"Estimates in "+coverage+". "+s[9]+(s[9]===1?" interval excludes zero.":" intervals exclude zero."):found+" of "+runs.length+" pipelines found this feature in this sample.";
       caption+=" Squares mark standard settings.";
     }else if(step===2){
       text="Pipeline estimate = true "+(effect?"effect":"relative abundance")+" + error of that pipeline + sampling error. The true value is unknown, so only disagreement between pipelines is measured and an error shared by all pipelines cannot be seen.";
       caption=coverage+" · estimates "+interval(Math.min(...points.map(x=>x[0])),Math.max(...points.map(x=>x[0])))+".";
     }else if(step===3){
       text=(missing?"Incomplete range ("+coverage+")":"Full range")+" · "+interval(low,high)+". If at least one of these pipelines has no error of its own for this feature, and its interval is valid, this range contains the true value at least 95% of the time.";
     }else{
       const pre=s[6]+s[7],ratio=pre?(s[3]+s[4])/pre:null;
       text=incomplete+projectedText+" · range "+interval(low,high)+".";
       const sampling=part? " Sampling share "+pct(part[0]+part[1])+".":"";
       text+=sampling;
       caption=(effect?"Pipeline estimates, preprocessing and scale stay fixed.":"Pipeline proportions and preprocessing stay fixed.")+(ratio===null?"":" Sampling and preprocessing are equal at "+decimal(ratio)+"×.");
     }
     if(step>=3)rows.push({label:missing?"Available range":"Full range",point:[s[0],low,high]});
     forest(rows,base.filter(Array.isArray));
   }
   if(step===4&&effect){
     const {common,percent,workflows}=panel.shift;
     if(common<10){
       plot.append(el("p","Shared shift unavailable. "+common+" features have estimates in every finished main pipeline. At least 10 are required."));
     }else{
       if(n)plot.append(el("p","Preprocessing variance "+decimal(s[6]+s[7])+". After removing the shift shared by all features: "+decimal(s[10])+"."));
       const box=el("div");plot.append(box);
       table(box,["Workflow","Mean shift (log2)"],workflows.map(([w,v])=>[w,decimal(v)]));
       plot.append(el("p",common+" shared features. "+(percent===""?"The mean preprocessing variance is zero.":"Shift variance is "+decimal(percent)+"% of their mean preprocessing variance.")));
       plot.append(el("small","Reference interpretation (assumption). This shift comes from the reference ALDEx3 uses, not from this feature. It overlaps with what the scale part is meant to cover."));
     }
   }
   $("uText").textContent=text;$("uCaption").textContent=caption;
   const grid=$("uTable");
   grid.querySelector('tr[aria-current="true"]')?.setAttribute("aria-current","false");
   grid.querySelector('tr[data-feature="'+j+'"]')?.setAttribute("aria-current","true");
 }
 $("uNext").onclick=()=>{step=Math.min(5,step+1);draw()};
 $("uBack").onclick=()=>{step=Math.max(0,step-1);draw()};
 workflow.onchange=()=>{settingsMenu();draw()};setting.onchange=draw;
 slider.oninput=draw;feature.onchange=draw;search.oninput=()=>filter(Number(feature.value));
 resolution.onchange=resetView;mode.onchange=sample.onchange=resetMeasure;
 resetView();
}
