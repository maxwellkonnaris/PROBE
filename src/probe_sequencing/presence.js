function presenceView(dataset) {
 const warnings=$("comparisonWarnings");
 warnings.replaceChildren();
 for(const msg of report.summary.warnings){
   if(msg.startsWith(dataset+" · ") && (msg.includes("cannot be compared with other workflows") || msg.includes("DADA2 cut length was not varied") || msg.includes("DADA2 uses median lengths"))){
     const line=el("p",msg); line.className="warn"; warnings.append(line);
   }
 }
 warnings.hidden=!warnings.childElementCount;
 const views=p.presence?.[dataset];
 $("presence").hidden=!views?.exact&&!views?.merged;
 if($("presence").hidden)return;
 const resolution=$("presenceResolution"),version=$("presenceVersion");
 const search=$("presenceSearch"),group=$("presenceGroup"),yes=$("presenceFound"),no=$("presenceAbsent");
 resolution.options[0].disabled=!views.merged;
 resolution.options[1].disabled=!views.exact;
 resolution.value=views.merged?"merged":"exact";
 $("presenceNote").textContent=(views.merged?"":"97% comparison unavailable. ")+
   "OTU methods group similar sequences on purpose, so exact sequences show more differences."+
   (views.merged?" A 97% group centre requires at least two reads across samples in one main pipeline. Unmatched sequences keep their own group.":"");
 function draw(){
   const data=views[resolution.value], names=data.workflows;
   const eligible=names.filter((w,i)=>data.finished[i]);
   const missing=data.unavailable.map((values,i)=>values.some(Boolean)?
     names[i]+": "+values[0]+" not comparable, "+values[1]+" not run, "+values[2]+" failed":"").filter(Boolean);
   $("presenceStatus").textContent=["Found / finished. Select a feature for settings and read destinations.",...missing].join(" ");
   const options=(menu,items)=>menu.replaceChildren(new Option("All",""),...items.map(x=>new Option(x,x)));
   options(group,[...new Set(data.features.map(r=>r[1]))].sort());
   options(yes,eligible); options(no,eligible);
   search.value="";
   for(const option of version.options)option.disabled=!data.summary.some(r=>r[0]===option.value);
   version.value=version.options[0].disabled?"standard":"any";
   if(version.value==="standard")$("presenceStatus").textContent="No main pipeline reached one read for any feature in a single sample.";
   function summary(){
     const source=data.summary.filter(r=>r[0]===version.value);
     const groups=source.filter(r=>r[1]==="group").sort((a,b)=>b[3]-a[3]);
     table($("presenceGroups"),["Group","Features","Share of reads"],groups.map(r=>[r[2],r[3],pct(r[4])]));
     const combos=source.filter(r=>r[1]==="combination").sort((a,b)=>b[3]-a[3]);
     const chart=$("presenceBars"),total=combos.reduce((s,r)=>s+r[3],0);
     chart.replaceChildren(el("strong","Workflows"),el("strong","Features"),el("strong","Share of reads"));
     for(const [,,label,n,share] of combos){
       chart.append(el("span",label));
       for(const [value,width] of [[n,100*n/total],[pct(share),share]]){
         const bar=el("i"),cell=el("span",value);
         bar.style.width=width+"%";cell.append(bar);chart.append(cell);
       }
     }
   }
   version.onchange=summary;summary();
   let sort=2,sign=-1;
   function rows(){
     const query=search.value.trim().toLowerCase();
     const present=names.indexOf(yes.value),absent=names.indexOf(no.value);
     const shown=data.features.filter(r=>sequenceLabel(r[0]).toLowerCase().includes(query) &&
       (!group.value||r[1]===group.value) && (present<0||r[3][present]>0) && (absent<0||r[3][absent]===0));
     const value=r=>sort<3?r[sort]:r[3][sort-3];
     shown.sort((a,b)=>sign*(sort<2?value(a).localeCompare(value(b)):value(a)-value(b))||a[0].localeCompare(b[0]));
     $("presenceCount").textContent="Showing "+shown.length+" of "+(data.total??data.features.length)+" features. All features are in "+(resolution.value==="merged"?"merged_":"")+"feature_presence.tsv.";
     const box=$("presenceRows"),labels=["Feature","Group","Share of reads",...names];
     table(box,labels,shown.map(r=>[r[0],r[1],pct(r[2]),...r[3].map((n,i)=>data.finished[i]?n+"/"+data.finished[i]:"—")]));
     box.querySelectorAll("th").forEach((th,i)=>{
       const button=el("button",labels[i]+(sort===i?(sign>0?" ↑":" ↓"):""));
       button.onclick=()=>{sign=i===sort?-sign:(i<2?1:-1);sort=i;rows()};
       th.setAttribute("aria-sort",sort!==i?"none":sign>0?"ascending":"descending");
       th.replaceChildren(button);
     });
     box.querySelectorAll("tbody tr").forEach((tr,i)=>{
       tr.tabIndex=0;tr.setAttribute("aria-expanded","false");
       tr.onclick=()=>{
         const open=tr.getAttribute("aria-expanded")==="true";
         tr.setAttribute("aria-expanded",String(!open));
         if(open){tr.nextElementSibling.remove();return}
         const [,,,,settings,fate,finding,cause]=shown[i];
         const detail=el("tr"),cell=detail.insertCell();
         detail.className="expanded";cell.colSpan=labels.length;
         cell.textContent=sequenceLabel([cause,"Settings: "+(settings||"No recorded one-setting change"),
           "Reads: "+(fate||"No disappearance"),finding?"Finding: "+finding:""].filter(Boolean).join("\n"));
         tr.after(detail);
       };
       tr.onkeydown=e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();tr.click()}};
     });
   }
   search.oninput=rows;
   for(const menu of [group,yes,no])menu.onchange=rows;
   rows();
 }
 resolution.onchange=draw;draw();
}
