function taxonomyView(dataset){
 const info=p.taxonomy?.[dataset],root=$("taxonomy");
 root.hidden=!info;
 if(!info)return;
 $("taxNotice").textContent=info.note||"";
 $("taxContent").hidden=!!info.note;
 if(info.note)return;
 const rank=$("taxRank"),cut=$("taxCut"),pair=$("taxPair"),search=$("taxSearch");
 const labels=["Workflows","Settings","Database","Cutoff","Combined"];
 const palette=["#22577a","#6eacc5","#c56321","#e7bb67","#726093"];
 const percent=x=>x>0&&x<.1?"<0.1%":x.toFixed(1)+"%";
 rank.value="genus";
 cut.replaceChildren(...[50,80].map(n=>new Option(n+(n===info.standard?" · standard":""),n)));
 cut.value=info.standard;
 $("taxKey").replaceChildren(...labels.map((name,i)=>{
   const item=el("span"),swatch=el("i");swatch.style.background=palette[i];item.append(swatch,name);return item;
 }));
 function draw(){
   const view=info.ranks[rank.value],dbs=view.databases[cut.value],pairs=view.pairs[cut.value];
   const plural={genus:"Genera",family:"Families",phylum:"Phyla"}[rank.value];
   const single=rank.selectedOptions[0].text;
   table($("taxSummary"),["Database","Release","Reads classified to "+rank.value,plural+" found"],
     dbs.map(([db,pct,n])=>[db,info.releases[db],percent(pct),n]));
   $("taxPairPanel").hidden=!pairs.length;
   const last=pair.selectedIndex;
   pair.replaceChildren(...pairs.map(([a,b],i)=>new Option(a+" vs "+b,i)));
   if(last>=0&&last<pairs.length)pair.selectedIndex=last;
   pair.onchange=()=>{
     if(!pairs.length)return;
     const [,,rows,changed]=pairs[pair.selectedIndex];
     table($("taxGroups"),["Group","Sequences","Share of reads"],rows.map(([g,n,pct])=>[g,n,percent(pct)]));
     $("taxChanged").textContent="Reads assigned differently within the same pipeline · "+percent(changed);
   };
   pair.onchange();
   const bars=$("taxBars");bars.replaceChildren();
   for(const [name,,parts] of view.rows.filter(r=>r[0]!=="Unclassified").slice(0,20)){
     const row=el("div"),bar=el("div");bar.className="uStack";
     const text=parts.length?parts.map((x,i)=>labels[i]+" "+percent(x)).join(", "):"No variation";
     bar.tabIndex=0;bar.title=text;bar.setAttribute("aria-label",name+" · "+text);
     for(const [i,x] of parts.entries()){
       const bit=el("span");bit.style.width=x+"%";bit.style.background=palette[i];bar.append(bit);
     }
     if(!parts.length)bar.textContent=text;
     row.append(el("span",name),bar);bars.append(row);
   }
   $("taxBarNote").textContent="Up to 20 most abundant "+plural.toLowerCase()+". Share of mean within-sample variance in estimated relative abundance across pipelines, databases and both cutoffs. Combined = pipeline × taxonomy.";
   const find=view.findings,grouped=!!find.all,box=$("taxTable");
   function list(){
     const query=search.value.toLowerCase().trim();
     const which=cut.value==="50"?0:1;
     const shown=view.rows.filter(([name,,,details])=>name.toLowerCase().includes(query)||
       details[which][1].some(names=>(info.features?Object.keys(names):names).some(n=>n.toLowerCase().includes(query))));
     const total=view.total??view.rows.length;
     $("taxCount").textContent=shown.length+" of "+total+" rows · "+rank.value+"_presence.tsv"+
       (!info.features?" · Sequence lists in taxonomy_assignments.tsv":"")+
       (grouped?" · "+find.case+" minus "+find.control+" · BH q < 0.05, same direction":find.unavailable?" · "+find.unavailable:"");
     const headings=[single,"Mean abundance","Presence",...labels.map(x=>x+" (%)")];
     if(grouped)headings.push("All databases (pipelines)","All pipelines and databases","Both cutoffs");
     table(box,headings,shown.map(([name,mean,parts,details])=>{
       const button=el("button",name);button.setAttribute("aria-expanded","false");
       return [button,percent(mean),details[which][0],...labels.map((_,k)=>parts.length?parts[k].toFixed(1):"—"),
         ...(grouped?[Object.hasOwn(find.all,name)?find.per_run[cut.value][name]+"/"+find.total:"—",Object.hasOwn(find.all,name)?find.by_cut[cut.value][name]:"—",Object.hasOwn(find.all,name)?find.all[name]:"—"]:[])];
     }));
     box.querySelectorAll("tbody tr").forEach((row,i)=>{
       row.onclick=()=>{
         const button=row.querySelector("button"),open=button.getAttribute("aria-expanded")==="true";
         button.setAttribute("aria-expanded",String(!open));
         if(open){row.nextElementSibling.remove();return}
         const detail=el("tr"),cell=detail.insertCell();cell.colSpan=headings.length;
         cell.className="taxDetail";
         shown[i][3][which][1].forEach((members,j)=>{
           const names=info.features?Object.keys(members):members;
           cell.append(el("strong",dbs[j][0]+" · "+(names.join(", ")||"—")));
           if(info.features)for(const name of names){
             for(const id of members[name])cell.append(el("div",info.features[id]));
           }
           cell.append(el("br"));
         });
         row.after(detail);
       };
     });
   }
   search.oninput=list;list();
 }
 rank.onchange=()=>{search.value="";draw()};cut.onchange=draw;
 search.value="";draw();
}
