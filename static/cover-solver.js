(function installSolver(root,patterns,G){
"use strict";
const {add,sub,mul,dot,cross,d2,area,centroid,bounds,edges}=G, TAU=2*Math.PI;
let seed=123456789;
const rand=()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)/4294967296);
const shuffle=a=>{for(let i=a.length-1;i>0;i--){let j=Math.floor(rand()*(i+1));[a[i],a[j]]=[a[j],a[i]];}return a;};
const rectangle=(w,h)=>({basis:[[w,0],[0,h]],tiles:[[[0,0],[w,0],[w,h],[0,h]]]});
function freeCell(p){const [a,b,c,d]=p,pivot=add(a,b);return {basis:[sub(a,c),sub(b,d||a)],tiles:[p,p.map(q=>sub(pivot,q))]};}
function hexCell(){return {basis:[[1.5,Math.sqrt(3)/2],[0,Math.sqrt(3)]],tiles:[Array.from({length:6},(_,i)=>[Math.cos(i*TAU/6),Math.sin(i*TAU/6)])]};}
function seeds(k){
 if(k==="TRI")return [freeCell([[0,0],[2,0],[1,Math.sqrt(3)]]),freeCell([[0,0],[2,0],[0,2]]),freeCell([[0,0],[2,0],[1,.7]]),freeCell([[0,0],[2,0],[.3,1.2]])];
 if(k==="QUAD")return [rectangle(1,1),rectangle(2,1),rectangle(4,1),freeCell([[0,0],[2,0],[2.2,1.1],[.3,1.5]])];
 return k==="H1"?[hexCell(),...(patterns[k]||[])]:patterns[k]||[];
}
function normalize(cell,r){
 const origin=centroid(cell.tiles[0]);let R=0;
 for(const p of cell.tiles){const c=centroid(p);for(const q of p)R=Math.max(R,Math.sqrt(d2(c,q)));}
 if(!(R>0&&Number.isFinite(R)))throw Error("Invalid periodic cell");
 return {basis:cell.basis.map(p=>mul(p,r/R)),tiles:cell.tiles.map(p=>p.map(q=>mul(sub(q,origin),r/R)))};
}
function preview(k){return normalize(seeds(k)[0],1).tiles[0];}
function mutate(k,cell,step=.3){
 if(k==="P14"||k==="P15")return null;
 if(["TRI","QUAD","P1","H1"].includes(k)){
  const x=Math.exp((rand()-.5)*2*step),s=(rand()-.5)*step,f=([a,b])=>[a*x+b*s,b];
  return {basis:cell.basis.map(f),tiles:cell.tiles.map(p=>p.map(f))};
 }
 if(root.CoverMutation)try{return root.CoverMutation(k,cell,step);}catch(e){return null;}
 return null;
}
function initial(k,n){
 const base=seeds(k),result=base.slice(0,n);
 if(k==="P14"||k==="P15")return result;
 while(result.length<n){const child=mutate(k,base[result.length%base.length],.6);if(!child)break;result.push(child);}
 return result;
}
function place(cell,s,angle,flip,u,v,pad=2.5){
 const r=s.r,co=Math.cos(angle),si=Math.sin(angle),f=([x,y])=>[co*x-si*y*(flip?-1:1),si*x+co*y*(flip?-1:1)];
 const [a,b]=cell.basis.map(f),det=cross(a,b);if(Math.abs(det)<1e-10*r*r)return [];
 const polys=cell.tiles.map(p=>p.map(f)),centers=polys.map(centroid),[x,y,X,Y]=s.box,shift=add([x,y],add(mul(a,u),mul(b,v)));
 const corners=[[x-pad*r,y-pad*r],[X+pad*r,y-pad*r],[X+pad*r,Y+pad*r],[x-pad*r,Y+pad*r]];
 const coords=q=>{const w=sub(q,shift);return [cross(w,b)/det,cross(a,w)/det];};
 const [l,m,L,M]=bounds(corners.map(coords)),[c,d,C,D]=bounds(centers.map(q=>[cross(q,b)/det,cross(a,q)/det]));
 const i0=Math.floor(l-C),i1=Math.ceil(L-c),j0=Math.floor(m-D),j1=Math.ceil(M-d);
 if((i1-i0+1)*(j1-j0+1)*polys.length>50000)return [];
 const items=[];
 for(let i=i0;i<=i1;i++)for(let j=j0;j<=j1;j++){
  const t=add(shift,add(mul(a,i),mul(b,j)));
  for(let k=0;k<polys.length;k++){
   const center=add(centers[k],t);if(center[0]<x-pad*r||center[0]>X+pad*r||center[1]<y-pad*r||center[1]>Y+pad*r)continue;
   items.push({center,poly:polys[k].map(q=>add(q,t))});
  }
 }
 return items;
}
function sharedEdge(a,b,r){
 const tol=r*1e-6;
 for(const [p,q] of edges(a))for(const [u,v] of edges(b)){
  const d=sub(q,p),len=Math.sqrt(dot(d,d)),e=sub(v,u);if(len<=tol)continue;
  if(Math.abs(cross(d,e))>tol*len||Math.abs(cross(d,sub(u,p)))>tol*len||Math.abs(cross(d,sub(v,p)))>tol*len)continue;
  const k=dot(sub(u,p),d)/len,l=dot(sub(v,p),d)/len;
  if(Math.min(len,Math.max(k,l))-Math.max(0,Math.min(k,l))>20*tol)return true;
 }
 return false;
}
function gapModel(items,r,deadline){
 const ns=items.map(()=>[]);for(let i=0;i<items.length;i++){if(Date.now()>deadline)return null;for(let j=0;j<i;j++)if(d2(items[i].center,items[j].center)<=(2*r+1e-6*r)**2&&sharedEdge(items[i].poly,items[j].poly,r)){ns[i].push(j);ns[j].push(i);}}
 return ns;
}
function gapsOkay(items,ns,selected){
 for(let i=0;i<items.length;i++)if(selected[i]&&items[i].inside&&!ns[i].some(j=>selected[j]))return false;
 const seen=new Set(),q=[];for(let i=0;i<items.length;i++)if(!selected[i]&&!items[i].overlap){seen.add(i);q.push(i);}
 for(let k=0;k<q.length;k++)for(const j of ns[q[k]])if(!selected[j]&&!seen.has(j)){seen.add(j);q.push(j);}
 return items.every((a,i)=>selected[i]||!a.overlap||seen.has(i));
}
function coverPlacement(cell,s,settings,pose,deadline,points){
 const items=place(cell,s,...pose);if(!items.length)return null;
 const r=s.r,R=r*(1+1e-4),R2=R*R,candidates=[],forced=[];
 for(let i=0;i<items.length;i++){
  if(Date.now()>deadline)return null;
  const t=items[i],d=G.distance2(s,t.center);if(d>R2&&(!settings.no_gaps||d>4*r*r)){t.inside=false;t.overlap=false;continue;}
  const a=Math.abs(area(t.poly)),intersection=G.intersectionArea(s,t.poly);
  t.inside=intersection>=a*(1-1e-7);t.overlap=intersection>a*1e-7;
  if(d<=R2||(settings.no_gaps&&d<=4*r*r))candidates.push(i);
  if(settings.force_inside&&t.inside)forced.push(i);
 }
 if(!candidates.length||candidates.length>10000)return null;
 const chosen=items.map(()=>false);for(const i of candidates)chosen[i]=true;
 const fixed=new Set(forced),ns=settings.no_gaps?gapModel(items,r,deadline):null;
 if(settings.no_gaps&&!ns)return null;
 const okay=sel=>!ns||gapsOkay(items,ns,sel);
 if(!okay(chosen))return null;
 const coverage=items.map(()=>[]),counts=new Int32Array(points.length);
 for(const i of candidates){if(Date.now()>deadline)return null;for(let p=0;p<points.length;p++)if(d2(items[i].center,points[p])<=R2){coverage[i].push(p);counts[p]++;}}
 if(counts.some(n=>!n))return null;
 const centersOf=sel=>candidates.filter(i=>sel[i]).map(i=>items[i].center);
 const verify=sel=>G.voronoi(s,centersOf(sel),deadline);
 const first=verify(chosen);if(!first||first.radius>R+1e-9*r)return null;
 let best=chosen.slice(),bestN=candidates.length;
 const order=candidates.filter(i=>!fixed.has(i)).sort((a,b)=>coverage[a].length-coverage[b].length);
 for(const i of order){
  if(Date.now()>deadline||bestN<=s.lower_bound)break;
  if(coverage[i].some(j=>counts[j]===1))continue;
  best[i]=false;
  if(!okay(best)){best[i]=true;continue;}
  const v=verify(best);
  if(!v||v.radius>R+1e-9*r){best[i]=true;continue;}
  for(const j of coverage[i])counts[j]--;bestN--;
 }
 // Bounded branch and bound on sampled constraints, with independent
 // geometric verification for every accepted candidate.
 if(order.length<=18&&bestN>s.lower_bound&&Date.now()<deadline){
  const active=items.map((_,i)=>fixed.has(i)),cs=new Int32Array(points.length),byPoint=points.map(()=>[]);
  for(const i of forced)for(const p of coverage[i])cs[p]++;
  for(const i of order)for(const p of coverage[i])byPoint[p].push(i);
  let visits=0;
  function dfs(n){
   if(++visits>12000||Date.now()>deadline||n>=bestN)return;
   let options=null;
   for(let p=0;p<cs.length;p++)if(!cs[p]){const a=byPoint[p].filter(i=>!active[i]);if(!a.length)return;if(options===null||a.length<options.length)options=a;if(a.length===1)break;}
   if(options===null){if(!okay(active))return;const v=verify(active);if(v&&v.radius<=R+1e-9*r){best=active.slice();bestN=n;}return;}
   options.sort((a,b)=>coverage[b].length-coverage[a].length);
   for(const i of options){active[i]=true;for(const p of coverage[i])cs[p]++;dfs(n+1);for(const p of coverage[i])cs[p]--;active[i]=false;if(bestN===s.lower_bound)break;}
  }
  dfs(forced.length);
 }
 const selected=candidates.filter(i=>best[i]),inside=settings.force_inside?selected.filter(i=>items[i].inside).length:0;
 return {count:selected.length,inside,solution:{r,centers:selected.map(i=>items[i].center),n_inside:inside,tile:cell.tiles[0],rotation_deg:pose[0]*180/Math.PI,reflected:pose[1],tiles:items.map((t,i)=>({poly:t.poly,chosen:best[i],inside:best[i]&&settings.force_inside&&t.inside}))}};
}
function centerOfPoints(points){
 if(!points.length)return null;
 const a=shuffle(points.slice());let c=a[0],R=0;
 const has=p=>d2(c,p)<=R+1e-12*Math.max(1,R);
 function pair(p,q){c=mul(add(p,q),.5);R=d2(c,p);}
 function triple(p,q,s){const u=sub(q,p),v=sub(s,p),D=2*cross(u,v);if(Math.abs(D)<1e-20){const pairs=[[p,q],[p,s],[q,s]].sort((a,b)=>d2(...b)-d2(...a));pair(...pairs[0]);return;}const U=dot(u,u),V=dot(v,v);c=add(p,[(U*v[1]-V*u[1])/D,(u[0]*V-v[0]*U)/D]);R=d2(c,p);}
 for(let i=1;i<a.length;i++)if(!has(a[i])){c=a[i];R=0;for(let j=0;j<i;j++)if(!has(a[j])){pair(a[i],a[j]);for(let k=0;k<j;k++)if(!has(a[k]))triple(a[i],a[j],a[k]);}}
 return c;
}
function startState(s,b){return {running:true,progress:0,elapsed:0,message:"Preparing search",area:s.area,lower_bound:s.lower_bound,results:{},best_family:null,error:null,mode:b.mode||"tiles",force_inside:b.force_inside!==false,no_gaps:!!b.no_gaps,free:null};}
function run(body,report){
 const s=G.makeShape(body);if(!s.ok)throw Error(s.error);
 if(s.area/(Math.PI*s.r*s.r)>5000)throw Error("The shape is too large for this radius. Use a larger radius.");
 const t=Date.now(),limit=Math.max(1,Number(body.time_limit)||60)*1000,end=t+limit,state=startState(s,body);
 const elapsed=()=>(Date.now()-t)/1000;
 let last=0;function send(message,force=false){state.elapsed=elapsed();state.progress=Math.min(.999,(Date.now()-t)/limit);if(message)state.message=message;if(force||Date.now()-last>250){report(state);last=Date.now();}}
 send("Preparing search",true);
 try{
  if(state.mode==="free"){
   let best=null,history=[];
   function accept(cs,label){if(best&&cs.length>=best.length)return false;const v=G.voronoi(s,cs,end);if(!v||v.radius>s.r*(1+1e-4)+s.r*1e-9)return false;best=cs.slice();history.push([elapsed(),cs.length]);state.free={count:cs.length,centers:cs,lower_bound:s.lower_bound,optimal:cs.length===s.lower_bound,seconds:elapsed(),history:history.slice(),r:s.r};send(label,true);return true;}
   const single=centerOfPoints(s.rings.flat());if(single)accept([single],"Checking a single disk");
   const cell=normalize(hexCell(),s.r);
   for(let k=0;k<30&&Date.now()<end&&(!best||best.length>s.lower_bound);k++){
    const pose=k===0?[0,false,0,0]:[rand()*Math.PI/3,false,rand(),rand()];
    const cs=place(cell,s,...pose,1.01).filter(q=>G.distance2(s,q.center)<=(s.r*(1+1e-4))**2).map(q=>q.center);
    if(cs.length)accept(cs,"Searching hexagonal lattice placements");
   }
   if(!best)throw Error("No verified cover found within the time limit. Increase search time or disk radius.");
   let tries=0;
   while(best.length>s.lower_bound&&Date.now()<end){
    let cs=best.slice(),i=Math.floor(rand()*cs.length);
    if(tries%3===0){let min=Infinity,j0=0;for(let j=0;j<cs.length;j++)if(i!==j&&d2(cs[i],cs[j])<min){min=d2(cs[i],cs[j]);j0=j;}cs[j0]=mul(add(cs[i],cs[j0]),.5);}
    cs.splice(i,1);
    for(let k=0;k<100&&Date.now()<end;k++){
     const v=G.voronoi(s,cs,end,true);if(!v)break;
     if(v.radius<=s.r*(1+1e-4)+s.r*1e-9){accept(cs,"Improved free-disk cover");tries=0;break;}
     cs=cs.map((c,j)=>{const p=centerOfPoints(v.cells[j]||[]);return p?add(c,mul(sub(p,c),k%7===0?1.25:1)):v.point;});
     if(k%15===14&&v.point){let least=0;for(let j=1;j<cs.length;j++)if((v.cells[j]||[]).length<(v.cells[least]||[]).length)least=j;cs[least]=v.point;}
     send("Trying "+cs.length+" disks");
    }
    tries++;send("Refining free-disk placement");
   }
  }else{
   const fams=(body.families||[]).filter(k=>seeds(k).length);if(!fams.length)throw Error("Select at least one tile family.");
   const n=Math.max(1,Math.min(50,Math.trunc(Number(body.samples_per_family)||4))),samples=G.sample(s),entries=fams.map(k=>({key:k,raw:initial(k,n),tries:0,seen:new Set(),best:null,bestPose:null,bestRaw:null,ms:0}));
   for(const e of entries)state.results[e.key]={count:null,inside:null,shapes:0,seconds:0,solution:null};
   function attempt(e,raw,pose,budget){
    if(Date.now()>=end)return;
    const begin=Date.now();let cell;try{cell=normalize(raw,s.r);}catch(err){return;}
    e.seen.add(raw);e.tries++;const res=coverPlacement(cell,s,state,pose,Math.min(end,begin+budget),samples);
    e.ms+=Date.now()-begin;
    if(res&&(!e.best||res.count<e.best.count)){e.best=res;e.bestPose=pose;e.bestRaw=raw;}
    state.results[e.key]={...(e.best||{count:null,inside:null,solution:null}),shapes:e.seen.size,seconds:e.ms/1000};
    const old=state.best_family;if(e.best&&(!old||e.best.count<state.results[old].count))state.best_family=e.key;
    send("Searching "+e.key,!!res);
   }
   const slice=Math.max(60,Math.min(1200,limit/(Math.max(1,fams.length)*2)));
   for(let round=0;round<n&&Date.now()<end;round++)for(const e of entries){
    if(Date.now()>=end)break;if(round>=e.raw.length)continue;
    attempt(e,e.raw[round],[round?rand()*Math.PI:0,false,round?rand():0,round?rand():0],slice);
   }
   while(Date.now()<end){
    let pool=entries.filter(e=>!e.best||e.best.count>s.lower_bound);if(!pool.length)break;
    pool.sort((a,b)=>(a.best?.count??Infinity)-(b.best?.count??Infinity)||a.tries-b.tries);
    if(Date.now()-t>limit*.5&&pool.length>3&&pool.slice(0,3).every(e=>e.best))pool=pool.slice(0,3);
    for(const e of pool){
     if(Date.now()>=end)break;
     let raw=e.bestRaw||e.raw[e.tries%e.raw.length],pose;
     if(e.bestRaw&&e.tries%4===3){const child=mutate(e.key,raw,.35);if(child)raw=child;}
     if(e.bestPose&&e.tries%3!==0){const p=e.bestPose,step=.45/(1+e.tries/40);pose=[p[0]+(rand()-.5)*step,p[1],p[2]+(rand()-.5)*step,p[3]+(rand()-.5)*step];}
     else pose=[rand()*Math.PI,rand()<.5,rand(),rand()];
     attempt(e,raw,pose,Math.max(slice,250));
    }
   }
   if(!state.best_family)throw Error("No verified tile cover found within the time limit. Increase search time or disk radius.");
  }
  state.message="Search finished";
 }catch(e){state.error=String(e.message||e);state.message="Search ended";}
 finally{state.running=false;state.progress=1;state.elapsed=elapsed();report(state);}
 return state;
}
root.CoverSolver={run,preview,seeds,normalize,place,coverPlacement,centerOfPoints,startState};
})(globalThis,tileExplorerPatterns,globalThis.CoverGeometry);
