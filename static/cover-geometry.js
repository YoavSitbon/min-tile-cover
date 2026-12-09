(function installGeometry(root) {
  "use strict";
  const add=(a,b)=>[a[0]+b[0],a[1]+b[1]], sub=(a,b)=>[a[0]-b[0],a[1]-b[1]], mul=(a,t)=>[a[0]*t,a[1]*t];
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1], cross=(a,b)=>a[0]*b[1]-a[1]*b[0], d2=(a,b)=>dot(sub(a,b),sub(a,b));
  const area=p=>p.reduce((s,a,i)=>s+cross(a,p[(i+1)%p.length]),0)/2;
  function centroid(p) {
    let x=0,y=0,a=0; for(let i=0;i<p.length;i++){const v=p[i],w=p[(i+1)%p.length],c=cross(v,w);x+=(v[0]+w[0])*c;y+=(v[1]+w[1])*c;a+=c;}return [x/(3*a),y/(3*a)];
  }
  function bounds(p){let a=Infinity,b=Infinity,c=-Infinity,d=-Infinity;for(const [x,y] of p){a=Math.min(a,x);b=Math.min(b,y);c=Math.max(c,x);d=Math.max(d,y);}return [a,b,c,d];}
  const edges=p=>p.map((a,i)=>[a,p[(i+1)%p.length]]).filter(([a,b])=>d2(a,b)>0);
  const segmentDistance2=(p,a,b)=>{const v=sub(b,a),q=dot(v,v);return d2(p,add(a,mul(v,q?Math.max(0,Math.min(1,dot(sub(p,a),v)/q)):0)));};
  function inRing(p,r){let inside=false;for(let i=0,j=r.length-1;i<r.length;j=i++){const a=r[i],b=r[j];if((a[1]>p[1])!==(b[1]>p[1])&&p[0]<(b[0]-a[0])*(p[1]-a[1])/(b[1]-a[1])+a[0])inside=!inside;}return inside;}
  const parity=(p,rings)=>rings.reduce((x,r)=>x!==inRing(p,r),false);
  function segmentCross(a,b,c,d,eps=1e-12){const u=sub(b,a),v=sub(d,c),w=sub(c,a),q=cross(u,v);if(Math.abs(q)<=eps*Math.sqrt(dot(u,u)*dot(v,v)))return null;const t=cross(w,v)/q,s=cross(w,u)/q;return t>=-eps&&t<=1+eps&&s>=-eps&&s<=1+eps?[t,s]:null;}
  function graph(segs){
    if(!segs.length)return {nodes:[],edges:[]};
    const box=bounds(segs.flat()), scale=Math.max(box[2]-box[0],box[3]-box[1],1e-8), snap=scale*1e-8;
    const cuts=segs.map(()=>[0,1]), vec=segs.map(([a,b])=>sub(b,a)), bb=segs.map(bounds);
    for(let i=0;i<segs.length;i++)for(let j=0;j<i;j++){
      const u=bb[i],v=bb[j];if(u[0]>v[2]+snap||v[0]>u[2]+snap||u[1]>v[3]+snap||v[1]>u[3]+snap)continue;
      const [a,b]=segs[i],[c,d]=segs[j], z=segmentCross(a,b,c,d,1e-9);
      if(z){cuts[i].push(z[0]);cuts[j].push(z[1]);continue;}
      if(segmentDistance2(c,a,b)<=snap*snap||segmentDistance2(d,a,b)<=snap*snap||segmentDistance2(a,c,d)<=snap*snap||segmentDistance2(b,c,d)<=snap*snap){
        const put=(k,p)=>{const w=vec[k],l=dot(w,w);if(l&&segmentDistance2(p,...segs[k])<=snap*snap)cuts[k].push(dot(sub(p,segs[k][0]),w)/l);};
        put(i,c);put(i,d);put(j,a);put(j,b);
      }
    }
    const nodes=[],map=new Map(), es=[], seen=new Set();
    function node(p){const x=Math.round((p[0]-box[0])/snap),y=Math.round((p[1]-box[1])/snap),key=x+","+y;if(!map.has(key)){map.set(key,nodes.length);nodes.push({p:[box[0]+x*snap,box[1]+y*snap],out:[]});}return map.get(key);}
    for(let i=0;i<segs.length;i++){const ts=cuts[i].map(t=>Math.max(0,Math.min(1,t))).sort((a,b)=>a-b);for(let j=1;j<ts.length;j++){const a=node(add(segs[i][0],mul(vec[i],ts[j-1]))),b=node(add(segs[i][0],mul(vec[i],ts[j])));if(a===b)continue;const key=Math.min(a,b)+","+Math.max(a,b);if(seen.has(key))continue;seen.add(key);const k=es.length;es.push({a,b,rev:k+1},{a:b,b:a,rev:k});nodes[a].out.push(k);nodes[b].out.push(k+1);}}
    for(const n of nodes)n.out.sort((i,j)=>{const a=sub(nodes[es[i].b].p,n.p),b=sub(nodes[es[j].b].p,n.p);return Math.atan2(a[1],a[0])-Math.atan2(b[1],b[0]);});
    return {nodes,edges:es,scale,snap};
  }
  function ringsFrom(g,allowed){
    const {nodes,edges:es}=g,seen=new Set(),rings=[];
    for(let i=0;i<es.length;i++){
      if(!allowed[i]||seen.has(i))continue;let k=i;const pts=[];
      while(k!==undefined&&!seen.has(k)){seen.add(k);const e=es[k],out=nodes[e.b].out,at=out.indexOf(e.rev);pts.push(nodes[e.a].p);let next;for(let j=1;j<=out.length;j++){const h=out[(at-j+out.length)%out.length];if(allowed[h]){next=h;break;}}k=next;}
      if(k===i&&pts.length>=3&&Math.abs(area(pts))>g.scale*g.scale*1e-14)rings.push(pts);
    }return rings;
  }
  function pencil(strokes){
    const lines=strokes.flatMap(s=>s.slice(1).map((p,i)=>[s[i],p])).filter(([a,b])=>d2(a,b)>0);
    const g=graph(lines);return ringsFrom(g,g.edges.map(()=>true)).filter(r=>area(r)>0);
  }
  function region(rings,inside){
    const g=graph(rings.flatMap(edges)),allowed=g.edges.map(()=>false);
    for(let i=0;i<g.edges.length;i+=2){const e=g.edges[i],a=g.nodes[e.a].p,b=g.nodes[e.b].p,v=sub(b,a),l=Math.hypot(...v),m=mul(add(a,b),.5),offset=Math.min(l*.1,g.snap*3),n=mul([-v[1],v[0]],offset/l);const left=inside(add(m,n)),right=inside(sub(m,n));if(left!==right)allowed[left?i:i+1]=true;}
    return ringsFrom(g,allowed);
  }
  function groups(rings){
    const outer=rings.filter(r=>area(r)>0).map(r=>[r]),holes=rings.filter(r=>area(r)<0);
    for(const h of holes){const p=h[0],candidates=outer.filter(o=>inRing(p,o[0])).sort((a,b)=>area(a[0])-area(b[0]));if(candidates.length)candidates[0].push(h);}
    return outer.map(poly=>poly.map(r=>[...r,r[0]]));
  }
  function makeShape(body){
    const ss=body.strokes||[],parts=body.parts||(body.shape?[{rings:[body.shape],op:"add"}]:[]);
    const pa=pencil(ss.filter(s=>s.op!=="sub").map(s=>s.points||[])),ps=pencil(ss.filter(s=>s.op==="sub").map(s=>s.points||[]));
    const pr=parts.map(p=>({op:p.op,rings:(p.rings||[]).filter(r=>r.length>=3)}));
    const all=[...pa,...ps,...pr.flatMap(p=>p.rings)];
    const rings=region(all,p=>{let inside=parity(p,pa);for(const part of pr){if(part.rings.length&&inRing(p,part.rings[0])&&!part.rings.slice(1).some(r=>inRing(p,r)))inside=part.op!=="sub";}return inside&&!parity(p,ps);});
    const a=rings.reduce((s,r)=>s+area(r),0),r=Number(body.radius??1);
    const pencil_add=groups(region(pa,p=>parity(p,pa))),pencil_sub=groups(region(ps,p=>parity(p,ps)));
    const base={pencil_add,pencil_sub}; if(!(r>0&&Number.isFinite(r)))return {...base,ok:false,error:"The radius must be positive."};
    if(!(a>1e-12))return {...base,ok:false,error:ss.length&&!pr.some(p=>p.op!=="sub")?"No closed loop yet: the pencil lines do not enclose anything.":"The shape is empty (nothing left to cover)."};
    const box=bounds(rings.flat()),segments=rings.flatMap(edges), tol=Math.max(box[2]-box[0],box[3]-box[1],r)*1e-8;
    return {...base,ok:true,area:a,lower_bound:Math.max(1,Math.ceil(a/(Math.PI*r*r)-1e-9)),pieces:groups(rings).length,rings,box,segments,tol,r};
  }
  function contains(s,p){return parity(p,s.rings)||s.segments.some(([a,b])=>segmentDistance2(p,a,b)<=s.tol*s.tol);}
  function distance2(s,p){if(parity(p,s.rings))return 0;let d=Infinity;for(const [a,b] of s.segments)d=Math.min(d,segmentDistance2(p,a,b));return d;}
  function clipHalf(poly,n,k,eps=1e-12){const out=[];for(let i=0;i<poly.length;i++){const a=poly[i],b=poly[(i+1)%poly.length],u=dot(a,n)-k,v=dot(b,n)-k;if(u<=eps)out.push(a);if((u<=eps)!==(v<=eps)){const t=u/(u-v);out.push(add(a,mul(sub(b,a),Math.max(0,Math.min(1,t)))));}}return out;}
  function intersectionArea(s,poly){
    const ccw=area(poly)>0?poly:[...poly].reverse();let a=0;
    for(let r of s.rings){for(const [p,q] of edges(ccw)){const v=sub(q,p),n=[v[1],-v[0]];r=clipHalf(r,n,dot(n,p));if(!r.length)break;}if(r.length)a+=area(r);}return Math.max(0,a);
  }
  function inConvex(p,poly,eps=1e-10){return edges(poly).every(([a,b])=>cross(sub(b,a),sub(p,a))>=-eps);}
  function voronoi(s,centers,deadline=Infinity,collect=false){
    if(!centers.length)return {radius:Infinity,point:s.rings[0][0],cells:[]};
    const [x,y,X,Y]=s.box, frame=[[x,y],[X,y],[X,Y],[x,Y]],cells=[];let worst=-1,point=null;
    for(let i=0;i<centers.length;i++){
      if(Date.now()>deadline)return null;
      const c=centers[i];let poly=frame;
      for(let j=0;j<centers.length&&poly.length;j++){if(i===j)continue;const n=sub(centers[j],c);if(dot(n,n)<1e-24)continue;const k=dot(n,mul(add(c,centers[j]),.5));poly=clipHalf(poly,n,k);}
      if(poly.length<3){if(collect)cells.push([]);continue;}
      const bb=bounds(poly),pts=[];
      const consider=p=>{if(collect)pts.push(p);const d=d2(c,p);if(d>worst){worst=d;point=p;}};
      for(const p of poly)if(contains(s,p))consider(p);
      const pe=edges(poly);
      for(const [a,b] of s.segments){if(Math.max(a[0],b[0])<bb[0]-s.tol||Math.min(a[0],b[0])>bb[2]+s.tol||Math.max(a[1],b[1])<bb[1]-s.tol||Math.min(a[1],b[1])>bb[3]+s.tol)continue;if(inConvex(a,poly,s.tol*s.r))consider(a);for(const [u,v] of pe){const z=segmentCross(a,b,u,v);if(z)consider(add(a,mul(sub(b,a),z[0])));}}
      if(collect)cells.push(pts);
    }
    return {radius:Math.sqrt(Math.max(0,worst)),point,cells};
  }
  function sample(s){
    const [x,y,X,Y]=s.box,h=Math.max(s.r*.32,Math.sqrt((X-x)*(Y-y)/30000)),pts=[];
    for(const [a,b] of s.segments){const n=Math.min(10000,Math.max(1,Math.ceil(Math.sqrt(d2(a,b))/(h/2))));for(let j=0;j<n;j++)pts.push(add(a,mul(sub(b,a),j/n)));}
    for(let j=y+h/2;j<Y;j+=h)for(let i=x+h/2;i<X;i+=h)if(parity([i,j],s.rings))pts.push([i,j]);
    return pts;
  }
  root.CoverGeometry={add,sub,mul,dot,cross,d2,area,centroid,bounds,edges,segmentDistance2,segmentCross,makeShape,contains,distance2,intersectionArea,voronoi,sample};
})(globalThis);
