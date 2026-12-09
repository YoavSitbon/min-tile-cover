"use strict";
// Local JavaScript only: no Pyodide, server, or third-party CDN.
importScripts("../visuals/tile-explorer-patterns.js","cover-geometry.js");
const {sub:subtract,add:sum,cross,area:polygonArea,bounds,dot}=CoverGeometry;
const squaredLength=p=>dot(p,p);
const overlaps=(a,b)=>a[0]<b[2]&&a[2]>b[0]&&a[1]<b[3]&&a[3]>b[1];
const clipArea=(p,q)=>CoverGeometry.intersectionArea({rings:[polygonArea(p)>0?p:[...p].reverse()]},q);
importScripts("../visuals/tile-explorer-geometry.js","cover-solver.js");
globalThis.CoverMutation=(key,cell,step)=>{
  const original=cell.tiles[0],values=shapeParameters(original),n=original.length;
  for(let i=0;i<4;i++){
    const index=Math.floor(Math.random()*2*n),target=values[index]*(1+(Math.random()-.5)*step);
    const p=editedVertices(key,original,[[index,target]]);
    if(p){const next=assembleEditedCell(key,p,cell);if(next)return next;}
  }
  return null;
};
const familyMetadata=[{"key":"TRI","name":"Triangle","short":"Triangle","group":"Triangles & quadrilaterals","conditions":"Every triangle tiles the plane.","free":true},{"key":"QUAD","name":"Convex quadrilateral","short":"Quadrilateral","group":"Triangles & quadrilaterals","conditions":"Every convex quadrilateral tiles the plane.","free":true},{"key":"P1","name":"Pentagon type 1","short":"Type 1","group":"Pentagons","conditions":"B + C = 180° (Reinhardt 1918)","free":true},{"key":"P2","name":"Pentagon type 2","short":"Type 2","group":"Pentagons","conditions":"c = e, B + D = 180° (Reinhardt 1918)","free":true},{"key":"P3","name":"Pentagon type 3","short":"Type 3","group":"Pentagons","conditions":"a = b, d = c + e, A = C = D = 120° (Reinhardt 1918)","free":true},{"key":"P4","name":"Pentagon type 4","short":"Type 4","group":"Pentagons","conditions":"b = c, d = e, B = D = 90° (Reinhardt 1918)","free":true},{"key":"P5","name":"Pentagon type 5","short":"Type 5","group":"Pentagons","conditions":"a = b, d = e, A = 60°, D = 120° (Reinhardt 1918)","free":true},{"key":"P6","name":"Pentagon type 6","short":"Type 6","group":"Pentagons","conditions":"a = d = e, b = c, B + D = 180°, 2B = E (Kershner 1968)","free":true},{"key":"P7","name":"Pentagon type 7","short":"Type 7","group":"Pentagons","conditions":"b = c = d = e, B + 2E = 2C + D = 360° (Kershner 1968)","free":true},{"key":"P8","name":"Pentagon type 8","short":"Type 8","group":"Pentagons","conditions":"b = c = d = e, 2B + C = D + 2E = 360° (Kershner 1968)","free":true},{"key":"P9","name":"Pentagon type 9","short":"Type 9","group":"Pentagons","conditions":"b = c = d = e, 2A + C = D + 2E = 360° (Rice 1976)","free":true},{"key":"P10","name":"Pentagon type 10","short":"Type 10","group":"Pentagons","conditions":"a = b = c + e, A = 90°, B + E = 180°, B + 2C = 360° (James 1975)","free":true},{"key":"P11","name":"Pentagon type 11","short":"Type 11","group":"Pentagons","conditions":"2a + c = d = e, A = 90°, C + E = 180°, 2B + C = 360° (Rice 1977)","free":true},{"key":"P12","name":"Pentagon type 12","short":"Type 12","group":"Pentagons","conditions":"2a = d = c + e, A = 90°, C + E = 180°, 2B + C = 360° (Rice 1977)","free":true},{"key":"P13","name":"Pentagon type 13","short":"Type 13","group":"Pentagons","conditions":"d = 2a = 2e, B = E = 90°, 2A + D = 360° (Rice 1977)","free":true},{"key":"P14","name":"Pentagon type 14","short":"Type 14","group":"Pentagons","conditions":"2a = 2c = d = e, A = 90°, 2B + C = 360°, C + E = 180° (Stein 1985); unique shape","free":false},{"key":"P15","name":"Pentagon type 15","short":"Type 15","group":"Pentagons","conditions":"a = c = e, b = 2a, A = 150°, B = 60°, C = 135°, D = 105°, E = 90° (Mann, McLoud & Von Derau 2015); unique shape","free":false},{"key":"H1","name":"Hexagon type 1","short":"Type 1","group":"Hexagons","conditions":"B + C + D = 360°, a = d (Reinhardt 1918). Tiles with half-turns: the tile and its half-turn form the period. Includes every centrally symmetric hexagon, e.g. the regular one.","free":true},{"key":"H2","name":"Hexagon type 2","short":"Type 2","group":"Hexagons","conditions":"B + C + E = 360°, a = d, c = e (Reinhardt 1918). Needs mirrored copies of the tile.","free":true},{"key":"H3","name":"Hexagon type 3","short":"Type 3","group":"Hexagons","conditions":"B = D = F = 120°, a = b, c = d, e = f (Reinhardt 1918). Three copies turned by 120° around a vertex form the period.","free":true}];
const families=familyMetadata.map(f=>({...f,preview:CoverSolver.preview(f.key)}));
postMessage({type:"ready",families});
self.onmessage=({data:{id,route,body}})=>{
  const reply=value=>postMessage({type:"response",id,value});
  try {
    if(route==="geometry"){const {rings,box,segments,tol,r,...result}=CoverGeometry.makeShape(body);reply(result);}
    else if(route==="run"){
      const shape=CoverGeometry.makeShape(body);
      if(!shape.ok)throw Error(shape.error);
      if(shape.area/(Math.PI*shape.r*shape.r)>5000)throw Error("The shape is too large for this radius. Use a larger radius.");
      if(body.mode!=="free"&&!(body.families||[]).some(k=>families.some(f=>f.key===k)))throw Error("Select at least one tile family.");
      postMessage({type:"state",state:CoverSolver.startState(shape,body)});
      reply({ok:true});
      try{CoverSolver.run(body,state=>postMessage({type:"state",state}));}
      catch(e){postMessage({type:"fatal",error:String(e.message||e)});}
    }else reply({ok:false,error:"Unknown route"});
  }catch(e){reply({ok:false,error:String(e.message||e),pencil_add:[],pencil_sub:[]});}
};
