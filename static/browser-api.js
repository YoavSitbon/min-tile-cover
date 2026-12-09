// Browser-only replacement for the local Python HTTP API.
// Search and drawing geometry have separate workers so editing stays responsive.
(()=>{
 const nativeFetch=window.fetch.bind(window);
 const response=value=>new Response(JSON.stringify(value),{headers:{"Content-Type":"application/json"}});
 let state={running:false,progress:0,elapsed:0,message:"",area:0,lower_bound:0,results:{},best_family:null,free:null,error:null,mode:"tiles"};
 let sequence=0,families=null,started=0;
 function workerClient(){
  const worker=new Worker(new URL("browser-worker.js?v=js1",location.href));
  const pending=new Map();let resolveReady,rejectReady;
  const ready=new Promise((a,b)=>{resolveReady=a;rejectReady=b;});ready.catch(()=>{});
  let closed=false;
  function fail(message){
   if(closed)return;closed=true;rejectReady(new Error(message));for(const p of pending.values())p.reject(new Error(message));pending.clear();
   worker.terminate();
   if(client===search){state={...state,running:false,error:message};}
   const el=document.getElementById("err");if(el)el.textContent=message;
  }
  worker.onmessage=({data:m})=>{
   if(m.type==="ready"){families=m.families;resolveReady();const el=document.getElementById("err");if(el&&el.textContent==="Loading JavaScript solver…")el.textContent="";}
   else if(m.type==="response"){const p=pending.get(m.id);if(p){pending.delete(m.id);p.resolve(m.value);}}
   else if(m.type==="state"&&client===search)state=m.state;
   else if(m.type==="fatal")fail(m.error);
  };
  worker.onerror=e=>fail(e.message||"JavaScript worker failed to load.");
  const client={ready,get closed(){return closed;},async request(route,body){
   await ready;if(closed)throw Error("Worker closed");
   return new Promise((resolve,reject)=>{const id=++sequence;pending.set(id,{resolve,reject});worker.postMessage({id,route,body});});
  },terminate(){closed=true;worker.terminate();rejectReady(new Error("Stopped"));for(const p of pending.values())p.reject(new Error("Stopped"));pending.clear();}};
  return client;
 }
 let geometry=workerClient(),search=null,starting=false;
 document.addEventListener("DOMContentLoaded",()=>{if(!families){const el=document.getElementById("err");if(el&&!el.textContent)el.textContent="Loading JavaScript solver…";}});
 window.fetch=async(url,opts={})=>{
  if(typeof url!=="string"||!url.startsWith("/api/"))return nativeFetch(url,opts);
  const route=url.slice(5),body=JSON.parse(opts.body||"{}");
  if(route==="status")return response(state.running?{...state,elapsed:Math.max(state.elapsed,(Date.now()-started)/1000)}:state);
  if(route==="stop"){
   if(search){search.terminate();search=null;state={...state,running:false,message:"Stopped",elapsed:Math.max(state.elapsed,(Date.now()-started)/1000)};}
   starting=false;return response({ok:true});
  }
  try{
   if(route==="families"){await geometry.ready;return response(families);}
   if(route==="geometry"){if(geometry.closed)geometry=workerClient();return response(await geometry.request(route,body));}
   if(route==="run"){
    if(state.running||starting)return response({ok:false,error:"A search is already running"});
    starting=true;
    if(search)search.terminate();
    search=workerClient();started=Date.now();
    try{return response(await search.request(route,body));}finally{starting=false;}
   }
   return response({ok:false,error:"Unknown route"});
  }catch(e){return response({ok:false,error:String(e.message||e)});}
 };
})();
