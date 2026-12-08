// Browser-only API adapter. The original local HTTP application is unchanged.
(() => {
  if (!new URLSearchParams(location.search).has('browser')) return;
  const realFetch = window.fetch.bind(window);
  let worker, ready, requests = new Map(), seq = 0, families;
  let state = {running:false, progress:0, elapsed:0, message:'', results:{}, best_family:null, free:null, error:null, mode:'tiles'};
  function launch() {
    worker = new Worker(new URL('browser-worker.js', location.href));
    ready = new Promise((resolve,reject) => {
      worker.onmessage = ({data:m}) => {
        if (m.type === 'ready') { families=m.families; resolve(); const el=document.getElementById('err');if(el && el.textContent==='Loading Python solver…')el.textContent=''; }
        if (m.type === 'state') state=m.state;
        if (m.type === 'response') { const p=requests.get(m.id); if(p){requests.delete(m.id);p.resolve(m.value);} }
        if (m.type === 'fatal') fail(m.error);
      };
      worker.onerror = e => fail(e.message || 'Python worker failed');
      function fail(error) { state={...state,running:false,error}; reject(new Error(error)); for(const p of requests.values())p.reject(new Error(error));requests.clear(); const el=document.getElementById('err');if(el)el.textContent=error; }
    });
    ready.catch(()=>{});
  }
  launch();
  document.addEventListener('DOMContentLoaded',()=>{if(!families){const el=document.getElementById('err');if(el&&!el.textContent)el.textContent='Loading Python solver…';}});
  const response = value => new Response(JSON.stringify(value),{headers:{'Content-Type':'application/json'}});
  window.fetch = async (url,opts={}) => {
    if(typeof url!=='string'||!url.startsWith('/api/'))return realFetch(url,opts);
    const route=url.slice(5), body=JSON.parse(opts.body||'{}');
    if(route==='status')return response(state);
    if(route==='stop') {
      if(state.running){worker.terminate();state={...state,running:false,message:'Stopped'};for(const p of requests.values())p.reject(new Error('Stopped'));requests.clear();launch();}
      return response({ok:true});
    }
    try {
      if(route==='families' && families)return response(families);
      await ready;
      if(route==='families')return response(families);
      if(route==='run'&&state.running)return response({ok:false,error:'A search is already running'});
      if(route==='geometry'&&state.running)return response({ok:false,error:'Geometry unavailable during search',pencil_add:[],pencil_sub:[]});
      const value=await new Promise((resolve,reject)=>{const id=++seq;requests.set(id,{resolve,reject});worker.postMessage({id,route,body});});
      return response(value);
    }catch(e){return response({ok:false,error:String(e)});}
  };
})();