importScripts('https://cdn.jsdelivr.net/pyodide/v0.29.3/full/pyodide.js');
let py;
const sendState = raw => postMessage({type:'state',state:JSON.parse(raw)});
const reply = (id,value) => postMessage({type:'response',id,value});
const boot = (async()=>{
  py=await loadPyodide();
  await py.loadPackage(['numpy','scipy','shapely','matplotlib']);
  for(const name of ['app','min_tile_cover','tile_families','best_tile','free_cover','browser_bridge']){
    const path=name==='browser_bridge'?'browser_bridge.py':'../'+name+'.py';
    const res=await fetch(new URL(path,self.location.href));
    if(!res.ok)throw Error('Cannot load '+path);
    py.FS.writeFile(name+'.py',await res.text());
  }
  py.globals.set('send_state',sendState);
  const families=await py.runPythonAsync('from browser_bridge import families, dispatch\nimport json\njson.dumps(families())');
  postMessage({type:'ready',families:JSON.parse(families)});
})();
boot.catch(e=>postMessage({type:'fatal',error:String(e)}));
self.onmessage=async({data:{id,route,body}})=>{
  try{
    await boot;
    py.globals.set('route',route);py.globals.set('body_json',JSON.stringify(body));
    const value=JSON.parse(await py.runPythonAsync('json.dumps(dispatch(route,json.loads(body_json),send_state))'));
    reply(id,value);
    if(route==='run'&&value.ok)await py.runPythonAsync('from browser_bridge import run_pending\nrun_pending(send_state)');
  }catch(e){reply(id,{ok:false,error:String(e)});postMessage({type:'fatal',error:String(e)});}
};