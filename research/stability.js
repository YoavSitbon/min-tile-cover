"use strict";
(()=>{
const $=id=>document.getElementById(id), v=id=>Number($(id).value), put=(id,x)=>$(id).textContent=x, a=Math.PI/3, A0=3*Math.sqrt(3)/2,c=(Math.sin(a)-a*Math.cos(a))/(a*a);
const fmt=(n,k=5)=>Math.abs(n)<1e-12?'0':Math.abs(n)<.0001?n.toExponential(2):Number(n.toFixed(k)).toString();
const polar=(t,r=1)=>[r*Math.cos(t),r*Math.sin(t)],hex=(s=1,t=0,x=0)=>Array.from({length:6},(_,i)=>{let q=polar(t+i*a,s);return[q[0]+x,q[1]];});
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]],cross=(a,b)=>a[0]*b[1]-a[1]*b[0],dot=(a,b)=>a[0]*b[0]+a[1]*b[1],dist=(a,b)=>Math.hypot(...sub(a,b));
const area=P=>Math.abs(P.reduce((s,q,i)=>s+cross(q,P[(i+1)%P.length]),0))/2,perim=P=>P.reduce((s,q,i)=>s+dist(q,P[(i+1)%P.length]),0);
const f=t=>Math.sin(a)+Math.cos(a)*(t-a)-Math.sin(t);
function closest(q,P){
 if(P.every((p,i)=>cross(sub(P[(i+1)%P.length],p),sub(q,p))>=-1e-12))return q;
 let best=P[0],d=Infinity;
 for(let i=0;i<P.length;i++){let p=P[i],w=sub(P[(i+1)%P.length],p),t=Math.max(0,Math.min(1,dot(sub(q,p),w)/dot(w,w))),z=[p[0]+t*w[0],p[1]+t*w[1]],e=dist(q,z);if(e<d){best=z;d=e;}}
 return best;
}
function directed(P,Q){let best={d:0,from:P[0],to:P[0]};for(let p of P){let q=closest(p,Q),d=dist(p,q);if(d>best.d)best={d,from:p,to:q};}return best;}
function bestRotation(P){
 const f=t=>{const Q=hex(1,t);return Math.max(directed(P,Q).d,directed(Q,P).d);};
 let d=Infinity,angle=0,step=a/180;
 for(let i=0;i<180;i++){let t=i*step,z=f(t);if(z<d){d=z;angle=t;}}
 let lo=angle-step,hi=angle+step;for(let i=0;i<36;i++){let l=(2*lo+hi)/3,r=(lo+2*hi)/3;if(f(l)<f(r))hi=r;else lo=l;}
 let t=(lo+hi)/2,z=f(t);return z<d?{d:z,angle:t}:{d,angle};
}
const screen=(q,cx=220,cy=153,s=110)=>[cx+s*q[0],cy-s*q[1]];
function poly(P,fill,stroke,w=2,cx=220,cy=153,s=110,dash=''){return '<polygon points="'+P.map(q=>screen(q,cx,cy,s).join(',')).join(' ')+'" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+w+'" stroke-linejoin="round" '+(dash?'stroke-dasharray="'+dash+'"':'')+'/>';}
function line(x,y,X,Y,col,w=1,dash=''){return '<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+col+'" stroke-width="'+w+'" stroke-linecap="round" '+(dash?'stroke-dasharray="'+dash+'"':'')+'/>';}
function circle(x,y,r,fill,stroke='none',w=1){return '<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+w+'"/>';}
function label(x,y,t,anchor='middle',size=12){return '<text x="'+x+'" y="'+y+'" fill="#52696c" font-size="'+size+'" font-family="system-ui,sans-serif" text-anchor="'+anchor+'" direction="ltr">'+t+'</text>';}
function unit(cx=220,cy=153,s=110){return circle(cx,cy,s,'none','#9eafaa',1.2)+circle(cx,cy,2.5,'#52696c')+label(cx+10,cy+15,'O','start');}
function path(P,col,w=2.6){return '<polyline points="'+P.map(p=>p.join(',')).join(' ')+'" fill="none" stroke="'+col+'" stroke-width="'+w+'" stroke-linejoin="round"/>';}
function hd(){
 const s=v('hdScale'),shift=(1-s)*v('hdShift'),H=hex(),P=hex(s,v('hdAngle')*Math.PI/180,shift),PH=directed(P,H),HP=directed(H,P),cx=210,cy=145,scale=112;
 let z=unit(cx,cy,scale)+poly(H,'#356bc811','#356bc8',2,cx,cy,scale)+poly(P,'#c8792633','#c87926',2.4,cx,cy,scale);
 for(const [w,col] of [[PH,'#c87926'],[HP,'#356bc8']])if(w.d>1e-10){let [x,y]=screen(w.from,cx,cy,scale),[X,Y]=screen(w.to,cx,cy,scale);z+=line(x,y,X,Y,col,4)+circle(x,y,4,col)+circle(X,Y,3,'white',col,2);}
 $('hdSvg').innerHTML=z;put('hdAngleValue',v('hdAngle')+'°');put('hdScaleValue',fmt(s,2));put('hdShiftValue',fmt(shift,3));put('hdPH',fmt(PH.d));put('hdHP',fmt(HP.d));put('hdMax',fmt(Math.max(PH.d,HP.d)));
}
function sine(){
 const d=v('theta'),t=d*Math.PI/180,T=x=>Math.sin(a)+Math.cos(a)*(x-a),X=x=>48+365*x/Math.PI,Y=y=>218-93*y;
 let z=line(X(0),Y(0),X(Math.PI),Y(0),'#7f9590')+line(X(0),Y(0),X(0),Y(2),'#7f9590');
 for(let tick of [0,30,60,90,120,150,180]){let x=X(tick*Math.PI/180);z+=line(x,Y(0),x,Y(2),'#e5ece8')+label(x,239,tick+'°');}
 for(let y of [0,1,2])z+=line(X(0),Y(y),X(Math.PI),Y(y),'#e5ece8')+label(37,Y(y)+4,y,'end');
 z+=path(Array.from({length:181},(_,i)=>{let x=i*Math.PI/180;return[X(x),Y(Math.sin(x))]}),'#356bc8')+path([[X(0),Y(T(0))],[X(Math.PI),Y(T(Math.PI))]],'#c87926')+circle(X(a),Y(Math.sin(a)),4,'#356bc8')+line(X(t),Y(Math.sin(t)),X(t),Y(T(t)),'#146d69',4)+circle(X(t),Y(Math.sin(t)),4,'#146d69')+circle(X(t),Y(T(t)),4,'#146d69');
 $('sinSvg').innerHTML=z;put('thetaValue',d+'°');put('sinGap',fmt(f(t)));put('sinBound',fmt(c*(t-a)**2));
}
function deficit(){
 const angle=v('angular')*Math.PI/180,radial=v('radial'),P=hex(),R=Array(6).fill(1),phi=Array.from({length:6},(_,i)=>i*a);phi[1]+=angle;R[1]-=radial;P[1]=polar(phi[1],R[1]);
 const theta=phi.map((x,i)=>(i===5?2*Math.PI:phi[i+1])-x),ang=theta.reduce((s,t)=>s+f(t),0)/2,rad=theta.reduce((s,t,i)=>s+(1-R[i]*R[(i+1)%6])*Math.sin(t),0)/2,A=area(P),L=perim(P),d=bestRotation(P);
 let z=unit()+poly(hex(1,d.angle),'#356bc810','#356bc8',2,220,153,110,'6 5');
 for(let i=0;i<6;i++)z+=poly([[0,0],P[i],P[(i+1)%6]],i%2?'#c8792615':'#c8792628','#d8ad79',1);
 z+=poly(P,'none','#c87926',2.8);for(let i=0;i<6;i++)z+=circle(...screen(P[i]),i===1?5:3.2,i===1?'#c87926':'#193237');
 z+=line(...screen(polar(a)),...screen(P[1]),'#c87926',1.5,'4 4');$('deficitSvg').innerHTML=z;
 for(let [id,n] of Object.entries({defArea:A,defAng:ang,defRad:rad,defTotal:A0-A,defGapA:1/A-1/A0,defGapL:L/A-4/Math.sqrt(3),defDist:d.d}))put(id,fmt(n));
 put('angularValue',v('angular')+'°');put('radialValue',fmt(radial,3));put('defCheck','סכום שני רכיבי הגירעון = '+fmt(ang+rad)+'; השטח החסר בפועל = '+fmt(A0-A)+'.');
}
function envelope(){
 const e=v('epsilon'),s=1-2*e/Math.sqrt(3),scale=101,A=A0*s*s,L=6+2*Math.PI*e;
 let z=unit(220,153,scale);if(e>0)z+=poly(hex(),'#bdd8cc','#bdd8cc',2*e*scale,220,153,scale);
 z+=poly(hex(),'#e4eefb','#356bc8',2.4,220,153,scale)+poly(hex(s),'#f1d6b6','#c87926',2.4,220,153,scale)+circle(220,153,2.5,'#52696c')+label(232,168,'O','start');
 $('envSvg').innerHTML=z;for(let [id,n] of Object.entries({epsilonValue:e,envArea:A,envPerim:L,envGapA:1/A-1/A0,envGapL:L/A-4/Math.sqrt(3)}))put(id,fmt(n));
}
function sharp(){
 const t=10**v('sharpT'),ang=q=>2*Math.sin(a)*Math.sin(q/2)**2,rad=q=>Math.sin(a)*q,X=q=>62+348*(Math.log10(q)+3)/2.3,Y=q=>263-225*(Math.log10(q)+7)/7;
 let z='';for(let k=-7;k<=0;k++){let y=Y(10**k);z+=line(62,y,410,y,'#e5ece8')+label(54,y+4,'10^'+k,'end',11);}
 for(let k of [-3,-2.5,-2,-1.5,-1,-.7]){let x=X(10**k);z+=line(x,38,x,263,'#e5ece8')+label(x,282,fmt(10**k,3),'middle',10);}
 z+=line(62,263,410,263,'#849993')+line(62,38,62,263,'#849993')+label(236,302,'t')+label(28,25,'δ');
 const ts=Array.from({length:161},(_,i)=>10**(-3+2.3*i/160));
 z+=path(ts.map(q=>[X(q),Y(ang(q))]),'#356bc8')+path(ts.map(q=>[X(q),Y(rad(q))]),'#c87926')+line(X(t),38,X(t),263,'#52696c',1.3,'4 4')+circle(X(t),Y(ang(t)),4,'#356bc8')+circle(X(t),Y(rad(t)),4,'#c87926');
 $('sharpSvg').innerHTML=z;for(let [id,n] of Object.entries({sharpTValue:t,sharpAng:ang(t),sharpRad:rad(t),sharpSlopeA:ang(t)/(t*t),sharpSlopeR:rad(t)/t}))put(id,fmt(n));
}
for(const [ids,fn] of [[['hdScale','hdShift','hdAngle'],hd],[['theta'],sine],[['angular','radial'],deficit],[['epsilon'],envelope],[['sharpT'],sharp]]){for(let id of ids)$(id).addEventListener('input',fn);fn();}
$('resetDeficit').addEventListener('click',()=>{$('angular').value=0;$('radial').value=0;deficit();});
let localUrl=null;
function showPdf(url,name){$('pdfOpen').href=url;$('pdfOpen').hidden=false;$('pdfDownload').href=url;$('pdfDownload').download=name;$('pdfDownload').hidden=false;$('pdfFrame').src=url+'#view=FitH';$('pdfFrame').hidden=false;put('pdfStatus','המסמך זמין לקריאה ולהורדה.');}
$('pdfLocal').addEventListener('change',()=>{let f=$('pdfLocal').files[0];if(!f)return;if(localUrl)URL.revokeObjectURL(localUrl);localUrl=URL.createObjectURL(f);showPdf(localUrl,f.name);});
const pdfUrl=new URL('direction1.pdf',location.href).href;
fetch(pdfUrl,{method:'HEAD'}).then(r=>{if(!r.ok||!(r.headers.get('content-type')||'').includes('pdf'))throw Error('PDF unavailable');if(!localUrl)showPdf(pdfUrl,'direction1.pdf');}).catch(()=>{if(!localUrl)put('pdfStatus','המסמך המקורי עדיין לא זמין באתר. אפשר לבחור אותו מהמכשיר לקריאה, או לשמור את ההסבר בעמוד כ־PDF.');});
})();