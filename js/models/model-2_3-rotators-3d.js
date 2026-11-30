'use strict';
const $=id=>document.getElementById(id), fields=[...document.querySelectorAll('[data-p]')];
const state={p:null,generation:0,ready:false,started:false,running:false,frame:null,time:0,step:0,rate:0,records:[],shots:[],selected:null,nextShot:0,shotInterval:.5,dirty:true,chartsDirty:true,loaded:false,inFlight:false};
let worker,workerURL,toastTimer;
function toast(s){$('toast').textContent=s;$('toast').hidden=false;clearTimeout(toastTimer);toastTimer=setTimeout(()=>$('toast').hidden=true,4000);}
function fail(s){if(state.ready&&state.running)worker?.postMessage({type:'pause'});$('error').textContent=s;$('error').hidden=false;state.running=false;updateButtons();}
function readFields(){const p={seed:state.p?.seed??12345};for(const el of fields){if(!el.checkValidity()){el.reportValidity();throw Error('Перевірте параметр '+el.dataset.p);}p[el.dataset.p]=el.tagName==='SELECT'?el.value:Number(el.value);}return p;}
function writeFields(p){for(const el of fields)if(p[el.dataset.p]!==undefined){const v=p[el.dataset.p];if(el.type==='range'){el.min=Math.min(Number(el.min),v);el.max=Math.max(Number(el.max),v);if(el.dataset.p==='duration')el.step='.01';}el.value=v;}}
function updateButtons(){ $('start').disabled=!state.ready||state.running;$('pause').disabled=!state.running;
 const mode=fields.find(e=>e.dataset.p==='mode').value,initial=fields.find(e=>e.dataset.p==='initial').value;
 for(const el of fields){const k=el.dataset.p;el.disabled=state.started||(!['free','bath'].includes(mode)?false:['Tend','duration','after'].includes(k))||(k==='T'&&mode!=='bath')||(k==='Tstart'&&mode==='bath')||(k==='gamma'&&mode==='free')||(k==='seeds'&&initial!=='domains')||(k==='noise'&&initial==='random');}
 $('status').textContent=state.running?'RUN':'PAUSE';$('statusPill').classList.toggle('running',state.running);
}
function recycle(frame){if(frame?.buffer.byteLength)worker.postMessage({type:'recycle',buffer:frame.buffer},[frame.buffer]);}
function initialize(p){clearTimeout(fieldTimer);state.inFlight=false;state.generation++;state.ready=false;state.running=false;state.started=false;state.records=[];state.shots=[];state.selected=null;state.nextShot=0;state.shotInterval=Math.max(.25,(p?.dt||.01)*(p?.measureEvery||50));state.time=0;state.step=0;state.rate=0;recycle(state.frame);state.frame=null;state.dirty=state.chartsDirty=true;$('error').hidden=true;syncTimeline();updateButtons();worker.postMessage({type:'init',p,generation:state.generation});}
function appendRecords(records){for(const r of records||[]){const a=state.records;if(a.length&&r.step===a[a.length-1].step)a[a.length-1]=r;else a.push(r);}if(state.records.length>20000){const a=state.records;state.records=a.filter((_,i)=>i===0||i%2===0||i===a.length-1);}if(records?.length)state.chartsDirty=true;}
function capture(){const s=state;if(!s.frame)return;// Budget for the frame history. On low-memory devices (phones, older
// laptops) take a smaller one so that at N = 48, where a single frame
// is about 1.8 MB, the history does not eat the whole heap.
// navigator.deviceMemory is not available everywhere; without it the
// previous 64 MB budget stands.
 const a=s.shots,budget=(navigator.deviceMemory&&navigator.deviceMemory<=4?24:64)*1024*1024,cap=Math.max(3,Math.min(1200,Math.floor(budget/s.frame.byteLength)));
 if(a.length&&a[a.length-1].t===s.time)return;
 if(!a.length||s.time>=s.nextShot||!s.running){a.push({t:s.time,values:s.frame.slice()});s.nextShot=s.time+s.shotInterval;}
 if(a.length>cap){const selectedTime=s.selected===null?null:a[s.selected]?.t;s.shots=a.filter((_,i)=>i===0||i%2===0||i===a.length-1);if(selectedTime!==null)s.selected=s.shots.reduce((best,x,i)=>Math.abs(x.t-selectedTime)<Math.abs(s.shots[best].t-selectedTime)?i:best,0);s.shotInterval*=2;s.nextShot=s.time+s.shotInterval;}
 syncTimeline();
}
function selectedRecord(){const a=state.records;if(!a.length)return null;if(state.selected===null)return a[a.length-1];const t=state.shots[state.selected]?.t??state.time;let lo=0,hi=a.length-1;while(lo<hi){const m=(lo+hi)>>1;if(a[m].t<t)lo=m+1;else hi=m;}return lo>0&&Math.abs(a[lo-1].t-t)<Math.abs(a[lo].t-t)?a[lo-1]:a[lo];}
function pause(){if(!state.ready)return;state.running=false;worker.postMessage({type:'pause'});updateButtons();}
function chooseShot(index){pause();state.selected=Math.max(0,Math.min(state.shots.length-1,index));state.dirty=state.chartsDirty=true;}
function download(blob,name){const url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),10000);}
const stamp=()=>new Date().toISOString().replace(/[:.]/g,'-');
function initializeWorker(){try{workerURL=URL.createObjectURL(new Blob([$('workerSource').textContent],{type:'text/javascript'}));worker=new Worker(workerURL);worker.onerror=e=>{state.ready=false;fail('Не вдалося виконати фізичне ядро: '+e.message);};worker.onmessage=({data:m})=>{
 if(m.generation!==state.generation){if(m.buffer)recycle(new Float32Array(m.buffer));return;}
 if(m.type==='error'){state.ready=false;fail(m.message);return;}
 if(m.type==='ready'){state.p=m.p;state.ready=true;state.shotInterval=Math.max(.25,m.p.dt*m.p.measureEvery);writeFields(m.p);$('slice').max=m.p.N-1;$('slice').value=Math.floor(m.p.N/2);$('sliceLabel').textContent=$('slice').value;updateButtons();return;}
 appendRecords(m.records);
 if(m.type==='frame'){state.inFlight=false;recycle(state.frame);state.frame=new Float32Array(m.buffer);state.time=m.time;state.step=m.step;state.rate=m.rate;if(!state.started)state.running=false;capture();state.dirty=true;}
 };initialize(readFields());}catch(e){fail('Не вдалося запустити Worker. '+e.message);}}
$('start').onclick=()=>{if(!state.ready)return;state.selected=null;state.started=true;state.running=true;worker.postMessage({type:'run'});state.dirty=state.chartsDirty=true;updateButtons();};
$('pause').onclick=pause;
$('reset').onclick=()=>{try{initialize(readFields());}catch(e){fail(e.message);}};
let fieldTimer;for(const el of fields)el.addEventListener('change',()=>{if(state.started)return;if(el.dataset.p==='mode'&&['cool','quench','heat','heat_quench'].includes(el.value))fields.find(e=>e.dataset.p==='duration').value=(el.value==='quench'||el.value==='heat_quench')?2:100;updateButtons();clearTimeout(fieldTimer);state.ready=false;updateButtons();fieldTimer=setTimeout(()=>{try{initialize(readFields());}catch(e){fail(e.message);}},150);});
const SPEEDS=[0.15, 0.3, 0.6, 1, 2, 4, 8];const SPEED_BASE=5;let speedAcc=0,workerSpeed=5;
$('speed').oninput=()=>{$('speedLabel').textContent=SPEEDS[+$('speed').value]+'×';speedAcc=0;};
function speedSteps(){speedAcc+=SPEEDS[+$('speed').value]*SPEED_BASE;const k=Math.floor(speedAcc);speedAcc-=k;return Math.min(50,k);}
/* Синя заповнена частина смуги часу — як у 1D та 2D. Нативний range
   сам її не малює, тому відсоток передаємо в CSS через --fill. */
function syncTimeline(){
 const t=$('timeline'),n=state.shots.length;
 // Поки історії немає або вона з однієї точки, шкала показує «кінець»:
 // повзунок праворуч, смуга заповнена. Так само поводяться 1D і 2D,
 // де при одній точці відсоток береться рівним 100.
 if(n<=1){t.max=1;t.value=1;t.style.setProperty('--fill','100%');return;}
 t.max=n-1;
 if(state.selected===null)t.value=n-1;
 t.style.setProperty('--fill',(Number(t.value)/(n-1)*100)+'%');
}
$('timeline').oninput=()=>{if(state.shots.length<2){syncTimeline();return;}chooseShot(Number($('timeline').value));syncTimeline();};$('live').onclick=()=>{state.selected=null;state.dirty=state.chartsDirty=true;syncTimeline();};
$('csvBtn').onclick=()=>{if(!state.records.length)return toast('Ще немає вимірювань');const keys=['t','step','E','K','U','T','target','S','H','Hmax','entropy','entropySamples','ell','domains','largest','B','entropyRaw','drift','maxNorm','maxTangent','E_as','K_as','U_as','S_as','entropy_as','ell_as','ellNorm_as'];const lines=['# rotators3D v1; I=U0=kB=1; E,K,U per rotor','# rng=mulberry32; thermostat noise: ziggurat; initial state: polar method','# entropy=angle_kernel_kappa16, leave-one-out','# U=1-(n.n)^2=(2/3)(1-P2): T here = (2/3) T* of the standard Lebwohl-Lasher normalisation','# Hmax=-ln(integral_0^1 exp(16*(u*u-1))du)','# averages=last max(1,floor(0.2*n)) retained points up to each time; ell_as in lattice units','# parameters='+JSON.stringify(state.p),keys.join(',')];for(const r of movingAverageRecords(state.records)){r.ellNorm_as=r.ell_as/state.p.N;lines.push(keys.map(k=>r[k]??'').join(','));}download(new Blob(['\uFEFF'+lines.join('\n')],{type:'text/csv;charset=utf-8'}),'rotators3D-'+stamp()+'.csv');};
for(const [button,show] of [['tabSim',true],['tabDocs',false]])$(button).onclick=()=>{$('simPage').hidden=!show;$('docs').hidden=show;$('simPage').classList.toggle('active',show);$('docs').classList.toggle('active',!show);$('tabSim').classList.toggle('active',show);$('tabDocs').classList.toggle('active',!show);$('tabSim').setAttribute('aria-pressed',show);$('tabDocs').setAttribute('aria-pressed',!show);state.dirty=state.chartsDirty=true;};
// Direct WebGL2 instancing: one opaque box per director; no network dependencies.
const canvas=$('scene'),camera={yaw:.65,pitch:.4,zoom:.72};let renderer=null;
function project(x,y,z){const c=Math.cos(camera.yaw),s=Math.sin(camera.yaw),C=Math.cos(camera.pitch),S=Math.sin(camera.pitch),X=c*x+s*z,Z=-s*x+c*z;return [X,C*y-S*Z,S*y+C*Z];}
function orientationColor(x,y,z){return [.23+.64*x*x+.08*y*z,.25+.61*y*y+.08*x*z,.29+.58*z*z+.08*x*y];}
let instanceData=new Float32Array(0);
/* Довжина палички у частках кроку ґратки — те саме, що ARM_FRACTION
   у 1D та 2D ротаторах. 1.0 — сусідні палички стикаються кінцями.
   Крок ґратки в координатах сцени дорівнює spacing = 2/N, тож
   півдовжина палички становить ROD_FRACTION/2 одиниць spacing. */
const ROD_FRACTION=1.15;

/* Межі вмісту канви: прямокутник пікселів, що відрізняються від
   кольору фону bg, із запасом pad. Канва 3D непрозора (alpha:false)
   і залита суцільним #f9fafc, тому шукаємо саме відмінність від фону,
   а не alpha. Повертає null, якщо піксели недоступні або канва порожня. */
function contentBounds(src,pad,bg,tol){
 const w=src.width,h=src.height;
 const tmp=document.createElement('canvas');tmp.width=w;tmp.height=h;
 const g=tmp.getContext('2d');g.drawImage(src,0,0);
 let data;try{data=g.getImageData(0,0,w,h).data;}catch(e){return null;}
 const t=tol==null?6:tol;
 let minX=w,minY=h,maxX=-1,maxY=-1;
 for(let y=0;y<h;y++){const row=y*w*4;
  for(let x=0;x<w;x++){const k=row+x*4;
   if(data[k+3]!==0&&(Math.abs(data[k]-bg[0])>t||Math.abs(data[k+1]-bg[1])>t||Math.abs(data[k+2]-bg[2])>t)){
    if(x<minX)minX=x;if(x>maxX)maxX=x;if(y<minY)minY=y;if(y>maxY)maxY=y;}}}
 if(maxX<0)return null;
 const p=Math.max(0,pad|0);
 const x0=Math.max(0,minX-p),y0=Math.max(0,minY-p);
 const x1=Math.min(w-1,maxX+p),y1=Math.min(h-1,maxY+p);
 return {x:x0,y:y0,w:x1-x0+1,h:y1-y0+1};
}

function rodData(values){const N=state.p.N,M=N**3,view=$('view').value,stride=Number($('density').value),layer=Number($('slice').value),half=(Number($('thickness').value)-1)/2; if(instanceData.length!==M*9)instanceData=new Float32Array(M*9);const out=instanceData;let at=0;
 // Елементи сторінки читаються один раз на кадр, а не на кожну паличку;
 // колір пишеться просто в масив, без проміжних об'єктів.
 const byEnergy=$('color').value==='energy',volume=view==='volume',ax=view==='xy'?2:view==='xz'?1:0,sx=view!=='yz',sy=view!=='xz',sz=view!=='xy',scale=2/N,shift=(N-1)/2,M3=3*M;
 for(let z=0;z<N;z++){if(sz&&z%stride)continue;if(!volume&&ax===2&&Math.abs(z-layer)>half)continue;const pz=scale*(z-shift);
 for(let y=0;y<N;y++){if(sy&&y%stride)continue;if(!volume&&ax===1&&Math.abs(y-layer)>half)continue;const py=scale*(y-shift),row=(z*N+y)*N;
 for(let x=0;x<N;x++){if(sx&&x%stride)continue;if(!volume&&ax===0&&Math.abs(x-layer)>half)continue;
 const i=row+x,k=3*i,nx=values[k],ny=values[k+1],nz=values[k+2];
 out[at]=scale*(x-shift);out[at+1]=py;out[at+2]=pz;out[at+3]=nx;out[at+4]=ny;out[at+5]=nz;
 if(byEnergy){const u=Math.max(0,Math.min(1,values[M3+i]));if(u<.5){out[at+6]=.15+1.5*u;out[at+7]=.36+1.0*u;out[at+8]=.85-1.25*u;}else{out[at+6]=.9;out[at+7]=.86-1.35*(u-.5);out[at+8]=.225-.25*(u-.5);}}
 else{out[at+6]=.23+.64*nx*nx+.08*ny*nz;out[at+7]=.25+.61*ny*ny+.08*nx*nz;out[at+8]=.29+.58*nz*nz+.08*nx*ny;}
 at+=9;}}}
 return out.subarray(0,at);}
function makeGL(){const gl=canvas.getContext('webgl2',{antialias:true,alpha:false,preserveDrawingBuffer:true});if(!gl)return null;
 function program(vs,fs){const p=gl.createProgram();for(const [type,src] of [[gl.VERTEX_SHADER,vs],[gl.FRAGMENT_SHADER,fs]]){const s=gl.createShader(type);gl.shaderSource(s,src);gl.compileShader(s);if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));gl.attachShader(p,s);gl.deleteShader(s);}gl.linkProgram(p);if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(p));return p;}
 const transform=`uniform vec4 camera; vec3 turn(vec3 p){float c=cos(camera.x),s=sin(camera.x),C=cos(camera.y),S=sin(camera.y);vec3 q=vec3(c*p.x+s*p.z,p.y,-s*p.x+c*p.z);return vec3(q.x,C*q.y-S*q.z,S*q.y+C*q.z);} vec4 screen(vec3 p){vec3 q=turn(p);return vec4(q.x*camera.z/camera.w,q.y*camera.z,-q.z*.2,1.);}`;
 const p=program(`#version 300 es\nprecision highp float;layout(location=0) in vec3 vertex;layout(location=1) in vec3 normal;layout(location=2) in vec3 center;layout(location=3) in vec3 direction;layout(location=4) in vec3 color;uniform float spacing;${transform}out vec3 tint;out vec3 norm;void main(){vec3 d=normalize(direction);vec3 ref=abs(d.z)<.9?vec3(0,0,1):vec3(0,1,0);vec3 u=normalize(cross(ref,d));vec3 v=cross(d,u);mat3 basis=mat3(u,v,d);gl_Position=screen(center+spacing*basis*vertex);norm=turn(basis*normal);tint=color;}`,`#version 300 es\nprecision highp float;in vec3 tint;in vec3 norm;out vec4 frag;void main(){float light=.55+.45*max(0.,dot(normalize(norm),normalize(vec3(-.3,.6,1.))));frag=vec4(tint*light,1.);}`);
 const box=[];const faces=[[[1,0,0],[[1,-1,-1],[1,1,-1],[1,1,1],[1,-1,1]]],[[-1,0,0],[[-1,-1,1],[-1,1,1],[-1,1,-1],[-1,-1,-1]]],[[0,1,0],[[-1,1,-1],[-1,1,1],[1,1,1],[1,1,-1]]],[[0,-1,0],[[-1,-1,1],[-1,-1,-1],[1,-1,-1],[1,-1,1]]],[[0,0,1],[[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]]],[[0,0,-1],[[1,-1,-1],[-1,-1,-1],[-1,1,-1],[1,1,-1]]]];
 for(const [n,verts] of faces)for(const i of [0,1,2,0,2,3])box.push(verts[i][0]*.055,verts[i][1]*.055,verts[i][2]*(ROD_FRACTION*.5),...n);
 const vao=gl.createVertexArray();gl.bindVertexArray(vao);const geometry=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,geometry);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(box),gl.STATIC_DRAW);for(let a=0;a<2;a++){gl.enableVertexAttribArray(a);gl.vertexAttribPointer(a,3,gl.FLOAT,false,24,a*12);}
 const instances=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,instances);for(let a=2;a<=4;a++){gl.enableVertexAttribArray(a);gl.vertexAttribPointer(a,3,gl.FLOAT,false,36,(a-2)*12);gl.vertexAttribDivisor(a,1);}
 const lineP=program(`#version 300 es\nprecision highp float;layout(location=0) in vec3 position;${transform}void main(){gl_Position=screen(position);}`,`#version 300 es\nprecision highp float;out vec4 frag;void main(){frag=vec4(.76,.79,.83,1.);}`);
 const lines=[];for(let a=0;a<3;a++)for(const b of [-1,1])for(const c of [-1,1]){const start=[0,0,0],end=[0,0,0];start[a]=-1;end[a]=1;start[(a+1)%3]=end[(a+1)%3]=b;start[(a+2)%3]=end[(a+2)%3]=c;lines.push(...start,...end);}
 const lineVao=gl.createVertexArray();gl.bindVertexArray(lineVao);const lineBuf=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,lineBuf);gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(lines),gl.STATIC_DRAW);gl.enableVertexAttribArray(0);gl.vertexAttribPointer(0,3,gl.FLOAT,false,12,0);
 const cam=gl.getUniformLocation(p,'camera'),space=gl.getUniformLocation(p,'spacing'),lineCam=gl.getUniformLocation(lineP,'camera');let count=0;
 return {name:'WebGL2 · instancing',upload(data){count=data.length/9;gl.bindBuffer(gl.ARRAY_BUFFER,instances);gl.bufferData(gl.ARRAY_BUFFER,data,gl.DYNAMIC_DRAW);},draw(){gl.viewport(0,0,canvas.width,canvas.height);gl.clearColor(.976,.98,.988,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);gl.enable(gl.DEPTH_TEST);const args=[camera.yaw,camera.pitch,camera.zoom,canvas.width/canvas.height];gl.useProgram(lineP);gl.uniform4f(lineCam,...args);gl.bindVertexArray(lineVao);gl.drawArrays(gl.LINES,0,24);if(state.p){gl.useProgram(p);gl.uniform4f(cam,...args);gl.uniform1f(space,2/state.p.N);gl.bindVertexArray(vao);gl.drawArraysInstanced(gl.TRIANGLES,0,36,count);}},count:()=>count};
}
/* Запасний рендерер на 2D-канві — для пристроїв без WebGL2.
   ------------------------------------------------------------
   Вимірювання при N = 30 (27 000 паличок) показали, де був затор:
     27 000 окремих ctx.stroke()      — 191 мс
     ті самі відрізки одним шляхом    — 1.4 мс
   Тобто все впиралося не в растеризацію, а в кількість викликів.
   Плюс project() рахував синус і косинус камери для КОЖНОЇ палички
   (4 млн тригонометричних викликів на кадр), на кожну паличку
   створювалися об'єкт і два масиви, а колір щоразу збирався в рядок.

   Тепер: камера рахується один раз на кадр; координати лежать у
   плоских Float32Array, які живуть між кадрами; палички групуються
   у пакети за парою (шар глибини, огрублений колір) і кожен пакет
   малюється одним шляхом. Порядок ззаду наперед зберігається з
   точністю до шару — 24 шари на глибину куба, тобто близько двох
   площин ґратки. Сортування — порозрядне підрахунком, без компаратора.
   Разом це дає близько 3 мс замість 52 мс на кадр при N = 30. */
const CV_SLABS=24;              // шарів глибини (порядок малювання)
const CV_LEVELS=6;              // рівнів на канал кольору
const CV_KEYS=CV_LEVELS*CV_LEVELS*CV_LEVELS;

function makeCanvas(){
 const ctx=canvas.getContext('2d');
 let data=new Float32Array();
 let seg=new Float32Array(0),depth=new Float32Array(0),key=new Int32Array(0),
     ord=new Int32Array(0),cnt=new Int32Array(CV_SLABS*CV_KEYS+1),pos=new Int32Array(CV_SLABS*CV_KEYS+1);
 const palette=new Array(CV_KEYS);
 for(let r=0;r<CV_LEVELS;r++)for(let g=0;g<CV_LEVELS;g++)for(let b=0;b<CV_LEVELS;b++)
  palette[(r*CV_LEVELS+g)*CV_LEVELS+b]='rgb('+Math.round(r*255/(CV_LEVELS-1))+','
   +Math.round(g*255/(CV_LEVELS-1))+','+Math.round(b*255/(CV_LEVELS-1))+')';
 const q=v=>{const t=(v*(CV_LEVELS-1)+.5)|0;return t<0?0:t>CV_LEVELS-1?CV_LEVELS-1:t;};

 return{name:'Canvas · спрощений вигляд',upload(a){data=a;},count:()=>data.length/9,
 draw(){
  if(!ctx)return;
  const w=canvas.width,h=canvas.height,scale=h*.5*camera.zoom;
  ctx.fillStyle='#f9fafc';ctx.fillRect(0,0,w,h);
  const n=data.length/9;if(!n||!state.p)return;
  if(ord.length!==n){seg=new Float32Array(n*4);depth=new Float32Array(n);key=new Int32Array(n);ord=new Int32Array(n);}

  const cy=Math.cos(camera.yaw),sy=Math.sin(camera.yaw),
        cp=Math.cos(camera.pitch),sp=Math.sin(camera.pitch);
  const len=ROD_FRACTION/state.p.N,hw=w/2,hh=h/2;
  let dmin=Infinity,dmax=-Infinity;

  for(let i=0,k=0,o=0;i<n;i++,k+=9,o+=4){
   const x=data[k],y=data[k+1],z=data[k+2],
         dx=len*data[k+3],dy=len*data[k+4],dz=len*data[k+5];
   let X=cy*(x-dx)+sy*(z-dz),Z=-sy*(x-dx)+cy*(z-dz);
   seg[o]=hw+scale*X;seg[o+1]=hh-scale*(cp*(y-dy)-sp*Z);
   X=cy*(x+dx)+sy*(z+dz);Z=-sy*(x+dx)+cy*(z+dz);
   seg[o+2]=hw+scale*X;seg[o+3]=hh-scale*(cp*(y+dy)-sp*Z);
   Z=-sy*x+cy*z;const d=sp*y+cp*Z;depth[i]=d;
   if(d<dmin)dmin=d;if(d>dmax)dmax=d;
   key[i]=(q(data[k+6])*CV_LEVELS+q(data[k+7]))*CV_LEVELS+q(data[k+8]);
  }

  // Ключ сортування: шар глибини (старші розряди) + колір (молодші).
  const span=(dmax-dmin)||1;
  cnt.fill(0);
  for(let i=0;i<n;i++){
   let sl=((depth[i]-dmin)/span*(CV_SLABS-1)+.5)|0;
   if(sl<0)sl=0;else if(sl>CV_SLABS-1)sl=CV_SLABS-1;
   key[i]+=sl*CV_KEYS;cnt[key[i]+1]++;
  }
  for(let i=0;i<cnt.length-1;i++)cnt[i+1]+=cnt[i];
  pos.set(cnt);
  for(let i=0;i<n;i++)ord[pos[key[i]]++]=i;

  ctx.lineCap='round';ctx.lineWidth=Math.max(1,scale*.16/state.p.N);
  let i=0;
  while(i<n){
   const kk=key[ord[i]];
   ctx.strokeStyle=palette[kk%CV_KEYS];
   ctx.beginPath();
   let j=i;
   while(j<n&&key[ord[j]]===kk){const o=ord[j]*4;
    ctx.moveTo(seg[o],seg[o+1]);ctx.lineTo(seg[o+2],seg[o+3]);j++;}
   ctx.stroke();i=j;
  }
 }};
}
try{renderer=makeGL()||makeCanvas();$('rendererLabel').textContent=renderer.name;}catch(e){fail('Не вдалося створити 3D-відображення: '+e.message);}
canvas.addEventListener('webglcontextlost',e=>{e.preventDefault();pause();toast('Графічний контекст втрачено. Очікуємо відновлення.');});canvas.addEventListener('webglcontextrestored',()=>{renderer=makeGL();state.dirty=true;});
let dragging=null;canvas.onpointerdown=e=>{dragging={x:e.clientX,y:e.clientY};canvas.setPointerCapture(e.pointerId);};canvas.onpointermove=e=>{if(!dragging)return;camera.yaw+=(e.clientX-dragging.x)*.007;camera.pitch=Math.max(-Math.PI/2,Math.min(Math.PI/2,camera.pitch+(e.clientY-dragging.y)*.007));dragging={x:e.clientX,y:e.clientY};state.dirty=true;};canvas.onpointerup=canvas.onpointercancel=()=>dragging=null;
canvas.addEventListener('wheel',e=>{e.preventDefault();camera.zoom=Math.max(.15,Math.min(4,camera.zoom*Math.exp(-e.deltaY*.001)));state.dirty=true;},{passive:false});
function front(){const view=$('view').value;camera.yaw=view==='yz'?Math.PI/2:0;camera.pitch=view==='xz'?Math.PI/2:0;state.dirty=true;}
$('front').onclick=front;$('cameraReset').onclick=()=>{Object.assign(camera,{yaw:.65,pitch:.4,zoom:.72});state.dirty=true;};
$('view').onchange=()=>{$('sliceControls').hidden=$('view').value==='volume';if($('view').value!=='volume')front();state.dirty=true;};
for(const id of ['color','density','slice','thickness'])$(id).oninput=()=>{$('sliceLabel').textContent=$('slice').value;state.dirty=true;};
$('orderPng').onclick=()=>{drawCharts();const source=$('orderGraph'),out=document.createElement('canvas');out.width=source.width;out.height=source.height+70;const g=out.getContext('2d');g.fillStyle='#fff';g.fillRect(0,0,out.width,out.height);g.fillStyle='#1d1d1f';g.font='18px system-ui';g.fillText('Порядок · ентропія · область',20,26);for(const [i,color,label] of [[0,'#1d8348','S'],[1,'#b7791f','H/Hₘₐₓ'],[2,'#7c5fb8','ℓ/N']]){g.fillStyle=color;g.fillText('— '+label,20+i*140,54);}g.drawImage(source,0,70);out.toBlob(b=>{if(b)download(b,'rotators3D-order-'+stamp()+'.png');},'image/png');};
$('png').onclick=()=>{try{drawScene();const dpr=window.devicePixelRatio||1,BG=[249,250,252];const box=contentBounds(canvas,Math.round(8*dpr),BG,6)||{x:0,y:0,w:canvas.width,h:canvas.height};const out=document.createElement('canvas');out.width=box.w;out.height=box.h;const g=out.getContext('2d');g.fillStyle='#f9fafc';g.fillRect(0,0,box.w,box.h);g.drawImage(canvas,box.x,box.y,box.w,box.h,0,0,box.w,box.h);out.toBlob(b=>{if(b)download(b,'rotators3D-'+stamp()+'.png');else toast('Не вдалося зберегти зображення');},'image/png');}catch(e){fail(e.message);}};
function sizeCanvas(c){const rect=c.getBoundingClientRect(),dpr=Math.min(2,window.devicePixelRatio||1),w=Math.max(1,Math.round(rect.width*dpr)),h=Math.max(1,Math.round(rect.height*dpr));if(c.width!==w||c.height!==h){c.width=w;c.height=h;}return{w:rect.width,h:rect.height,dpr};}


function drawScene(){if(!renderer||$('simPage').hidden)return;sizeCanvas(canvas);const shot=state.selected===null?null:state.shots[state.selected],values=shot?.values||state.frame;if(values&&state.p)renderer.upload(rodData(values));else renderer.upload(new Float32Array(0));renderer.draw();if(shot){$('timeLabel').textContent='t = '+shot.t.toFixed(2);$('live').hidden=false;}else{$('timeLabel').innerHTML='<span class="live">live</span>';$('live').hidden=true;}$('colorLegend').textContent=$('color').value==='energy'?'Неузгодженість: синій 0 → жовтий 0.5 → червоний 1':'Однаковий колір для n та −n';$('rendererLabel').textContent=renderer.name+(values?' · '+renderer.count().toLocaleString('uk-UA')+' паличок':'');}
// Canvas graphs use bounded scientific-time records, independently of display frames.
function plot(id,series,opts={}){const c=$(id),{w,h,dpr}=sizeCanvas(c),g=c.getContext('2d');g.setTransform(dpr,0,0,dpr,0,0);g.clearRect(0,0,w,h);if(w<20||h<20)return;const box={l:52,r:w-18,t:16,b:h-31};let xmin=opts.xmin??0,xmax=opts.xmax??1,ymin=opts.ymin??Infinity,ymax=opts.ymax??-Infinity;
 for(const s of series)for(const [x,y] of s.points)if(Number.isFinite(y)){if(opts.ymin===undefined)ymin=Math.min(ymin,y);if(opts.ymax===undefined)ymax=Math.max(ymax,y);}
 if(!Number.isFinite(ymin)){ymin=0;ymax=1;}if(ymax-ymin<1e-8)ymax=ymin+1;if(opts.ymin===undefined||opts.ymax===undefined){const pad=(ymax-ymin)*.08;if(opts.ymin===undefined)ymin-=pad;if(opts.ymax===undefined)ymax+=pad;}if(xmax<=xmin)xmax=xmin+1;
 const X=x=>box.l+(x-xmin)/(xmax-xmin)*(box.r-box.l),Y=y=>box.b-(y-ymin)/(ymax-ymin)*(box.b-box.t),fmt=v=>Math.abs(v)>=1000?v.toExponential(1):Number(v.toPrecision(3)).toString();g.font='11px system-ui';g.lineWidth=1;
 for(let i=0;i<=4;i++){const y=ymin+(ymax-ymin)*i/4,py=Y(y);g.strokeStyle='#e1e3e8';g.beginPath();g.moveTo(box.l,py);g.lineTo(box.r,py);g.stroke();g.fillStyle='#6e6e73';g.textAlign='right';g.fillText(fmt(y),box.l-8,py+4);const x=xmin+(xmax-xmin)*i/4;g.textAlign='center';g.fillText(fmt(x),X(x),h-11);}
 g.save();g.beginPath();g.rect(box.l,box.t,box.r-box.l,box.b-box.t);g.clip();for(const s of series){g.strokeStyle=s.color;g.lineWidth=s.width||1.8;g.setLineDash(s.dashed?[5,4]:[]);g.beginPath();let active=false;const stride=Math.max(1,Math.floor(s.points.length/Math.max(1,w*2)));for(let i=0;i<s.points.length;i+=stride){const [x,y]=s.points[i];if(!Number.isFinite(y)){active=false;continue;}if(active)g.lineTo(X(x),Y(y));else{g.moveTo(X(x),Y(y));active=true;}}const last=s.points.at(-1);if(last&&Number.isFinite(last[1])&&active)g.lineTo(X(last[0]),Y(last[1]));g.stroke();if(s.points.length===1&&Number.isFinite(s.points[0][1])){g.fillStyle=s.color;g.beginPath();g.arc(X(s.points[0][0]),Y(s.points[0][1]),3,0,Math.PI*2);g.fill();}}
 g.setLineDash([]);if(opts.cursor!==undefined){const cx=X(opts.cursor);/* Той самий курсор, що в 1D та 2D ротаторах: тонкий пунктир
   кольору rgba(217,119,87,.5) і крапка-маркер на верхній межі. */
g.strokeStyle='rgba(217, 119, 87, 0.5)';g.lineWidth=1;g.setLineDash([3,3]);g.beginPath();g.moveTo(cx,box.t);g.lineTo(cx,box.b);g.stroke();g.setLineDash([]);g.fillStyle='rgba(196, 95, 61, 0.9)';g.beginPath();g.arc(cx,box.t+2,3,0,2*Math.PI);g.fill();}g.restore();g.fillStyle='#6e6e73';g.textAlign='right';g.fillText(opts.xlabel||'t',w-5,h-10);if(opts.ylabel){g.save();g.translate(12,(box.t+box.b)/2);g.rotate(-Math.PI/2);g.textAlign='center';g.fillText(opts.ylabel,0,0);g.restore();}}
function movingAverageRecords(records){
 const keys=['E','K','U','S','entropy','ell'];
 const sums=Object.fromEntries(keys.map(k=>[k,[0]]));
 return records.map((r,i)=>{const count=i+1,window=Math.max(1,Math.floor(count*.2)),start=count-window,out={...r};
 for(const key of keys){const prefix=sums[key];prefix.push(prefix[i]+r[key]);out[key+'_as']=(prefix[count]-prefix[start])/window;}return out;});
}
function drawCharts(){if($('simPage').hidden)return;const a=state.records,r=selectedRecord(),range={xmin:a[0]?.t??0,xmax:a.at(-1)?.t??1},cursor=hoverT!==null?hoverT:(state.selected===null?undefined:state.shots[state.selected]?.t);const s=(k,color,convert=v=>v,dashed=false,width=0)=>({color,dashed,width,points:a.map(r=>[r.t,r[k]===null?null:convert(r[k])])});
 plot('energyGraph',[s('E','#1d1d1f'),s('K','#0066cc'),s('U','#c45f3d')],{...range,cursor});plot('orderGraph',[s('S','#1d8348'),s('entropy','#b7791f'),s('ell','#7c5fb8',v=>v/(state.p?.N||16))],{...range,ymin:0,ymax:1,cursor,ylabel:'S · H/Hₘₐₓ · ℓ/N'});

 if(r){$('statTime').textContent=r.t.toFixed(2);$('observationStep').textContent=r.step.toLocaleString('uk-UA');$('observationMode').textContent=({free:'вільна еволюція',bath:'стала температура',quench:'загартовування',cool:'повільне охолодження',heat:'повільне нагрівання',heat_quench:'швидке нагрівання'})[state.p.mode]||state.p.mode;for(const [id,key] of Object.entries({statS:'S',statT:'T',statEll:'ell',statE:'E',statK:'K',statU:'U',statDomains:'domains',statLargest:'largest',statB:'B'}))$(id).textContent=key==='domains'?r[key].toLocaleString('uk-UA'):key==='largest'?(100*r[key]).toFixed(1)+'%':r[key].toFixed(3);}
}
for(const id of ['energyGraph','orderGraph'])$(id).onclick=e=>{if(!state.shots.length)return;const rect=e.currentTarget.getBoundingClientRect(),u=Math.max(0,Math.min(1,(e.clientX-rect.left-52)/(rect.width-70))),a=state.records,t=(a[0]?.t||0)+u*((a.at(-1)?.t||0)-(a[0]?.t||0));let index=0,best=Infinity;state.shots.forEach((s,i)=>{if(Math.abs(s.t-t)<best){best=Math.abs(s.t-t);index=i;}});$('timeline').value=index;chooseShot(index);syncTimeline();};

/* Підказка з числами під курсором — як у 1D та 2D ротаторах.
   Стилі (.crosshair-tooltip, .ct-*) уже є в таблиці стилів цієї моделі. */
const crosshairTooltip=document.createElement('div');crosshairTooltip.className='crosshair-tooltip';document.body.appendChild(crosshairTooltip);
let hoverT=null;
function recordAtTime(t){const a=state.records;if(!a.length)return null;let lo=0,hi=a.length-1;while(lo<hi){const m=(lo+hi)>>1;if(a[m].t<t)lo=m+1;else hi=m;}return lo>0&&Math.abs(a[lo-1].t-t)<Math.abs(a[lo].t-t)?a[lo-1]:a[lo];}
function hideCrosshair(){if(hoverT!==null){hoverT=null;state.chartsDirty=true;}crosshairTooltip.classList.remove('visible');}
function showCrosshair(e){const a=state.records;if(a.length<2)return hideCrosshair();
 const rect=e.currentTarget.getBoundingClientRect(),xmin=a[0].t,xmax=a.at(-1).t;
 const u=(e.clientX-rect.left-52)/Math.max(1,rect.width-70);
 if(u<-0.03||u>1.03)return hideCrosshair();
 const r=recordAtTime(xmin+Math.max(0,Math.min(1,u))*(xmax-xmin));if(!r)return hideCrosshair();
 if(hoverT!==r.t){hoverT=r.t;state.chartsDirty=true;}
 crosshairTooltip.replaceChildren();
 const time=document.createElement('div');time.className='ct-time';time.textContent='t = '+r.t.toFixed(3);crosshairTooltip.appendChild(time);
 const N=state.p?.N||16;
 for(const [key,val,color] of [['E/M',r.E,'#1d1d1f'],['K/M',r.K,'#0066cc'],['U/M',r.U,'#c45f3d'],['T',r.T,'#0f8a8a'],['S',r.S,'#1d8348'],['H/H\u2098\u2090\u2093'+(r.entropyRaw>1?' (обрізано)':''),r.entropyRaw??r.entropy,'#b7791f'],['\u2113/N',r.ell/N,'#7c5fb8']]){
  const row=document.createElement('div');row.className='ct-row';
  const k=document.createElement('span');k.className='ct-key';k.textContent=key;k.style.color=color;
  const v=document.createElement('span');v.className='ct-val';v.textContent=Number.isFinite(val)?val.toFixed(4):'\u2014';
  row.append(k,v);crosshairTooltip.appendChild(row);}
 crosshairTooltip.classList.add('visible');
 const tw=crosshairTooltip.offsetWidth,th=crosshairTooltip.offsetHeight;
 let left=e.clientX+16,top=e.clientY+16;
 if(left+tw>innerWidth-12)left=Math.max(12,e.clientX-tw-16);
 if(top+th>innerHeight-12)top=Math.max(12,e.clientY-th-16);
 crosshairTooltip.style.left=left+'px';crosshairTooltip.style.top=top+'px';}
for(const id of ['energyGraph','orderGraph']){const el=$(id);if(el){el.addEventListener('mousemove',showCrosshair);el.addEventListener('mouseleave',hideCrosshair);}}
window.addEventListener('resize',()=>{state.dirty=state.chartsDirty=true;});let lastCharts=0,lastQuality=0;
function tick(now){if(state.dirty&&!$('simPage').hidden){drawScene();state.dirty=false;}if(state.chartsDirty&&now-lastCharts>200&&!$('simPage').hidden){drawCharts();state.chartsDirty=false;lastCharts=now;}if(now-lastQuality>1000){lastQuality=now;}if(state.running&&state.ready&&!state.inFlight&&!document.hidden&&!$('simPage').hidden){const n=speedSteps();if(n>0){if(n!==workerSpeed){workerSpeed=n;worker.postMessage({type:'speed',value:n});}state.inFlight=true;worker.postMessage({type:'advance',generation:state.generation});}}requestAnimationFrame(tick);}
initializeWorker();requestAnimationFrame(tick);

/* ============================================================
   МІСТОК ІНТЕРФЕЙСУ
   ------------------------------------------------------------
   Обчислювальний двигун (воркер + основний скрипт) лишається
   незмінним: він читає значення з нативних <select> та
   <input data-p>. Цей шар лише вдягає їх у вигляд лабораторії:

   - для кожного <select> у .mount будується той самий
     custom-select, що в 1D/2D моделях, із тултіпом-описом;
     вибір записується у прихований нативний select і
     супроводжується подією 'change', тому двигун нічого не
     помічає;
   - повзунки отримують живий числовий відлік;
   - блокування під час прогону віддзеркалює disabled, який
     виставляє двигун, — джерело істини лишається одне.
   ============================================================ */
(function () {
  'use strict';

  const OPTION_INFO = {
    initial: {
      title: 'Початковий стан',
      opts: {
        domains: 'Куб поділено на області періодичним розбиттям Вороного; кількість центрів задає повзунок «Області · старт», кожна область має свою випадкову орієнтацію. Готова доменна структура: зручно стежити за рухом меж між доменами та їх укрупненням. Це приготований стан, а не результат зародкоутворення.',
        random: 'Осі ротаторів незалежні й рівномірні на сфері: рівномірно беруться cos θ та азимут, бо рівномірні обидва кути згустили б напрямки біля полюсів. Орієнтаційного порядку немає зовсім. Початкову температуру швидкостей задає не цей вибір, а режим еволюції, тож для охолодження вони стартують гарячими, а для нагрівання — холодними. Звичайний старт, щоб побачити, як порядок виникає сам.',
        aligned: 'Усі осі спрямовані вздовж Z, з невеликим випадковим відхиленням — його величину задає повзунок «Шум · старт». Повний орієнтаційний порядок. Звідси перевіряють стійкість упорядкованої фази або нагрівають систему, щоб пройти перехід згори.'
      }
    },
    mode: {
      title: 'Режим',
      opts: {
        cool: 'Лінійне зниження температури від початкової до кінцевої за час τ. Довший протокол дає більше часу для релаксації; результат залежить від температур та тертя.',
        heat: 'Дзеркало повільного охолодження: лінійна рампа знизу вгору за той самий час τ. Напрямок задає сам режим, тож порядок T поч і T кін не має значення — рампа завжди йде від меншої до більшої. Старт — холодний стан, перехід проходиться знизу вгору.',
        heat_quench: 'Аналог загартовування навпаки: різка рампа вгору за короткий τ. Порядок не встигає зруйнуватися слідом за температурою, тож видно запізнення — зручно порівнювати з повільним нагріванням при тих самих T.',
        quench: 'Загартовування: лінійне охолодження за короткий час τ. У цій реалізації це скінченний температурний спад, не миттєвий стрибок; результат залежить від τ та тертя.',
        bath: 'Термостат Ланжевена з фіксованими T та γ. Температура фіксується після старту. Для нового досліду натисніть «Скинути».',
        free: 'Без резервуара, чиста NVE-динаміка. Саме тут перевіряється збереження повної енергії інтегратором.'
      }
    },
    after: {
      title: 'Після рампи',
      opts: {
        bath: 'Резервуар лишається приєднаним і тримає кінцеву температуру.',
        free: 'Резервуар вимикається, далі система еволюціонує без термостата.'
      }
    }
  };

  function buildDropdown(select, info) {
    const root = document.createElement('div');
    root.className = 'custom-select';

    const trigger = document.createElement('button');
    trigger.type = 'button';
    trigger.className = 'cs-trigger';
    const current = document.createElement('span');
    current.className = 'cs-current';
    const arrow = document.createElement('span');
    arrow.className = 'cs-arrow';
    arrow.textContent = '▾';
    trigger.append(current, arrow);

    const panel = document.createElement('div');
    panel.className = 'cs-panel';
    panel.hidden = true;
    const list = document.createElement('div');
    list.className = 'cs-options';
    const tip = document.createElement('div');
    tip.className = 'cs-tooltip';
    const tipTitle = document.createElement('div');
    tipTitle.className = 'cs-tooltip-title';
    const tipBody = document.createElement('div');
    tipBody.className = 'cs-tooltip-body';
    tip.append(tipTitle, tipBody);
    panel.append(list, tip);

    const items = [];
    const describe = (value, label) => {
      tipTitle.textContent = label;
      tipBody.textContent = (info && info.opts[value]) || '';
    };

    function sync() {
      const opt = [...select.options].find(o => o.value === select.value);
      current.textContent = opt ? opt.textContent : '';
      items.forEach(el => el.classList.toggle('active', el.dataset.value === select.value));
      root.classList.toggle('is-locked', select.disabled);
      if (trigger.disabled !== select.disabled) trigger.disabled = select.disabled;
    }

    function close() { panel.hidden = true; root.classList.remove('open'); }
    function open() {
      document.querySelectorAll('.custom-select.open').forEach(el => {
        if (el !== root) { el.classList.remove('open'); const p = el.querySelector('.cs-panel'); if (p) p.hidden = true; }
      });
      panel.hidden = false;
      root.classList.add('open');
      const r = trigger.getBoundingClientRect();
      panel.style.top = (r.bottom + 4) + 'px';
      panel.style.left = r.left + 'px';
      panel.style.minWidth = r.width + 'px';
      requestAnimationFrame(() => {
        const pr = panel.getBoundingClientRect();
        if (pr.right > window.innerWidth - 12) {
          panel.style.left = Math.max(12, window.innerWidth - pr.width - 12) + 'px';
        }
      });
      const opt = [...select.options].find(o => o.value === select.value);
      if (opt) describe(select.value, opt.textContent);
    }

    [...select.options].forEach(o => {
      const item = document.createElement('div');
      item.className = 'cs-option';
      item.dataset.value = o.value;
      item.textContent = o.textContent;
      item.addEventListener('mouseenter', () => {
        describe(o.value, o.textContent);
        items.forEach(el => el.classList.remove('hovered'));
        item.classList.add('hovered');
      });
      item.addEventListener('click', () => {
        // Джерело істини — нативний select; двигун читає саме його.
        select.value = o.value;
        select.dispatchEvent(new Event('change', { bubbles: true }));
        select.dispatchEvent(new Event('input', { bubbles: true }));
        sync();
        close();
      });
      items.push(item);
      list.appendChild(item);
    });

    trigger.addEventListener('click', () => {
      if (select.disabled) return;
      panel.hidden ? open() : close();
    });
    document.addEventListener('click', e => { if (!root.contains(e.target)) close(); });
    window.addEventListener('resize', () => { if (!panel.hidden) close(); });

    root.append(trigger, panel);
    select.dataset.bridged = '1';
    return { root, sync };
  }

  const synced = [];

  // Дропдауни у панелі керування
  document.querySelectorAll('.mount[data-for]').forEach(mount => {
    const key = mount.dataset.for;
    const select = document.querySelector(`select[data-p="${key}"]`);
    if (!select) return;
    const label = document.createElement('label');
    label.textContent = (OPTION_INFO[key] && OPTION_INFO[key].title) || key;
    mount.parentElement.insertBefore(label, mount);
    const dd = buildDropdown(select, OPTION_INFO[key]);
    mount.appendChild(dd.root);
    select.style.display = 'none';
    dd.sync();
    synced.push(dd.sync);
  });

  // Живі відліки повзунків
  const FMT = {
    N: v => v, seeds: v => v, measureEvery: v => v, duration: v => v,
    dt: v => (+v).toFixed(3), gamma: v => (+v).toFixed(2),
    Tstart: v => (+v).toFixed(2), Tend: v => (+v).toFixed(2), T: v => (+v).toFixed(2),
    eps: v => (+v).toFixed(2), noise: v => (+v).toFixed(2)
  };
  document.querySelectorAll('input[data-p][type="range"]').forEach(inp => {
    const key = inp.dataset.p;
    const out = document.getElementById('v_' + key);
    const fmt = FMT[key] || (v => v);
    const upd = () => {
      if (out) out.textContent = fmt(inp.value);
      const blk = inp.closest('.slider-block');
      if (blk) blk.classList.toggle('is-locked', inp.disabled);
    };
    inp.addEventListener('input', upd);
    upd();
    synced.push(upd);
  });

  // Двигун вмикає та вимикає поля сам; ми лише віддзеркалюємо це у вигляді.
  const refresh = () => synced.forEach(f => f());
  const target = document.querySelector('.controls-grid');
  if (target) {
    new MutationObserver(refresh).observe(target.parentElement, {
      attributes: true, subtree: true, attributeFilter: ['disabled', 'hidden']
    });
  }
  setInterval(refresh, 400);
})();

(function () {
  let tries = 0;
  function render() {
    if (typeof katex === 'undefined') { if (tries++ < 20) setTimeout(render, 200); return; }
    document.querySelectorAll('.formula-block[data-tex]').forEach(el => {
      try { katex.render(el.getAttribute('data-tex'), el, { throwOnError: false, displayMode: true }); } catch (_) {}
    });
    document.querySelectorAll('.formula-inline[data-tex]').forEach(el => {
      try { katex.render(el.getAttribute('data-tex'), el, { throwOnError: false, displayMode: false }); } catch (_) {}
    });
  }
  render();
  const tab = document.getElementById('tabDocs');
  if (tab) tab.addEventListener('click', () => setTimeout(render, 30));
})();

const HELP_3D={"N":{"title":"N · розмір ґратки","description":"Кількість вузлів уздовж кожної з трьох осей. Ґратка періодична: протилежні грані з’єднані.","formula":"M = N³; 6 сусідів на вузол","notes":["При N = 5 маємо 125 ротаторів.","Збільшення N підвищує витрати обчислень і пам’яті."],"tex":"M = N^3,\\qquad z = 6"},"dt":{"title":"Δt · крок інтегрування","description":"Крок за безрозмірним часом у схемі інтегрування рівнянь руху. Менший крок точніше зберігає енергію у вільній еволюції, але той самий модельний час потребує більше обчислень.","formula":"t = k · Δt","notes":["Похибка енергії у вільній еволюції ~ O(Δt²)","Типове значення: 0.005–0.02","Для швидкості показу змінюйте «швидкість часу», а не Δt"],"tex":"\\Delta t \\in [0.001,\\,0.04], \\qquad \\Delta E \\sim \\mathcal{O}(\\Delta t^2)"},"gamma":{"title":"γ · тертя ланжевенівського термостата","description":"Наскільки сильно ротатори зв’язані з тепловим резервуаром: швидкість затухання кутового моменту і разом з нею амплітуда теплового шуму. Рівноважний стан від γ не залежить, а швидкість його встановлення й кінетика областей — залежать.","formula":"a = exp(−γΔt)","notes":["Діє лише поки термостат увімкнений; у вільній еволюції не використовується","Мале γ — слабкий зв’язок, система довго «пам’ятає» стару температуру","Велике γ — сильне тертя, рух стає дифузійним"],"tex":"\\mathbf L \\leftarrow a\\,\\mathbf L + \\sqrt{T(1-a^2)}\\,\\boldsymbol\\xi_\\perp, \\qquad a = e^{-\\gamma\\,\\Delta t}"},"Tstart":{"title":"T поч · початкова температура","description":"Задає початковий розподіл швидкостей обертання та стартову температуру резервуара. У режимах нагрівання напрямок рампи задає сам режим, тож за старт береться менша з двох температур, хоч як їх розставити.","formula":"T поч ≥ 0","notes":["Не задає початкову орієнтаційну структуру.","У режимі сталої температури використовується T рез."],"tex":"T_{\\text{поч}} \\in [0,\\,5]"},"Tend":{"title":"T кін · кінцева температура","description":"Температура резервуара наприкінці протоколу — охолодження чи нагрівання. У режимах нагрівання це більша з двох заданих температур.","formula":"T резервуара(τ) = T кін","notes":["Температура системи може відставати від заданої.","Не використовується у вільному режимі або режимі сталої температури."],"tex":"T_{\\text{рез}}(\\tau) = T_{\\text{кін}}"},"T":{"title":"T рез · стала температура резервуара","description":"Задана температура термостата в режимі «Стала температура».","formula":"T резервуара = const","notes":["Система обмінюється енергією з резервуаром.","Виміряна температура коливається навколо заданої після релаксації."],"tex":"T_{\\text{рез}} = \\text{const}"},"duration":{"title":"τ · тривалість рампи","description":"Модельний час зміни температури від початкової до кінцевої — однаково для охолодження і для нагрівання. Це не секунди роботи комп’ютера.","formula":"T(t) = T поч + (T кін − T поч) · t/τ","notes":["За замовчуванням τ = 100; при Δt = 0.01 це 10 000 фізичних кроків.","Більше τ — повільніше змінюється температура резервуара, в обидва боки. Це змінює фізичний протокол, а не лише анімацію."],"tex":"T(t) = T_{\\text{поч}} + (T_{\\text{кін}} - T_{\\text{поч}})\\,\\frac{t}{\\tau}"},"eps":{"title":"ε · поріг межі області","description":"Сусідні ротатори належать одній орієнтаційній області, якщо кут між їхніми осями не перевищує ε; інакше між ними межа. Протилежні напрямки осі рівноцінні. Впливає лише на аналіз областей, а не на сили.","formula":"arccos|nᵢ · nⱼ| ≤ ε","notes":["Менший ε → більше меж, менші області","Більший ε → менше меж; надто великий зшиває поле в одну фіктивну область","Задається в радіанах: 0.40 рад ≈ 23°","Можна змінювати будь-коли — аналіз перерахується"],"tex":"\\arccos|\\mathbf n_i\\cdot\\mathbf n_j| \\le \\varepsilon"},"seeds":{"title":"Області · кількість на старті","description":"Кількість центрів початкового розбиття Вороного; кожній області задається власна орієнтація.","formula":"Кількість центрів ≤ M","notes":["Активне лише для початкової доменної структури.","Виявлена кількість областей може відрізнятися через поріг ε."],"tex":"\\text{кількість центрів} \\le M"},"noise":{"title":"Шум · початкові орієнтації","description":"Випадкове відхилення директорів від заданої початкової осі перед нормуванням.","formula":"Шум = 0 → без початкових відхилень","notes":["Це не температура і не шум термостата.","Не використовується для повністю випадкових напрямків."],"tex":"\\mathbf n_i \\propto \\mathbf n_0 + \\sigma\\,\\boldsymbol\\xi_i"},"measureEvery":{"title":"Вимірювання · кожні k кроків","description":"Частота обчислення енергії, порядку, ентропії та зв’язаних областей.","formula":"Δt вимірювань = k · Δt","notes":["1 — вимірювати кожного фізичного кроку; це дорожче.","Більше k — рідше вимірювання, але та сама фізична динаміка."],"tex":"\\Delta t_{\\text{вим}} = k\\,\\Delta t"},"speed":{"title":"Швидкість часу","description":"Темп показу. 1× — п’ять кроків інтегрування на кадр; нижче 1× кадр може не містити жодного кроку, і зміни видно покроково. На рівняння руху й крок інтегрування не впливає.","formula":"кроків/кадр = 5 · множник","notes":["Менше — детальніше видно еволюцію","Більше — швидше просувається модельний час","Фізичний результат від швидкості показу не залежить"],"tex":"\\text{кроків/кадр} = 5\\cdot\\text{множник}"},"S":{"title":"S · нематичний порядок","description":"Найбільше власне значення тензора Q. Показує глобальне вирівнювання осей.","formula":"Q = ⟨(3nnᵀ − I)/2⟩; S = λmax(Q)","notes":["S = 1 — усі осі паралельні.","У великій ізотропній системі S близький до 0.","Це не ентропія."],"tex":"Q = \\Bigl\\langle \\tfrac{3\\,\\mathbf n\\mathbf n^{\\mathsf T} - I}{2} \\Bigr\\rangle, \\qquad S = \\lambda_{\\max}(Q)"},"temp":{"title":"T · кінетична температура","description":"Миттєва температура, обчислена з кінетичної енергії за рівнорозподілом. Ротатор у просторі має два обертальні ступені вільності, тож T = K/M. Може відрізнятися від температури, яку задає протокол.","formula":"T = K/M","notes":["Безрозмірна, в одиницях енергії взаємодії","Під час рампи відстає від заданої температури","З ланжевенівським термостатом флуктуює навколо заданої"],"tex":"T = \\frac{K}{M} \\quad (I = k_B = 1)"},"E":{"title":"E/M · повна енергія","description":"Сума кінетичної та потенціальної енергії на один ротатор. У вільній еволюції зберігається з похибкою порядку Δt² і слугує тестом інтегратора; з термостатом змінюється, бо система обмінюється енергією з резервуаром.","formula":"E/M = (K + U)/M","notes":["Вільна еволюція: практично стала","Охолодження: спадає разом із температурою"],"tex":"\\frac{E}{M} = \\frac{K + U}{M}"},"K":{"title":"K/M · кінетична енергія","description":"Енергія обертального руху на один ротатор; момент інерції прийнято рівним 1. Пов’язана з температурою рівнорозподілом: K/M = T.","formula":"K/M = Σ|Lᵢ|²/(2M)","notes":["Падає під час охолодження разом з T","K/M → 0 при T → 0"],"tex":"\\frac{K}{M} = \\frac{1}{2M}\\sum_i |\\mathbf L_i|^2"},"U":{"title":"U/M · потенціальна енергія","description":"Енергія взаємодії найближчих сусідів на один ротатор; кожен зв’язок враховано один раз. Мінімальна, коли осі сусідів паралельні.","formula":"U/M = Σ[1 − (nᵢ · nⱼ)²]/M","notes":["U/M → 0 — повний орієнтаційний порядок","При повному безладі ⟨U/M⟩ → 2"],"tex":"\\frac{U}{M} = \\frac{1}{M}\\sum_{\\langle i,j\\rangle}\\bigl[1 - (\\mathbf n_i\\cdot\\mathbf n_j)^2\\bigr]"},"ell":{"title":"ℓ · розмір порогової зв’язаної області","description":"Об’ємно-зважена оцінка лінійного розміру зв’язаних областей.","formula":"ℓ = (Σ Vg² / M)⅓","notes":["Одиниця — крок ґратки.","Одна область на всю систему дає ℓ = N.","Залежить від порогу ε.","Не є універсальним фізичним розміром домену: плавно закручене поле теж може дати ℓ = N."],"tex":"\\ell = \\Bigl(\\frac{\\sum_g V_g^2}{M}\\Bigr)^{1/3}"},"ellNorm":{"title":"ℓ/N · відносний розмір зв’язаної області","description":"Характерний розмір області, поділений на розмір ґратки. Саме цю величину показує графік.","formula":"ℓ/N = (Σ Vg² / M)⅓ / N","notes":["Значення 1 відповідає одній зв’язаній області.","Не є глобальним параметром порядку S.","Для аналізу росту доменів перевіряйте залежність від ε та використовуйте незалежні вимірювання."],"tex":"\\frac{\\ell}{N} = \\frac{1}{N}\\Bigl(\\frac{\\sum_g V_g^2}{M}\\Bigr)^{1/3}"},"domains":{"title":"Nᴅ · кількість областей","description":"Число зв’язаних компонент за порогом ε з урахуванням періодичних меж.","formula":"1 ≤ Nᴅ ≤ M","notes":["Близькі сусіди з’єднуються послідовно.","Результат залежить від обраного порогу."],"tex":"1 \\le N_D \\le M"},"B":{"title":"B · частка порогових меж","description":"Частка сусідніх пар, кут між осями яких перевищує ε.","formula":"B = число таких пар / (3M)","notes":["Від 0 до 1.","Це не довжина дисклінацій і не топологічний заряд."],"tex":"B = \\frac{\\#\\{\\langle i,j\\rangle:\\ \\alpha_{ij} > \\varepsilon\\}}{3M}"},"largest":{"title":"Найбільша область · частка системи","description":"Скільки відсотків вузлів містить найбільша зв’язана область.","formula":"100% · Vmax / M","notes":["100% — усі вузли з’єднані за порогом ε.","Це не обов’язково означає однакову орієнтацію всіх ротаторів."],"tex":"100\\%\\cdot\\frac{V_{\\max}}{M}"},"entropy":{"title":"H/Hₘₐₓ · згладжена орієнтаційна ентропія","description":"Оцінка різноманітності осей через згладжену густину за взаємними кутами. Спільний поворот поля та заміна n на −n не змінюють результат.","formula":"Kᵢⱼ = exp[16((nᵢ·nⱼ)² − 1)]; H = −⟨ln⟨Kᵢⱼ⟩ⱼ≠ᵢ⟩ᵢ","notes":["0 — паралельні осі; ізотропний розподіл наближається до 1 зі збільшенням вибірки.","Усі вузли до 512; далі — 512 рівноймовірно вибраних вузлів.","Це згладжена статистична оцінка, не повна термодинамічна ентропія.","Ширина ядра й обсяг вибірки впливають на результат. Нормування описане в документації."],"tex":"K_{ij} = e^{16[(\\mathbf n_i\\cdot\\mathbf n_j)^2 - 1]}, \\qquad H = -\\bigl\\langle \\ln\\langle K_{ij}\\rangle_{j\\ne i}\\bigr\\rangle_i"}};
(()=>{
 const tip=document.createElement('div');tip.className='info-tooltip';tip.id='parameterTooltip';tip.role='tooltip';tip.tabIndex=0;tip.hidden=true;document.body.appendChild(tip);let active=null,hideTimer;
 function hide(){clearTimeout(hideTimer);tip.hidden=true;tip.classList.remove('visible');active=null;}
 function later(){clearTimeout(hideTimer);hideTimer=setTimeout(()=>{if(!tip.matches(':hover')&&!tip.contains(document.activeElement))hide();},300);}
 function show(el){const info=HELP_3D[el.dataset.info];if(!info)return;clearTimeout(hideTimer);active=el;tip.scrollTop=0;tip.replaceChildren();for(const [cls,text] of [['it-title',info.title],['it-desc',info.description],['it-formula',info.formula]]){if(text){const node=document.createElement('div');node.className=cls;if(cls==='it-formula'&&info.tex&&typeof katex!=='undefined'){try{katex.render(info.tex,node,{throwOnError:false,displayMode:true});}catch(_){node.textContent=text;}}else node.textContent=text;tip.appendChild(node);}}const ul=document.createElement('ul');ul.className='it-notes';for(const note of info.notes||[]){const li=document.createElement('li');li.textContent=note;ul.appendChild(li);}tip.appendChild(ul);tip.hidden=false;tip.classList.add('visible');const r=el.getBoundingClientRect(),t=tip.getBoundingClientRect();tip.style.left=Math.max(12,Math.min(r.left,innerWidth-t.width-12))+'px';tip.style.top=Math.max(12,Math.min(innerHeight-t.height-12,r.bottom+t.height+12<innerHeight?r.bottom+10:r.top-t.height-10))+'px';}
 document.querySelectorAll('[data-info]').forEach((el,i)=>{el.setAttribute('aria-describedby',tip.id);el.addEventListener('mouseenter',()=>show(el));el.addEventListener('mouseleave',later);el.addEventListener('focus',()=>show(el));el.addEventListener('blur',later);el.addEventListener('click',()=>show(el));el.addEventListener('keydown',e=>{if(e.key==='Escape')hide();if(e.key==='Enter'||e.key===' '){e.preventDefault();show(el);}});const input=el.closest('.slider-block')?.querySelector('input');if(input){el.id='helpLabel'+i;input.setAttribute('aria-labelledby',el.id);}});
 tip.addEventListener('focus',()=>clearTimeout(hideTimer));tip.addEventListener('blur',later);tip.addEventListener('keydown',e=>{if(e.key==='Escape'){const trigger=active;hide();if(trigger){trigger.focus();hide();}}});tip.addEventListener('mouseenter',()=>clearTimeout(hideTimer));tip.addEventListener('mouseleave',later);document.addEventListener('pointerdown',e=>{if(active&&!active.contains(e.target)&&!tip.contains(e.target))hide();});window.addEventListener('scroll',e=>{if(!tip.contains(e.target))hide();},true);window.addEventListener('resize',hide);
 const titles={view:'Об’єм або зріз XY, XZ, YZ. Вибір змінює лише зображення.',color:'Орієнтація — колір осі; неузгодженість — локальна енергія взаємодії.',density:'Проріджує тільки зображення. У розрахунку беруть участь усі ротатори.',slice:'Номер шару вздовж перпендикулярної осі.',thickness:'Кількість сусідніх шарів, які видно одночасно.',start:'Запустити або продовжити розрахунок.',pause:'Призупинити розрахунок для огляду структури.',reset:'Повернути початковий стан і розблокувати налаштування.',csv:'Завантажити збережені вимірювання у таблицю CSV.',timeline:'Історія зображень. Переміщення призупиняє розрахунок.',live:'Повернутися до останнього фізичного стану.'};for(const [id,title] of Object.entries(titles)){const el=document.getElementById(id);if(el){el.title=title;if(!el.getAttribute('aria-label'))el.setAttribute('aria-label',title);}}
})();
