'use strict';
const $=id=>document.getElementById(id);
const Cloud=config,scenarios=['Current','Noise 0.04','Outliers 30%','Overlap 55%','Rotation 40°'];
let busy=false,revision=0,frameNeeded=false,loading=false;
const defaults=()=>structuredClone(config.o);
let o=defaults(),imports={},D,s,initial,playing=false,dirty=true,worker,rows=[],selected=-1;
const options=A=>A.map(x=>'<option>'+x+'</option>').join('');
$('method').innerHTML=options(Cloud.names);
$('scenario').innerHTML=options(scenarios);
const sync=[];
function field(parent,label,key,min,max,step,i){
 const row=document.createElement('label');
 row.innerHTML=label+'<input type="range"><input type="number">';
 $(parent).append(row);
 const ref=()=>i===undefined?[o,key]:[o[$('edit').selectedIndex?(key==='angles'?'targetAngles':'targetOffset'):key],i];
 const update=()=>{const [obj,k]=ref();for(const el of row.children)el.value=obj[k]};
 sync.push(update);
 for(const el of row.children){
  Object.assign(el,{min,max,step});el.setAttribute('aria-label',label);
  el[el.type==='range'?'oninput':'onchange']=()=>{
   const [obj,k]=ref();obj[k]=Math.min(max,Math.max(min,+el.value||0));
   if(key==='max'||key==='count')obj[k]=Math.round(obj[k]);
   update();rebuild(key==='count');
  };
 }
}
field('settings','Distance · m','gate',.001,5,.001);
field('settings','Iterations','max',1,150,1);
field('settings','Tolerance','tol',1e-8,.001,1e-8);
field('data','Points','count',100,6000,100);
field('data','Noise σ · m','noise',0,.15,.001);
field('data','Outliers %','outliers',0,60,1);
field('data','Overlap %','overlap',10,100,1);
for(const key of ['angles','offset'])['X','Y','Z'].forEach((axis,i)=>{
 const r=key==='angles';field('pose',(r?'Rotate ':'Move ')+axis+(r?' °':' · m'),key,r?-180:-3,r?180:3,r?1:.01,i);
});
const layers={grid:'Grid',matches:'Matches',centers:'Centroids',axes:'Principal axes',normals:'Normals'};
document.querySelector('.layers').innerHTML=Object.entries(layers).map(([k,v])=>'<label><input type="checkbox" id="'+k+'" '+(k==='grid'?'checked':'')+'>'+v+'</label>').join('');

let sentSource,sentTarget,building=false;
async function reset(frame=false){
 loading=true;playing=false;frameNeeded||=frame===true;
 const version=++revision;
 await new Promise(requestAnimationFrame);
 if(version!==revision)return;
 if(building)return;
 building=true;
 try{
  const changed=sentSource!==imports.source||sentTarget!==imports.target;
  const data=await request({action:'reset',o,paired:!!imports.paired,...(changed?{imports}:{})});
  if(version!==revision){sentSource=sentTarget=null;return}
  sentSource=imports.source;sentTarget=imports.target;
  D=data.scene;s=data;initial=s.pairs;dirty=true;
  if(frameNeeded||!View.cam.center)View.fit(D);
  frameNeeded=false;
 }finally{
  building=false;
  if(version!==revision)reset();else loading=false;
 }
}
async function step(){
 if(!s||loading||busy)return;
 const version=revision;
 busy=true;
 try{
  const data=await request({action:'step'});
  if(version!==revision)return;
  s=data;if(s.status)playing=false;dirty=true;
 }finally{busy=false}
}
function rebuild(frame=false){
 $('shape').value=o.shape;$('method').selectedIndex=o.method;
 sync.forEach(fn=>fn());
 reset(frame);stopTrials();
 $('notice').textContent=imports.source?'Independent source loaded. Ground-truth errors unavailable. '+(!imports.paired?'Known-pair SVD requires matching row order.':''):'';
}
$('method').onchange=()=>{o.method=$('method').selectedIndex;reset()};
$('shape').onchange=()=>{o.shape=$('shape').value;clearFiles();rebuild(true)};
$('edit').onchange=()=>sync.forEach(fn=>fn());
$('defaults').onclick=()=>{o=defaults();clearFiles();$('edit').selectedIndex=0;rebuild(true)};
$('reset').onclick=reset;
$('step').onclick=()=>{playing=false;step();dirty=true};
$('run').onclick=()=>{if(!s)return;if(s.status)reset();playing=!playing;dirty=true};
$('home').onclick=()=>{View.fit(D);dirty=true};
for(const key of ['source','target','original','split',...Object.keys(layers)])$(key).onchange=()=>dirty=true;
const el=$('space'),cam=View.cam;
let drag;
el.onpointerdown=e=>{el.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,e.shiftKey||e.button!==0]};
el.onlostpointercapture=()=>drag=null;
el.oncontextmenu=e=>e.preventDefault();
el.onpointermove=e=>{
 if(!drag)return;
 const dx=e.clientX-drag[0],dy=e.clientY-drag[1];
 if(drag[2]){cam.x+=dx;cam.y+=dy}
 else{cam.a-=dx*.008;cam.b=Math.max(-1.54,Math.min(1.54,cam.b+dy*.008))}
 drag=[e.clientX,e.clientY,drag[2]];dirty=true;
};
el.onwheel=e=>{e.preventDefault();cam.zoom=Math.max(.06,Math.min(35,cam.zoom*Math.exp(-e.deltaY*.001)));dirty=true};
const f=x=>Number.isFinite(x)?(Math.abs(x)<.0001&&x!==0?x.toExponential(2):x.toFixed(5)):'—';
const vec=p=>p.map(f).join('   ');
const matrix=A=>A.map(r=>r.map(x=>f(Math.abs(x)<1e-12?0:x).padStart(9)).join(' ')).join('\n');
function math(P){
 const K=s.last||s.proposed,E=D.target;
 const card=(title,value,note)=>'<article><b>'+title+'</b><pre>'+value+'</pre><p>'+note+'</p></article>';
 $('readout').innerHTML='<p>Minimize Σ ‖Rpᵢ + t − qᵢ‖² under RᵀR = I and det R = 1. Matrices H, U, Σ and Vᵀ describe the '+(s.last?'last update':'proposed update')+'. R and t accumulate all steps.</p>'+
 card('Cloud centroids · source / target',vec(s.axes.center)+'\n'+vec(D.target.center),'Subtract the matched means to separate translation from rotation.')+
 (K?card('Cross-covariance H · rank '+K.rank,matrix(K.H),'H = Σ (pᵢ − p̄)(qᵢ − q̄)ᵀ / n. Each entry measures how two coordinates vary together.')+
 card('U · source directions',matrix(K.U),'Columns are orthonormal directions in source space. H = UΣVᵀ.')+
 card('Σ · singular values',matrix(K.s.map((x,i)=>K.s.map((_,j)=>i===j?x:0))),'Small singular values indicate weak geometric constraints. Rank below two stops the rigid fit.')+
 card('Vᵀ · target directions',matrix(K.vt),'Kabsch maximizes tr(RH) with R = V diag(1,1,det(VUᵀ)) Uᵀ. Reflection correction '+(K.flip?'applied.':'unnecessary.'))+
 card('Matched means · source / target',vec(K.a)+'\n'+vec(K.b),'Kabsch uses t = q̄ − Rp̄. ICP refreshes neighbors after each update.'):'')+
 card('Rotation R · det '+f(s.det),matrix(s.F.R),'Columns give the rotated basis. Composition preserves distances.')+
 card('Translation t · m',vec(s.F.t),'Maps the rotated original source into the target frame.')+
 card('Homogeneous transform',matrix(s.homogeneous),'Multiply [x y z 1]ᵀ by this matrix. Each new correction multiplies on the left.')+
 card('Target covariance · eigenpairs',vec(E.values)+'\n'+matrix(E.vectors),'Rows below the eigenvalues are principal directions. Local neighborhoods use the least-variance direction as their normal.')+
 card(Cloud.names[o.method],s.iter+' updates · '+s.count+' pairs',['Known row pairs give the global least-squares fit for those pairs.','Nearest points approximate hidden correspondences. Each rigid update minimizes their squared Euclidean residual.','SVD above is diagnostic. Solve [(p − p̄) × n, n] δ = n·(q − p) by spectral least squares. Weak modes are frozen. System rank '+(s.planeRank??'—')+'/6.','Keep the nearest 85% within the gate and reject distances over 2.5 times the median before Kabsch.'][o.method]);
}
function render(){
 const opt={initial,split:!!$('split').selectedIndex};
 for(const k of ['source','target','original',...Object.keys(layers)])opt[k]=$(k).checked;
 View.draw(el,D,s,opt);
 $('run').textContent=playing?'Ⅱ Pause':s.status?'↻ Replay':'▶ Start';
 $('counts').textContent=D.P.length+' source · '+D.Q.length+' target';
 const err=s.errors;
 $('stats').innerHTML=[['Status',s.status||(playing?'Running':s.iter?'Paused':'Ready')],['Iteration',s.iter+' / '+o.max],['Matches',s.count],['RMSE · m',f(s.trace.at(-1))],['Rotation Δ · °',f(err[0])],['Translation Δ · m',f(err[1])]].map(([a,b])=>'<span>'+a+'<b>'+b+'</b></span>').join('');
 View.graph($('chart'),[{trace:s.trace,method:0}]);math(s.current);
}
let last=0;
function animate(now){
 if(playing&&!loading&&now-last>105){if(!busy)step();dirty=true;last=now}
 if(dirty&&s){render();dirty=false}
 requestAnimationFrame(animate);
}

const dialog=document.querySelector('dialog');
$('files').onclick=()=>dialog.showModal();
function clearFiles(){
 imports={};$('inQ').value=$('inP').value='';$('paired').checked=false;$('loaded').textContent='';
}
for(const [id,key] of [['inQ','target'],['inP','source']])$(id).onchange=async()=>{
 const file=$(id).files[0];if(!file)return;
 try{
  const points=IO.parse(file.name,await file.text());
  imports[key]=points;
  if(key==='source'){o.angles=[0,0,0];o.offset=[0,0,0];o.noise=o.outliers=0;o.overlap=100}
  else{o.targetAngles=[0,0,0];o.targetOffset=[0,0,0]}
  $('loaded').textContent=file.name+' · '+points.length+' vertices';rebuild(true);
 }catch(e){$('loaded').textContent=e.message}
};
$('paired').onchange=()=>{imports.paired=$('paired').checked;rebuild()};
$('save').onclick=()=>{
 if(!s||loading)return;
 const P=[s.current,D.P,D.Q][$('which').selectedIndex],ext=$('format').value;
 const a=document.createElement('a');a.download='pointframe-'+$('which').value+'.'+ext;
 a.href=URL.createObjectURL(new Blob([IO.encode(P,ext)],{type:'text/plain'}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000);
};
$('math').onclick=()=>$('lab').scrollIntoView({behavior:'smooth'});
$('bench').onclick=()=>$('comparison').scrollIntoView({behavior:'smooth'});
function filtered(){return rows.filter(r=>r.i===$('scenario').selectedIndex&&(selected===-1||selected===r.method))}
function present(){
 const data=rows.filter(r=>r.i===$('scenario').selectedIndex);
 $('results').innerHTML='<table><thead><tr>'+['Method','Steps','Fit RMSE (m)','True RMSE (m)','ΔR (°)','Δt (m)','ms','Status'].map(t=>'<th>'+t+'</th>').join('')+'</tr></thead><tbody>'+
 data.map(r=>'<tr data-m="'+r.method+'"><td style="color:'+View.colors[r.method]+'">'+Cloud.names[r.method]+'</td>'+
 [r.iter,f(r.trace.at(-1)),f(r.pairedRMSE),...r.errors.map(f),r.ms.toFixed(1),r.status].map(v=>'<td>'+v+'</td>').join('')+'</tr>').join('')+'</tbody></table>';
 View.graph($('compare'),filtered());
}
$('results').onclick=e=>{const row=e.target.closest('tr[data-m]');if(row){selected=selected===+row.dataset.m?-1:+row.dataset.m;present()}};
$('scenario').onchange=()=>{selected=-1;present()};
function stopTrials(){
 worker?.terminate();worker=null;rows=[];selected=-1;$('test').textContent='Run 20 trials';present();
}
$('test').onclick=()=>{
 if(worker){stopTrials();return}
 stopTrials();playing=false;dirty=true;
 const receive=r=>{
  rows.push(r);present();$('test').textContent='Stop · '+rows.length+'/20';
  if(rows.length===20){worker?.terminate();worker=null;$('test').textContent='Run again'}
 };

 const token=worker={terminate(){}};
 (async()=>{
  for(let i=0;i<5;i++)for(let method=0;method<4;method++){
   const result=await benchmark({action:'trial',i,method,...(method?{}:i?{o}:{o,imports})});
   if(worker!==token)return;
   receive(result);
  }
 })();
};
for(const id of ['chart','compare']){
 const graph=x=>s&&View.graph($(id),id==='chart'?[{trace:s.trace,method:0}]:filtered(),x);
 $(id).onpointermove=e=>graph(e.offsetX);$(id).onpointerleave=()=>graph();
}
window.onresize=()=>{dirty=true;present()};
rebuild(true);requestAnimationFrame(animate);

