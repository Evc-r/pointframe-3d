'use strict';
const Cloud=(M=>{
const {add,sub,scale,dot,norm,cross,mean,apply,fit,eigen,covariance,rotation,compose,identity,inverse,mul,T,leastSquares}=M;
const names=['Known pairs · SVD','Point-to-point ICP','Point-to-plane ICP','Robust ICP'];
const rad=Math.PI/180;
function tree(P){
 function build(ids,d){
  if(!ids.length)return null;
  const a=d%3,m=ids.length>>1;ids.sort((i,j)=>P[i][a]-P[j][a]);
  return {i:ids[m],a,L:build(ids.slice(0,m),d+1),R:build(ids.slice(m+1),d+1)};
 }
 const root=build(P.map((_,i)=>i),0);
 return (p,k=1)=>{
  const hits=[];
  function visit(node){
   if(!node)return;
   const {a,i,L,R}=node,q=P[i],d=p[a]-q[a],dist=(p[0]-q[0])**2+(p[1]-q[1])**2+(p[2]-q[2])**2;
   if(hits.length<k||dist<hits.at(-1).dist){
    hits.push({i,dist});if(k>1)hits.sort((a,b)=>a.dist-b.dist);else if(hits.length>1)hits.shift();
    if(hits.length>k)hits.pop();
   }
   visit(d<0?L:R);
   if(hits.length<k||d*d<=hits.at(-1).dist)visit(d<0?R:L);
  }
  visit(root);return hits;
 };
}
function dataset(o,imports={}){
 let seed=17;
 const rand=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)/4294967296);
 const gaussian=()=>Math.sqrt(-2*Math.log(1-rand()))*Math.cos(6.283185*rand());
 function shape(){
  const a=rand()*2*Math.PI,z=rand()*2-1,r=Math.sqrt(1-z*z),x=r*Math.cos(a),y=r*Math.sin(a);
  if(o.shape==='Ellipsoid')return [x,y*.65,z*.42];
  if(o.shape==='Box'){let p=[x,y,z].map(()=>rand()*2-1);p[Math.floor(rand()*3)]=rand()<.5?-1:1;return [p[0],p[1]*.72,p[2]*.47]}
  if(o.shape==='Torus'){const b=rand()*Math.PI*2,t=.78+.24*Math.cos(b);return [t*Math.cos(a),t*Math.sin(a),.24*Math.sin(b)]}
  const part=rand();
  if(part<.45)return [1.42*z,.19*x,.19*y];
  if(part<.81)return [.14+.33*x-.36*Math.abs(z),1.35*z,.056*y+.09*Math.abs(z)];
  if(part<.94)return [-1.07+.2*x,.56*z,.045*y+.09];
  return [-1.04+.17*x-.19*z,.043*y,.24+.34*z];
 }
 const sample=p=>Array.from({length:Math.min(p.length,o.count)},(_,i)=>p[Math.floor(i*p.length/Math.min(o.count,p.length))]);
 const Q=imports.target?sample(imports.target):Array.from({length:o.count},shape);
 const base=imports.source?sample(imports.source):Q;
 const centroid=mean(base);
 let R=identity().R;
 o.angles.forEach((a,i)=>{const w=[0,0,0];w[i]=a*rad;R=mul(rotation(w),R)});
 const F={R,t:add(sub(centroid,M.mv(R,centroid)),o.offset)};
 const ids=base.map((_,i)=>i).sort((i,j)=>base[i][0]-base[j][0]).slice(0,Math.max(3,Math.round(base.length*o.overlap/100)));
 const P=ids.map(i=>apply(F,base[i]).map(x=>x+gaussian()*o.noise));
 const n=Math.round(P.length*o.outliers/(100-o.outliers));
 for(let i=0;i<n;i++)P.push(add(apply(F,centroid),[0,0,0].map(()=>rand()*3.6-1.8)));
 let target=identity();
 (o.targetAngles||[]).forEach((a,i)=>{const w=[0,0,0];w[i]=a*rad;target.R=mul(rotation(w),target.R)});
 const center=mean(Q);target.t=add(sub(center,M.mv(target.R,center)),o.targetOffset||[0,0,0]);
 return {P,Q:Q.map(p=>apply(target,p)),ids,truth:imports.source?null:compose(target,inverse(F)),paired:!imports.source||!!imports.paired};
}
function scene(data){
 const nearest=tree(data.Q),cache=[];
 function normal(i){
  if(!cache[i]){
   const pts=nearest(data.Q[i],16).map(h=>data.Q[h.i]);
   const E=eigen(covariance(pts).H);
   cache[i]=E.values[1]>E.values[0]*1e-8?E.vectors[2]:[0,0,0];
  }
  return cache[i];
 }
 return {...data,nearest,normal};
}
function match(D,F,o){
 let pairs=[];
 if(o.method===0&&!D.paired)return pairs;
 D.P.forEach((x,i)=>{
  const p=apply(F,x),j=o.method===0?D.ids[i]:D.nearest(p)[0].i,q=D.Q[j];
  if(!q)return;
  const d=norm(sub(p,q));
  if(o.method===0||d<=o.gate)pairs.push({p,q,j,d});
 });
 if(o.method===3&&pairs.length){
  pairs.sort((a,b)=>a.d-b.d);
  const cutoff=2.5*pairs[pairs.length>>1].d+1e-10;
  pairs=pairs.slice(0,Math.max(3,Math.ceil(.85*pairs.length))).filter(h=>h.d<=cutoff);
 }
 return pairs;
}
const rms=pairs=>pairs.length?Math.sqrt(pairs.reduce((s,h)=>s+h.d*h.d,0)/pairs.length):Infinity;
function plane(D,pairs,a){
 const A=[],b=[];
 for(const {p,q,j} of pairs){
  const n=D.normal(j);
  A.push([...cross(sub(p,a),n),...n]);b.push(dot(sub(q,p),n));
 }
 const {x,rank}=leastSquares(A,b),w=x.slice(0,3);
 const R=rotation(scale(w,Math.min(1,.35/(norm(w)||1))));
 return {R,t:add(sub(a,M.mv(R,a)),x.slice(3)),planeRank:rank};
}
function start(D,o){
 const F=identity(),pairs=match(D,F,o);
 return {F,pairs,trace:[rms(pairs)],ms:0,iter:0,status:'',last:null};
}
function step(D,o,s){
 if(s.status)return;
 const begin=performance.now(),pairs=s.pairs;
 if(pairs.length<3){s.status=o.method===0&&!D.paired?'Confirm paired row order':'Too few matches';return}
 const K=fit(pairs.map(h=>h.p),pairs.map(h=>h.q));s.last=K;
 if(K.rank<2){s.status='Degenerate geometry';return}
 const delta=o.method===2?plane(D,pairs,K.a):K;
 s.planeRank=delta.planeRank;
 if(delta.planeRank===0){s.status='Normals unavailable';return}
 s.F=compose(delta,s.F);s.iter++;
 s.pairs=match(D,s.F,o);
 const e=rms(s.pairs),change=Math.abs(e-s.trace.at(-1));s.trace.push(e);
 s.ms+=performance.now()-begin;
 if(s.pairs.length<3)s.status='Lost matches';
 else if(o.method===0)s.status='Solved';
 else if(change<o.tol)s.status='Converged';
 else if(s.iter>=o.max)s.status='Iteration limit';
}
function errors(F,G){
 if(!G)return [NaN,NaN];
 const R=mul(F.R,T(G.R));
 return [Math.acos(Math.max(-1,Math.min(1,(R[0][0]+R[1][1]+R[2][2]-1)/2)))/rad,norm(sub(F.t,G.t))];
}
function run(data,o){
 const begin=performance.now(),D=scene(data),s=start(D,o);
 while(!s.status)step(D,o,s);
 s.ms=performance.now()-begin;
 const pairedRMSE=D.truth?Math.sqrt(D.ids.reduce((sum,j,i)=>sum+norm(sub(apply(s.F,D.P[i]),D.Q[j]))**2,0)/D.ids.length):NaN;
 return {trace:s.trace,status:s.status,ms:s.ms,iter:s.iter,errors:errors(s.F,D.truth),pairedRMSE};
}
return {tree,dataset,scene,match,start,step,run,errors,names};
})(typeof module==='undefined'?LA:require('./math'));
if(typeof module!=='undefined')module.exports=Cloud;
