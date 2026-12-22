'use strict';
const scenarios=['Current','Noise 0.04','Outliers 30%','Overlap 55%','Rotation 40°'];
function scenario(o,i){
 return {...o,...[{}, {noise:.04},{outliers:30},{overlap:55},{angles:[0,0,40]}][i]};
}
if(typeof importScripts==='function'){
 importScripts('math.js','registration.js');
 onmessage=({data:{o,imports}})=>{
  for(let i=0;i<scenarios.length;i++){
   const opt=scenario(o,i),data=Cloud.dataset(opt,imports);
   for(let method=0;method<4;method++)postMessage({i,method,...Cloud.run(data,{...opt,method})});
  }
 };
}
if(typeof module!=='undefined'){
 const C=require('./registration');
 const o={count:1200,shape:'Aircraft',angles:[6,-5,10],offset:[.12,-.08,.06],noise:.003,outliers:2,overlap:95,gate:.4,max:60,tol:1e-6};
 module.exports=o;
 if(require.main===module)for(let i=0;i<5;i++){
  const a=scenario(o,i),d=C.dataset(a);
  console.log(scenarios[i]);
  C.names.forEach((n,method)=>{
   const r=C.run(d,{...a,method});
   console.log(method,r.iter,...[r.trace.at(-1),r.pairedRMSE,...r.errors,r.ms].map(x=>x.toFixed(5)),r.status);
  });
 }
}
