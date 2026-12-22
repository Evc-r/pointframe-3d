'use strict';
const LA=(()=>{
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), norm=a=>Math.hypot(...a);
const scale=(a,k)=>a.map(x=>x*k), add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]), sub=(a,b)=>add(a,b,-1);
const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
const unit=a=>scale(a,1/(norm(a)||1));
const T=A=>A[0].map((_,i)=>A.map(r=>r[i])), mv=(A,b)=>A.map(r=>dot(r,b)), mul=(A,B)=>A.map(r=>mv(T(B),r));
const eye=(n=3)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
const det=A=>dot(A[0],cross(A[1],A[2]));
const mean=P=>scale(P.reduce((a,p)=>add(a,p),[0,0,0]),1/P.length);
function covariance(P,Q=P){
 const a=mean(P),b=mean(Q),H=eye().map(r=>scale(r,0));
 P.forEach((p,k)=>{const x=sub(p,a),y=sub(Q[k],b);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)H[i][j]+=x[i]*y[j]/P.length});
 return {a,b,H};
}
// Symmetric Jacobi rotations, with eigenvectors accumulated as columns.
function eigen(A){
 const n=A.length;let V=eye(n),D=A;
 for(let it=0;it<100;it++){
  let p=0,q=1;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Math.abs(D[i][j])>Math.abs(D[p][q])){p=i;q=j}
  if(Math.abs(D[p][q])<=1e-14*Math.max(1e-30,...D.map((r,i)=>Math.abs(r[i]))))break;
  const a=.5*Math.atan2(2*D[p][q],D[p][p]-D[q][q]),c=Math.cos(a),s=Math.sin(a),J=eye(n);
  J[p][p]=J[q][q]=c;J[q][p]=s;J[p][q]=-s;
  D=mul(mul(T(J),D),J);V=mul(V,J);
 }
 const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>D[j][j]-D[i][i]);
 return {values:order.map(i=>D[i][i]),vectors:order.map(i=>T(V)[i])};
}
function svd(H){
 const vt=eigen(mul(T(H),H)).vectors,cols=vt.map(v=>mv(H,v)),s=cols.map(norm);
 const u=[],rank=s.filter(x=>x>s[0]*1e-8).length;
 const reject=x=>u.reduce((r,b)=>add(r,b,-dot(b,r)),x);
 for(let i=0;i<3;i++)u.push(unit(i<rank?reject(cols[i]):eye().map(reject).sort((a,b)=>norm(b)-norm(a))[0]));
 return {U:T(u),s,vt,rank};
}
function fit(P,Q){
 const C=covariance(P,Q),S=svd(C.H),V=T(S.vt),Ut=T(S.U);
 const flip=det(mul(V,Ut))<0;
 if(flip)Ut[2]=scale(Ut[2],-1);
 const R=mul(V,Ut);
 return {...C,...S,flip,R,t:sub(C.b,mv(R,C.a))};
}
function rotation(w){
 const a=norm(w),v=unit(w),c=Math.cos(a);
 return T(eye().map(x=>add(add(scale(x,c),v,(1-c)*dot(x,v)),cross(v,x),Math.sin(a))));
}
const identity=()=>({R:eye(),t:[0,0,0]}),apply=(F,p)=>add(mv(F.R,p),F.t);
const compose=(A,B)=>({R:mul(A.R,B.R),t:apply(A,B.t)});
const inverse=F=>({R:T(F.R),t:scale(mv(T(F.R),F.t),-1)});
const homogeneous=F=>[...F.R.map((r,i)=>[...r,F.t[i]]),[0,0,0,1]];
function leastSquares(A,b){
 const At=T(A),{vectors,values}=eigen(mul(At,A)),rhs=mv(At,b);
 const x=Array(6).fill(0);let rank=0;
 vectors.forEach((v,i)=>{if(values[i]>values[0]*1e-8){
 rank++;v.forEach((u,j)=>x[j]+=u*dot(v,rhs)/(values[i]+values[0]*1e-9))}});
 return {x,rank};
}
return {dot,norm,add,sub,scale,unit,cross,T,mv,mul,eye,det,mean,covariance,eigen,svd,fit,rotation,identity,compose,apply,inverse,homogeneous,leastSquares};
})();
if(typeof module!=='undefined')module.exports=LA;
