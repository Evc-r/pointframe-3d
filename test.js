const test=require('node:test'),assert=require('node:assert/strict');
const M=require('./math'),C=require('./registration'),IO=require('./files'),o=require('./benchmark');
const {mul,T,norm,sub,eye,mean,covariance,fit,apply,det}=M;
const close=(x,y)=>assert.ok(norm(sub(x.flat(),y.flat()))<1e-8);
const clean=C.dataset({...o,noise:0,outliers:0,overlap:100});
test('centroid and covariance',()=>{
 const P=[[1,2,3],[3,2,1]];close(mean(P),[2,2,2]);close(covariance(P).H,[[1,0,-1],[0,0,0],[-1,0,1]]);
});
test('SVD reconstruction and orthogonality',()=>{
 const H=covariance(clean.P,clean.Q).H,{U,s,vt}=M.svd(H);
 close(mul(U,vt.map((r,i)=>M.scale(r,s[i]))),H);
 close(mul(U,T(U)),eye());close(mul(vt,T(vt)),eye());
});
test('reflection correction',()=>{
 const P=clean.Q,K=fit(P,P.map(([x,y,z])=>[-x,y,z]));
 assert.ok(K.flip&&Math.abs(det(K.R)-1)<1e-9);
});
test('homogeneous composition',()=>{
 const F=clean.truth;close(mul(M.homogeneous(F),M.homogeneous(M.inverse(F))),eye(4));
});
test('nearest 16 agree with exhaustive search',()=>{
 const p=[.1,-.24,.19],d=q=>norm(sub(p,q));
 close(C.tree(clean.Q)(p,16).map(h=>Math.sqrt(h.dist)),clean.Q.map(d).sort((a,b)=>a-b).slice(0,16));
});
test('plane normals and rank',()=>{
 const Q=[[0,0,1],[1,0,1],[0,1,1],[1,1,1]];
 assert.equal(fit(Q,Q).rank,2);assert.ok(Math.abs(C.scene({Q}).normal(0)[2])>.999);
});
test('degenerate data stop safely',()=>{
 for(const Q of [[[0,0,0],[1,0,0],[2,0,0]],Array(3).fill([0,0,0])])
 assert.equal(C.run({Q,P:Q,ids:[0,1,2],paired:true},{...o,method:0}).status,'Degenerate geometry');
});
test('empty gate',()=>assert.equal(C.run(clean,{...o,method:1,gate:1e-10}).status,'Too few matches'));
test('least squares freezes unconstrained components',()=>{
 close(M.leastSquares([[1,0,0,0,0,0],[1,0,0,0,0,0]],[1,3]).x,[2,0,0,0,0,0]);
});
C.names.forEach((name,method)=>test(name+' recovers ground truth',()=>{
 const r=C.run(clean,{...o,method});assert.ok(r.errors[0]<1e-4&&r.errors[1]<1e-8&&r.pairedRMSE<1e-8);
}));
test('both clouds transformed independently',()=>{
 const data=C.dataset({...o,noise:0,targetAngles:[20,10,-3],targetOffset:[.3,0,.2]});
 data.ids.forEach((j,i)=>close(apply(data.truth,data.P[i]),data.Q[j]));
});
test('partial noisy data with outliers',()=>{
 const r=C.run(C.dataset({...o,outliers:30,overlap:75}),{...o,method:3});assert.ok(r.pairedRMSE<.01);
});
for(const ext of ['ply','pcd','xyz'])test(ext+' round trip',()=>{
 assert.deepEqual(IO.parse('a.'+ext,IO.encode(clean.Q,ext)),clean.Q);
});
test('mesh vertex extraction',()=>{
 for(const [ext,prefix] of [['obj','v '],['stl','vertex ']])assert.deepEqual(IO.parse('mesh.'+ext,eye().map(p=>prefix+p.join(' ')).join('\n')),eye());
});
