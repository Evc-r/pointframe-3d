const test=require('node:test'),assert=require('node:assert/strict');
const IO=require('./files'),eye=()=>[[1,0,0],[0,1,0],[0,0,1]],clean={Q:eye()};
for(const ext of ['ply','pcd','xyz'])test(ext+' round trip',()=>{
 assert.deepEqual(IO.parse('a.'+ext,IO.encode(clean.Q,ext)),clean.Q);
});
test('mesh vertex extraction',()=>{
 for(const [ext,prefix] of [['obj','v '],['stl','vertex ']])assert.deepEqual(IO.parse('mesh.'+ext,eye().map(p=>prefix+p.join(' ')).join('\n')),eye());
});
