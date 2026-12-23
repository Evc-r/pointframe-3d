'use strict';
const View=(()=>{
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0), norm=a=>Math.hypot(...a);
const scale=(a,k)=>a.map(x=>x*k), add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]), sub=(a,b)=>add(a,b,-1);
const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
const mean=P=>scale(P.reduce((a,p)=>add(a,p),[0,0,0]),1/P.length);
 const cam={};
 const colors=['#1175d5','#df6018','#088569','#8b53c0'];
 function surface(el){
  const w=el.clientWidth,h=el.clientHeight,d=Math.min(2,devicePixelRatio);
  el.width=w*d;el.height=h*d;
  const c=el.getContext('2d');c.scale(d,d);c.font='12px Arial';return {c,w,h};
 }
 function fit(D){
  const all=D.Q.concat(D.P),center=mean(all);
  const radius=all.map(p=>norm(sub(p,center))).sort((a,b)=>a-b)[Math.floor(.94*all.length)];
  Object.assign(cam,{center,radius:Math.max(.00001,radius),a:.63,b:.51,x:0,y:0,zoom:1});
 }
 function draw(el,D,s,opt){
  const {c,w,h}=surface(el),{center,radius,a,b,x,y,zoom}=cam;
  const right=[Math.cos(a),Math.sin(a),0],up=[-Math.sin(a)*Math.sin(b),Math.cos(a)*Math.sin(b),Math.cos(b)],front=cross(right,up);
  const width=w/(opt.split?2:1),k=.405*Math.min(width,h)/radius*zoom;
  for(let panel=0;panel<(opt.split?2:1);panel++){
   const before=opt.split&&!panel,L=panel*width;
   c.save();c.beginPath();c.rect(L,0,width,h);c.clip();
   function proj(p){
    const r=sub(p,center);return [L+width/2+x+k*dot(r,right),h/2+y-k*dot(r,up),dot(r,front)];
   }
   function line(p,q,color,size=1){
    const A=proj(p),B=proj(q);c.strokeStyle=color;c.lineWidth=size;c.beginPath();c.moveTo(A[0],A[1]);c.lineTo(B[0],B[1]);c.stroke();
   }
   const step=10**Math.floor(Math.log10(80/k)),gap=step*(k*step<30?5:k*step<50?2:1);
   const [cx,cy,cz]=center.map(t=>Math.round(t/gap)*gap),extent=gap*18;
   const floor=Math.abs(cz)>extent?cz:0;
   if(opt.grid){
    for(let j=-18;j<=18;j++){
     const u=cx+j*gap,v=cy+j*gap;
     line([u,cy-extent,floor],[u,cy+extent,floor],'#dfe6ed');
     line([cx-extent,v,floor],[cx+extent,v,floor],'#dfe6ed');
    }
    c.fillStyle='#647688';c.fillText('Grid '+Number(gap.toPrecision(3))+' m',L+15,h-15);
   }
   const P=before?D.P:s.current;
   if(opt.matches){
    const pairs=before?opt.initial:s.pairs;
    for(let i=0;i<pairs.length;i+=Math.max(1,Math.ceil(pairs.length/150)))line(pairs[i].p,pairs[i].q,'#52678072');
   }
   if(opt.normals&&opt.target)for(let i=0;i<D.Q.length;i+=Math.ceil(D.Q.length/100))line(D.Q[i],add(D.Q[i],D.normals[i],radius*.1),'#199374');
   const points=[];
   function cloud(A,color,features=true){
    A.forEach(p=>points.push([...proj(p),color]));
    if(!features)return;
    const axes=A===D.Q?D.target:A===D.P?D.source:s.axes,m=axes.center;
    if(opt.axes)axes.vectors.forEach((v,i)=>line(m,add(m,v,radius*(.7-.14*i)),color,2));
    if(opt.centers){
     const [u,v]=proj(m);c.fillStyle=color;c.strokeStyle='white';c.lineWidth=2;
     c.beginPath();c.arc(u,v,6,0,7);c.fill();c.stroke();
    }
   }
   if(opt.original&&!before)cloud(D.P,'#9caab6',false);
   if(opt.target)cloud(D.Q,colors[1]);
   if(opt.source)cloud(P,colors[0]);
   points.sort((a,b)=>a[2]-b[2]);
   c.globalAlpha=.88;
   const r=D.Q.length>3000?1.2:1.75;
   for(const [u,v,,color] of points){c.fillStyle=color;c.beginPath();c.arc(u,v,r,0,7);c.fill()}
   c.globalAlpha=1;
   if(opt.split){c.fillStyle='#33465c';c.fillText(before?'Before':'After',L+14,23);c.fillRect(L,0,1,h)}
   const ax=L+width-54,ay=h-52;
   ['X','Y','Z'].forEach((name,i)=>{
    const dx=right[i]*32,dy=-up[i]*32;c.fillStyle=c.strokeStyle=['#cd493e','#168357','#2469d6'][i];c.lineWidth=2;
    c.beginPath();c.moveTo(ax,ay);c.lineTo(ax+dx,ay+dy);c.stroke();c.fillText(name,ax+1.25*dx-4,ay+1.25*dy+4);
   });
   c.restore();
  }
 }
 function graph(el,series,hover){
  const {c,w,h}=surface(el),W=w-74,H=h-42;
  const top=Math.max(.000001,...series.flatMap(x=>x.trace.filter(Number.isFinite))),n=Math.max(1,...series.map(x=>x.trace.length-1));
  c.fillStyle='#607185';
  for(let j=0;j<=3;j++){
   const y=12+j*H/3;c.fillText((top*(1-j/3)).toPrecision(3),2,y+4);
   c.strokeStyle='#e4e9ee';c.beginPath();c.moveTo(58,y);c.lineTo(w-16,y);c.stroke();
  }
  c.fillText('0',58,h-6);c.fillText('Iteration '+n,w-87,h-6);
  const index=Math.round(Math.max(0,Math.min(1,(hover-58)/W))*n);
  series.forEach(({trace,method},j)=>{
   c.beginPath();c.strokeStyle=c.fillStyle=colors[method];c.lineWidth=2;
   trace.forEach((v,i)=>{if(Number.isFinite(v))c.lineTo(58+W*i/n,12+H*(1-v/top))});c.stroke();
   const i=Number.isFinite(index)?Math.min(trace.length-1,index):trace.length-1;
   if(Number.isFinite(trace[i])){
    c.beginPath();c.arc(58+W*i/n,12+H*(1-trace[i]/top),3,0,7);c.fill();
    if(Number.isFinite(index))c.fillText('#'+i+'   '+trace[i].toPrecision(4)+' m',w-145,18+j*17);
   }
  });
 }
 return {cam,fit,draw,graph,colors};
})();
