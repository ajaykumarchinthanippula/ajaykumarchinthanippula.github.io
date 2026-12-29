// 2D potential flow around a NACA 0015 section (Hess-Smith source-vortex panel method).
// Inviscid and single phase: it predicts where pressure could reach vapor pressure, not the cavity itself.
const Flow=(()=>{
const T=.15,M=80,X=[],Y=[];
const half=x=>5*T*(.2969*Math.sqrt(x)-.126*x-.3516*x*x+.2843*x**3-.1036*x**4);
for(let i=0;i<=M;i++){const x=(1+Math.cos(Math.PI*i/M))/2;X.push(x);Y.push(-half(x))}   // lower side, trailing to leading edge
for(let i=1;i<=M;i++){const x=(1-Math.cos(Math.PI*i/M))/2;X.push(x);Y.push(half(x))}    // upper side
Y[0]=Y[2*M]=0;
const N=2*M,P=[];
for(let i=0;i<N;i++){const dx=X[i+1]-X[i],dy=Y[i+1]-Y[i],l=Math.hypot(dx,dy);P.push({x:X[i],y:Y[i],l,c:dx/l,s:dy/l,mx:(X[i]+X[i+1])/2,my:(Y[i]+Y[i+1])/2})}
// velocity at (x,y) from unit source on panel j: [us,vs]; a unit vortex gives [vs,-us] (clockwise positive)
const infl=(x,y,p,self)=>{
  const dx=x-p.x,dy=y-p.y,a=dx*p.c+dy*p.s,b=-dx*p.s+dy*p.c;
  const u=self?0:Math.log((a*a+b*b)/((a-p.l)**2+b*b))/(4*Math.PI);
  const v=self?.5:(Math.atan2(b,a-p.l)-Math.atan2(b,a))/(2*Math.PI);
  return[u*p.c-v*p.s,u*p.s+v*p.c]};
// unknowns: N source strengths and one vortex strength; right sides for flow along x and along y
const A=[],Tq=[];
let k1=new Float64Array(N+1),B1=0,B2=0;
for(let i=0;i<N;i++){const p=P[i],r=new Float64Array(N+3),t=new Float64Array(N+1);
  for(let j=0;j<N;j++){const[u,v]=infl(p.mx,p.my,P[j],i===j);
    r[j]=-u*p.s+v*p.c;t[j]=u*p.c+v*p.s;r[N]+=-v*p.s-u*p.c;t[N]+=v*p.c-u*p.s}
  r[N+1]=p.s;r[N+2]=-p.c;A.push(r);Tq.push(t)}
const K=new Float64Array(N+3);for(let j=0;j<=N;j++)K[j]=Tq[0][j]+Tq[N-1][j];
K[N+1]=-(P[0].c+P[N-1].c);K[N+2]=-(P[0].s+P[N-1].s);A.push(K);
for(let c=0;c<=N;c++){let q=c;for(let r=c+1;r<=N;r++)if(Math.abs(A[r][c])>Math.abs(A[q][c]))q=r;[A[c],A[q]]=[A[q],A[c]];
  for(let r=0;r<=N;r++)if(r!==c){const f=A[r][c]/A[c][c];if(f)for(let j=c;j<N+3;j++)A[r][j]-=f*A[c][j]}}
const S=[0,1].map(k=>A.map((r,i)=>r[N+1+k]/r[i]));
// surface tangential speed for each unit flow
const Vt=[0,1].map(k=>P.map((p,i)=>{let v=k?p.s:p.c;for(let j=0;j<=N;j++)v+=Tq[i][j]*S[k][j];return v}));
const len=P.reduce((a,p)=>a+p.l,0);
const surface=al=>{const c=Math.cos(al),s=Math.sin(al);let min=1,at=0;const cp=P.map((p,i)=>{const v=c*Vt[0][i]+s*Vt[1][i],q=1-v*v;if(q<min){min=q;at=p.mx}return q});
  return{cp,min,at,cl:2*len*(c*S[0][N]+s*S[1][N])}};
const point=(x,y)=>{const o=[1,0,0,1];for(let j=0;j<N;j++){const[u,v]=infl(x,y,P[j],false);for(const k of[0,1]){o[2*k]+=u*S[k][j]+v*S[k][N];o[2*k+1]+=v*S[k][j]-u*S[k][N]}}return o};
const inside=(x,y)=>x>0&&x<1&&Math.abs(y)<half(x);
return{surface,point,inside,half,P};
})();
if(typeof module!=='undefined')module.exports=Flow;
