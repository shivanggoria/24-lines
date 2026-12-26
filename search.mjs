// Find the arrangement from random starting lines. Needs Node 18 or later, no packages.
//   node search.mjs            mirrored search, stops at the first success (60 seconds at most)
//   node search.mjs plain 60   ordinary search for 60 seconds, for comparison
// n lines in C^d, pushed apart. Coordinates: X[2*(i*d+k)] real, +1 imaginary.
function Lines(d,n){
const N=2*d*n,x=new Float64Array(N),ar=new Float64Array(n*n),ai=new Float64Array(n*n),w=new Float64Array(n*n);let mx=0;
function unit(X){for(let i=0;i<n;i++){let s=0;for(let k=i*2*d;k<(i+1)*2*d;k++)s+=X[k]*X[k];s=1/Math.sqrt(s);for(let k=i*2*d;k<(i+1)*2*d;k++)X[k]*=s}return X}
// soft maximum of |<a,b>|^2, sharpness p, with its slope
function f(Y,p,G){mx=0;const nr=[];for(let i=0;i<n;i++){let s=0;for(let k=i*2*d;k<(i+1)*2*d;k++)s+=Y[k]*Y[k];s=1/Math.sqrt(s);nr.push(s);for(let k=i*2*d;k<(i+1)*2*d;k++)x[k]=Y[k]*s}
 for(let i=0;i<n;i++)for(let j=0;j<i;j++){let r=0,m=0;for(let k=0,a=i*2*d,b=j*2*d;k<d;k++,a+=2,b+=2){r+=x[a]*x[b]+x[a+1]*x[b+1];m+=x[a]*x[b+1]-x[a+1]*x[b]}const q=i*n+j;ar[q]=r;ai[q]=m;const s=r*r+m*m;w[q]=s;if(s>mx)mx=s}
 let Z=0;for(let i=0;i<n;i++)for(let j=0;j<i;j++){const q=i*n+j,t=p*(w[q]-mx);Z+=w[q]=t>-36?Math.exp(t):0}
 if(G){G.fill(0);const c=2/Z;for(let i=0;i<n;i++)for(let j=0;j<i;j++){const q=i*n+j,W=w[q];if(!W)continue;const r=c*W*ar[q],m=c*W*ai[q];for(let k=0,a=i*2*d,b=j*2*d;k<d;k++,a+=2,b+=2){G[a]+=r*x[b]+m*x[b+1];G[a+1]+=r*x[b+1]-m*x[b];G[b]+=r*x[a]-m*x[a+1];G[b+1]+=r*x[a+1]+m*x[a]}}
  for(let i=0;i<n;i++){let t=0;for(let k=i*2*d;k<(i+1)*2*d;k++)t+=G[k]*x[k];for(let k=i*2*d;k<(i+1)*2*d;k++)G[k]=(G[k]-t*x[k])*nr[i]}}
 return mx+Math.log(Z)/p}
const dot=(a,b)=>{let s=0;for(let i=0;i<N;i++)s+=a[i]*b[i];return s};
// one search: call step(k) until it returns false
function Run(X,ladder,mirror){let lv=0,it=0,S=[],Y=[],rho=[],g=new Float64Array(N),g2=new Float64Array(N),x2=new Float64Array(N),dr=new Float64Array(N),F=0,fresh=true;const h=n/2;
 const sym=V=>{if(mirror)for(let i=0;i<h;i++)for(let k=0;k<2*d;k+=2){const a=i*2*d+k,b=(i+h)*2*d+k,r=(V[a]+V[b])/2,m=(V[a+1]-V[b+1])/2;V[a]=V[b]=r;V[a+1]=m;V[b+1]=-m}return V};
 const me={X,mu:1,done:false,step(cnt){while(cnt-->0&&!me.done){const[p,max,tol]=ladder[lv];if(fresh){unit(X);S=[];Y=[];rho=[];F=f(X,p,g);sym(g);fresh=false;it=0}
   dr.set(g);const al=[];for(let k=S.length-1;k>=0;k--){al[k]=rho[k]*dot(S[k],dr);for(let i=0;i<N;i++)dr[i]-=al[k]*Y[k][i]}
   let sc=S.length?1/(rho[S.length-1]*dot(Y[S.length-1],Y[S.length-1])):Math.min(1,.1/Math.sqrt(dot(g,g)+1e-300));for(let i=0;i<N;i++)dr[i]*=sc;for(let k=0;k<S.length;k++){const b=rho[k]*dot(Y[k],dr);for(let i=0;i<N;i++)dr[i]+=S[k][i]*(al[k]-b)}
   let gd=-dot(g,dr);if(!(gd<0)){S=[];Y=[];rho=[];dr.set(g);gd=-dot(g,g)}
   let a=1,F2=0,lo=0,hi=0,ls=0;for(;ls<22;ls++){for(let i=0;i<N;i++)x2[i]=X[i]-a*dr[i];F2=f(x2,p,g2);sym(g2);const q=-dot(g2,dr);if(!(F2<=F+1e-4*a*gd)){hi=a;a=(lo+hi)/2}else if(q<.9*gd){lo=a;a=hi?(lo+hi)/2:a*2}else break}
   let end=ls>=22&&!(F2<F);if(!end){const s=new Float64Array(N),y=new Float64Array(N);for(let i=0;i<N;i++){s[i]=x2[i]-X[i];y[i]=g2[i]-g[i]}const q=dot(s,y);if(q>0){S.push(s);Y.push(y);rho.push(1/q);if(S.length>10){S.shift();Y.shift();rho.shift()}}const df=F-F2;X.set(x2);g.set(g2);F=F2;if(df<tol*Math.abs(F))end=true}
   me.mu=Math.sqrt(mx);if(end||++it>=max){lv++;fresh=true;if(lv>=ladder.length)me.done=true;else if(ladder[lv][3]&&me.mu>ladder[lv][3])me.done=true}}
  unit(X);return !me.done}};return me}
function random(mirror){const X=new Float64Array(N);for(let i=0;i<N;i++)X[i]=(Math.random()+Math.random()+Math.random()+Math.random()-2);if(mirror)for(let i=0;i<n/2;i++)for(let k=0;k<2*d;k+=2){X[(i+n/2)*2*d+k]=X[i*2*d+k];X[(i+n/2)*2*d+k+1]=-X[i*2*d+k+1]}return unit(X)}
function overlaps(X,out){let q=0;for(let i=0;i<n;i++)for(let j=0;j<i;j++){let r=0,m=0;for(let k=0,a=i*2*d,b=j*2*d;k<d;k++,a+=2,b+=2){r+=X[a]*X[b]+X[a+1]*X[b+1];m+=X[a]*X[b+1]-X[a+1]*X[b]}out[q++]=Math.sqrt(r*r+m*m)}return out}
return{Run,random,overlaps,unit,N}}
const PLAIN=[[8,60,1e-6],[20,60,1e-6],[90,80,1e-6],[400,100,1e-6],[2000,140,1e-8],[10000,160,1e-9],[60000,200,1e-10],[5e5,200,1e-11]];
const MIRROR=[[20,40,1e-5],[90,50,1e-5],[400,60,1e-5],[2000,120,1e-7,.392],[10000,160,1e-8,.3745],[60000,200,1e-10,.3705],[5e5,250,1e-11],[5e6,300,1e-12],[5e7,300,1e-13]];
const mirror=process.argv[2]!=='plain',limit=1000*(+process.argv[3]||60),L=Lines(6,24),start=Date.now();
let tries=0,best=9;
while(Date.now()-start<limit){
  const run=L.Run(L.random(mirror),mirror?MIRROR:PLAIN,mirror);while(run.step(50));
  tries++;
  if(run.mu<best){best=run.mu;console.log(`try ${tries}  coherence ${best.toFixed(9)}  ${((Date.now()-start)/1e3).toFixed(1)} s`)}
  if(mirror&&best<.365943){console.log('found it');break}
}
console.log(`${tries} tries, best ${best.toFixed(9)}`);
