// Measure the native spatial envelope on orthogonal Fourier modes by removing
// the common temporal factor. No modification of TEM-view's lens code.
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
const load=name=>import(pathToFileURL(join(process.env.TEMVIEW_ROOT,'js',name+'.js')));
const {Sim}=await load('sim');
const {defaultState}=await load('state');
const s=defaultState();
Object.assign(s,{mode:'tem',spec:'au',kV:200,corrector:false,df:-30});
const sim=new Sim(s);
const n=32,dx=.5, k=1/(4*dx);
const rows=[];
for(const [A1,A1a,alpha] of JSON.parse(process.argv[2])){
  Object.assign(s.ab,{A1,A1a});
  s.profile.convTEM=alpha;
  const temporal=Math.exp(-.5*(Math.PI*sim.lam*sim.focalSpread()*k*k)**2);
  const measured=[];
  for(const axis of [0,1]){
    const re=new Float64Array(n*n), im=new Float64Array(n*n);
    for(let i=0;i<re.length;i++){
      const arg=.5*Math.PI*(axis?Math.floor(i/n):i%n);
      re[i]=Math.cos(arg); im[i]=Math.sin(arg);
    }
    const w=sim.lensWave({n,dx},{exit:{re,im}});
    measured.push(Math.hypot(w.re[0],w.im[0])/temporal);
  }
  rows.push({A1,A1a,alpha,k,measured,lam:sim.lam,df:sim.dfA(),cs:sim.CsA()});
}
console.log(JSON.stringify(rows));
