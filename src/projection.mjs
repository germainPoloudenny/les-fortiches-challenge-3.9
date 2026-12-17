// Test the simulator's existing tilted-column approximation on Au only.
// No changes to TEM-view on disk. This is a sensitivity test, not a 3D solution.
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
import {writeFileSync} from 'node:fs';
const load=name=>import(pathToFileURL(join(process.env.TEMVIEW_ROOT,'js',name+'.js')));
const {Sim}=await load('sim');
const {defaultState}=await load('state');
const {specState}=await load('ops');
const frames=[];
for(const useTilt of [false,true])for(const tiltX of [0,3]){
  const s=defaultState();
  Object.assign(s,{spec:'au',mode:'diff'});
  const sim=new Sim(s);
  specState(s,sim,'au');
  Object.assign(s,{mode:'diff',kV:200,camL:1000,tiltX});
  if(useTilt){
    const original=sim.maps.bind(sim);
    sim.maps=opts=>{
      if(!opts.noTilt||!sim.spec.poly||s.spec!=='au')throw Error('Unexpected diffraction path');
      return original({...opts,noTilt:false});
    };
  }
  sim.computeDiff();
  frames.push(Buffer.from(Float32Array.from(sim.diffDisp.arr).buffer));
}
writeFileSync(process.argv[2],Buffer.concat(frames),{flag:'wx'});
