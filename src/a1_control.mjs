// Test only the twofold term in the envelope, retaining TEM-view's phase and
// Gaussian source convention. Apply in memory to this Node process alone.
import {registerHooks} from 'node:module';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
const sim = pathToFileURL(join(process.env.TEMVIEW_ROOT,'js','sim.js')).href;
registerHooks({load(id,context,next){
  if(id!==sim) return next(id,context);
  const old='const g = df * lam * k + Cs * lam * lam * lam * k * k2;';
  const source=readFileSync(new URL(id),'utf8');
  if(source.split(old).length!==2) throw Error('Unexpected lens implementation');
  const code=`
          const axis = 2 * ab.A1a * Math.PI / 180;
          const u = ab.A1 * Math.cos(axis), v = ab.A1 * Math.sin(axis);
          const d = df + Cs * lam * lam * k2;
          const g = ab.A1 === 0 ? df * lam * k + Cs * lam * lam * lam * k * k2
             : lam * Math.hypot((d+u)*kx+v*ky, (d-u)*ky+v*kx);`;
  return {format:'module',source:source.replace(old,code),shortCircuit:true};
}});
