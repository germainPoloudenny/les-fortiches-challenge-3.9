// Instrument the probe only, keeping the specimen, scan and detector unchanged.
import {registerHooks} from 'node:module';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
const sim = pathToFileURL(join(process.env.TEMVIEW_ROOT,'js','sim.js')).href;
registerHooks({load(id,context,next){
  if(id!==sim) return next(id,context);
  const marker='P.fft2(pre, pim, n);';
  const source=readFileSync(new URL(id),'utf8');
  if(source.split(marker).length!==2) throw Error('Unexpected STEM implementation');
  const code=`
      if(S.kV===200 && S.df===80 && S.spec==='au' && type==='HAADF'){
        const file=process.env.PROBE_FILE;
        writeFileSync(file+'.native',Buffer.from(pre.buffer));
        const values=JSON.parse(readFileSync(file,'utf8'));
        if(values.length!==pre.length) throw Error('Unexpected probe shape');
        pre.set(values);
      }
      `+marker;
  return {format:'module',source:"import {writeFileSync,readFileSync} from 'node:fs';\n"+source.replace(marker,code),shortCircuit:true};
}});
