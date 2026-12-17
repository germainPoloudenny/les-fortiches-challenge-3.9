// Apply a process-local specimen identity guard to TEM-view's map cache.
import {registerHooks} from 'node:module';
import {readFileSync} from 'node:fs';
import {join} from 'node:path';
import {pathToFileURL} from 'node:url';
const sim = pathToFileURL(join(process.env.TEMVIEW_ROOT,'js','sim.js')).href;
registerHooks({load(id,context,next){
  if(id!==sim) return next(id,context);
  const marker='  maps(opts) {';
  const source=readFileSync(new URL(id),'utf8');
  if(source.split(marker).length!==2) throw Error('Unexpected map implementation');
  const code=marker+`
    if (this.mapOwner !== this.spec) {
      this.mapCache.clear();
      this.mapOwner = this.spec;
    }`;
  return {format:'module',source:source.replace(marker,code),shortCircuit:true};
}});
