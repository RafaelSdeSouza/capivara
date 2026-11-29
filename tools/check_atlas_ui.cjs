// Verify generated Atlas scripts and presentation data without modifying source products.
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const root = process.argv[2] || 'docs/atlas';
const read = p => fs.readFileSync(path.join(root,p),'utf8');
const parse = p => JSON.parse(read(p));
const palette = ["#4477AA","#EE6677","#228833","#CCBB44","#66CCEE","#AA3377","#EE8866","#332288"];
const workspace = read('index.html'), gallery = read('gallery.html');
for (const [name,html] of [['index',workspace],['gallery',gallery]]) {
  const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)];
  assert.ok(scripts.length, name + ' scripts missing');
  for (const [i,script] of scripts.entries()) new vm.Script(script[1], {filename:name+'-'+i+'.js'});
}
for (const tab of ['emission','kinematics','stellar','dynamics']) {
  assert.ok(workspace.includes('data-page="'+tab+'"'));
  assert.ok(workspace.includes('id="'+tab+'"'));
}
const collection = parse('objects/collection.json');
assert.equal(collection.entries.length,15);
let review = 0;
for(const e of collection.entries){
  const data = parse('objects/'+e.object+'.json');
  assert.equal(data.object,e.object);
  const rs=data.regions;
  const total=rs.reduce((a,r)=>a+r.n_spaxels,0);
  assert.equal(total,e.n_spaxels);
  assert.equal(rs.length,e.n_regions);
  const dominant=Math.max(...rs.map(r=>r.n_spaxels))/total;
  const singletons=rs.filter(r=>r.n_spaxels===1).length;
  const low=rs.filter(r=>r.complete_fraction<.7).length;
  const isolated=rs.filter(r=>r.n_neighbours===0).length;
  const level=dominant>=.9||singletons>=3?'review':dominant>=.7||singletons>0||low>0?'caution':'unflagged';
  assert.ok(Math.abs(e.partition_quality.dominant_fraction-dominant)<1e-10);
  assert.equal(e.partition_quality.singletons,singletons);
  assert.equal(e.partition_quality.low_coverage,low);
  assert.equal(e.partition_quality.isolated,isolated);
  assert.equal(e.partition_quality.level,level);
  if(level==='review') review++;
  const svg=read('objects/'+e.object+'-regions.svg');
  for(const c of [...svg.matchAll(/fill="(#[0-9a-fA-F]{6})"/g)].map(m=>m[1])){
    assert.ok(palette.includes(c)||c==='#F4F5F7',e.object+' unexpected thumbnail colour '+c);
  }
  for(const c of palette) assert.ok(svg.includes('fill="'+c+'"'),e.object+' missing region colour '+c);
}
assert.equal(review,5);
assert.ok(gallery.includes('index.html?object=8932-3701'));
console.log('PASS: Atlas script syntax, 15 numerical entries, 5 review-tier entries, palette and physical navigation checks.');
