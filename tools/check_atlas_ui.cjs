// Verify generated Atlas scripts and presentation data without modifying source products.
const fs = require('node:fs');
const path = require('node:path');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const root = process.argv[2] || 'docs/atlas';
const read = p => fs.readFileSync(path.join(root,p),'utf8');
const parse = p => JSON.parse(read(p));
const palette = ["#1E295B","#E3D75A","#4E74A6","#B58B2B","#68A69C","#C96442","#80538A","#44312A"];
const workspace = read('index.html'), gallery = read('gallery.html'), views = read('views.html');
for (const [name,html] of [['index',workspace],['gallery',gallery],['views',views]]) {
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
    assert.ok(palette.includes(c)||c==='#FCFCFA',e.object+' unexpected thumbnail colour '+c);
  }
  for(const c of palette) assert.ok(svg.includes('fill="'+c+'"'),e.object+' missing region colour '+c);
}
assert.equal(review,5);
assert.ok(gallery.includes('index.html?object=8932-3701'));
assert.ok(gallery.includes('views.html?object=8602-12705'));
assert.ok(workspace.includes(palette[0]) && views.includes(palette[0]));
const full = parse('data/8602-12705/views.json');
const evidence = parse('data/8602-12705/resolution-evidence.json');
assert.equal(full.schema,'capivara-galaxy-views-v1');
assert.equal(full.object,'8602-12705');
assert.equal(full.provenance.native_channels,4563);
assert.equal(full.nx,74);
assert.equal(full.ny,74);
assert.equal(full.resolutions.representations[0].suggested_k,8);
assert.deepEqual(full.resolutions.representations[0].cuts.map(c=>c.k),evidence.candidate_grid);
assert.equal(evidence.suggested_display_k,8);
assert.equal(evidence.across_fold_competing_curve_candidate_k,12);
assert.match(evidence.selection_status,/^ABSTAIN:/);
assert.ok(views.includes('scientific selection abstains'));
const thumb = read('data/8602-12705/resolution-eight-regions.svg');
for (const c of palette) assert.ok(thumb.includes('fill="'+c+'"'));
assert.ok(thumb.includes('exploratory display suggestion'));
console.log('PASS: Atlas scripts, 15 measured entries, 5 review-tier entries, original palette, full-cube case and abstention checks.');
