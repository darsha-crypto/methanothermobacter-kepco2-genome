// Export a KBase OrthoMCL Pangenome and the COG hits of its genomes.
// Paste into the browser console of a signed-in KBase Narrative (https://narrative.kbase.us).
// Produces two downloads:
//   pangenome_kbase_export.json   {genomes:[refs], families:[{id, members:[[gene_id, genome_ref]]}],
//                                  cog:{genome_ref:{gene_id:COGxxxx}}}
//   pangenome_family_members_kbase.tsv   family_id, function, gene_id, genome_ref
// Gzip both and place them in data/.
//
// PANGENOME: the Pangenome object; DOMAINS: one DomainAnnotation object per genome
// (KBase app "Annotate Domains in a Genome", library KBasePublicGeneDomains/All-1.0.10).

const PANGENOME = '194524/270/1';
const DOMAINS = ['194524/110/1', '194524/112/1', '194524/114/1', '194524/116/1', '194524/120/1', '194524/122/1',
                 '194524/125/1', '194524/131/1', '194524/134/1', '194524/149/1', '194524/151/1', '194524/272/1'];

const token = document.cookie.split('; ').find(c => c.startsWith('kbase_session=')).split('=')[1];
async function ws(method, params) {
  const r = await fetch('https://kbase.us/services/ws', {method: 'POST', headers: {Authorization: token},
    body: JSON.stringify({version: '1.1', id: '1', method: 'Workspace.' + method, params: [params]})});
  const j = await r.json(); if (j.error) throw new Error(j.error.message); return j.result[0];
}
function download(name, text) {
  const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([text], {type: 'text/plain'}));
  a.download = name; document.body.appendChild(a); a.click(); a.remove();
}

const pg = (await ws('get_objects2', {objects: [{ref: PANGENOME}]})).data[0].data;
// best-scoring COG per gene (bit score), as used for the COG category figure
const cog = {};
for (const ref of DOMAINS) {
  const d = (await ws('get_objects2', {objects: [{ref}]})).data[0].data;
  const best = {};
  for (const genes of Object.values(d.data)) for (const g of genes) {
    let b = null, s = -1;
    for (const [acc, hits] of Object.entries(g[4])) if (acc.startsWith('COG')) for (const h of hits) if (h[3] > s) { s = h[3]; b = acc; }
    if (b) best[g[0]] = b;
  }
  cog[d.genome_ref] = best;
}
const families = pg.orthologs.map(o => ({id: o.id, members: o.orthologs.map(g => [g[0], g[2]])}));
download('pangenome_kbase_export.json', JSON.stringify({genomes: pg.genome_refs, families, cog}));
let tsv = 'family_id\tfunction\tgene_id\tgenome_ref\n';
for (const o of pg.orthologs) for (const g of o.orthologs) tsv += [o.id, (o.function || '').replace(/\t/g, ' '), g[0], g[2]].join('\t') + '\n';
download('pangenome_family_members_kbase.tsv', tsv);
