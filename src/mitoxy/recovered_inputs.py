"""Public input preparation for recovered original notebooks."""
import csv
import json
import shutil

from .data import ROOT,sha256,check_source

def prepare(include_gdc=False):
    with (ROOT/'config/original_public_source_manifest.csv').open(newline='') as handle:
        rows=list(csv.DictReader(handle))
    sources=json.loads((ROOT/'config/public_sources.json').read_text())
    by_sha={s['sha256']:s for s in sources if s.get('sha256')}
    for r in rows:
        spec=by_sha.get(r['sha256'])
        if not spec:
            continue
        src=ROOT/'data/raw'/spec['path']
        if not src.is_file():
            continue
        # Record the exact accepted edition, even for previously populated caches.
        matched = check_source(src, spec)
        r.update(sha256=matched['sha256'], size_bytes=str(matched['bytes']), source_url=matched['url'])
        dest=ROOT/r['relative_path']
        if src!=dest and (not dest.is_file() or sha256(dest)!=r['sha256']):
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src,dest)
    if include_gdc:
        stage_clinical(rows)
    dest=ROOT/'data/provenance/paper_public_source_manifest.csv';dest.parent.mkdir(parents=True,exist_ok=True)
    with dest.open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    return rows


def stage_clinical(rows):
    """Use the checksum-locked public projection. Keep old API caches untouched."""
    row, = [r for r in rows if r['role']=='clinical API response']
    folder=ROOT/'config/clinical'
    frozen=folder/'TCGA-KIRC_clinical.json'
    meta=json.loads((folder/'provenance.json').read_text())
    if sha256(frozen)!=row['sha256'] or row['sha256']!=meta['sha256']:
        raise ValueError('GDC snapshot checksum mismatch')
    cases=json.loads(frozen.read_text())['data']['hits']
    ids={case['submitter_id'] for case in cases}
    if len(cases)!=meta['cases'] or len(ids)!=len(cases) or any('follow_ups' not in case for case in cases):
        raise ValueError('GDC snapshot incomplete or contains duplicate cases')
    output=ROOT/row['relative_path']
    output.parent.mkdir(exist_ok=True,parents=True)
    if not output.is_file() or sha256(output)!=row['sha256']:
        shutil.copyfile(frozen,output)
