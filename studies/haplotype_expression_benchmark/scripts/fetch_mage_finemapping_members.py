import json,subprocess,struct,zlib,hashlib
from pathlib import Path
out=Path('studies/haplotype_expression_benchmark/runs/mage_genetic_validation_2026-10-16/sources')
url='https://zenodo.org/api/records/10535719/files/MAGE.v1.0.data.zip/content'
for e in json.load(open(out/'zip_entries.json')):
 if '/eQTL_finemapping_results/' not in e['name'] or not (e['name'].endswith('/README') or ('allAssociations' not in e['name'] and e['name'].endswith('.gz'))):continue
 p=out/Path(e['name']).name
 if p.exists(): continue
 start=e['offset']; end=start+e['compressed']+1024
 raw=subprocess.check_output(['curl','-sSL','--fail','--max-time','60','-r',f'{start}-{end}',url+'?member='+p.name])
 assert raw[:4]==b'PK\x03\x04'
 h=struct.unpack_from('<4s5H3L2H',raw);off=30+h[-2]+h[-1]
 data=zlib.decompress(raw[off:off+e['compressed']],-15) if e['method']==8 else raw[off:off+e['compressed']]
 assert len(data)==e['size'] and zlib.crc32(data)==e['crc']
 p.write_bytes(data); (out/(p.name+'.receipt.json')).write_text(json.dumps(dict(e,url=url,sha256=hashlib.sha256(data).hexdigest()),indent=2));print(p,flush=True)
