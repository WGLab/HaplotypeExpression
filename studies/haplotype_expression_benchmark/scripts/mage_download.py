#!/usr/bin/env python3
"""Discover public MAGE assets; download only explicitly selected assets on server.

catalog writes a frozen URL/size/checksum manifest, not RNA/WGS bulk data.
fetch takes one or more exact asset IDs from that catalog. No archive extraction.
"""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request


def request(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers={
        'User-Agent': 'hapbench-MAGE-validation'}), timeout=120)


def get_json(url):
    with request(url) as response:
        return json.load(response)


def catalog(out):
    assets, repos = [], {}
    for repo in ['mccoy-lab/MAGE', 'PejLab/ASE_Data']:
        sha = get_json(f'https://api.github.com/repos/{repo}/commits/main')['sha']
        repos[repo] = sha
        prefix = repo.replace('/', '__')
        for filename in (['README.md', 'ASE_MAGE.tar.xz'] if repo.startswith('PejLab') else ['README.md']):
            assets.append(dict(asset_id=f'{prefix}__{filename}',
                url=f'https://raw.githubusercontent.com/{repo}/{sha}/{filename}',
                repository=repo, commit=sha))
    record = get_json('https://zenodo.org/api/records/10535719')
    for item in record['files']:
        name = item['key']
        if Path(name).name != name:
            raise ValueError(f'Unsafe Zenodo file key: {name}')
        assets.append(dict(asset_id=f'zenodo10535719__{name}',
            url=item['links']['self'], size=item['size'], checksum=item['checksum']))
    result = dict(repositories=repos, zenodo_record=record['id'], assets=assets,
        wgs_directory='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/',
        rna_bioproject='PRJNA851328')
    Path(out).write_text(json.dumps(result, indent=2)+'\n')
    for a in assets:
        print(a['asset_id'], a.get('size', 'unknown'), sep='\t')


def fetch(manifest, names, out):
    assets = {a['asset_id']: a for a in json.loads(Path(manifest).read_text())['assets']}
    if set(names)-assets.keys():
        raise ValueError(f'Unknown asset IDs: {set(names)-assets.keys()}')
    root = Path(out)
    root.mkdir(parents=True, exist_ok=True)
    for name in names:
        if Path(name).name != name:
            raise ValueError('Asset IDs must be basenames')
        a = assets[name]
        dest = root/name
        if dest.exists():
            raise FileExistsError(f'{dest}: verify prior receipt instead of overwriting')
        temp = root/(name+'.partial')
        sha, md5, size = hashlib.sha256(), hashlib.md5(), 0
        with request(a['url']) as response, temp.open('wb') as handle:
            while chunk := response.read(1024*1024):
                handle.write(chunk)
                sha.update(chunk)
                md5.update(chunk)
                size += len(chunk)
        if 'size' in a and size != a['size']:
            raise ValueError(f'{name}: size mismatch')
        if 'checksum' in a:
            algorithm, expected = a['checksum'].split(':', 1)
            actual = {'md5': md5.hexdigest(), 'sha256': sha.hexdigest()}[algorithm]
            if actual != expected:
                raise ValueError(f'{name}: checksum mismatch')
        with temp.open('rb') as handle:
            if handle.read(80).startswith(b'version https://git-lfs.github.com'):
                raise ValueError('Git LFS pointer received; resolve content URL before retrying')
        temp.rename(dest)
        receipt = dict(a, downloaded_bytes=size, sha256=sha.hexdigest())
        (root/(name+'.receipt.json')).write_text(json.dumps(receipt, indent=2)+'\n')
        print(dest)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='command', required=True)
    c = sub.add_parser('catalog')
    c.add_argument('--out', required=True)
    f = sub.add_parser('fetch')
    f.add_argument('--catalog', required=True)
    f.add_argument('--asset', action='append', required=True)
    f.add_argument('--out', required=True)
    args = p.parse_args()
    if args.command == 'catalog':
        catalog(args.out)
    else:
        fetch(args.catalog, args.asset, args.out)
