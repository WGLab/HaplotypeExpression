"""Extract matched SR samples from the public GTEx v8 gene-read GCT, normalize full genes."""
import argparse
import csv
import gzip
import math
from pathlib import Path
from .tables import new_output, read_table, write_table, provenance


def extract(gct, match, out):
    mappings = [r for r in read_table(match) if r['sr_sample_id'] and r['match_level'] in
                ('same_aliquot', 'same_specimen', 'donor_tissue_only')]
    samples = sorted({r['sr_sample_id'] for r in mappings})
    if not samples:
        raise ValueError('No matched SR samples')
    if len(samples) != len(mappings) or len({r['lr_sample_id'] for r in mappings}) != len(mappings):
        raise ValueError('Resolve duplicate sample matches first')
    opener = gzip.open if str(gct).endswith('.gz') else open
    values, genes, seen = [], [], set()
    with opener(gct, 'rt') as h:
        if h.readline().strip() != '#1.2':
            raise ValueError('Expected GCT 1.2')
        ng, ns = map(int, h.readline().split())
        header = h.readline().rstrip('\n').split('\t')
        if len(header) != ns + 2 or len(set(header[2:])) != ns:
            raise ValueError('GCT sample header mismatch')
        missing = set(samples) - set(header[2:])
        if missing:
            raise ValueError(f'Missing SR samples: {sorted(missing)}')
        indices = [header.index(s) for s in samples]
        for line in h:
            fields = line.rstrip('\n').split('\t')
            if len(fields) != ns + 2:
                raise ValueError('Malformed GCT row')
            versioned = fields[0]
            # Preserve PAR_Y suffix: do not collapse onto the chrX ENSG identifier.
            pieces = versioned.split('.', 1)
            gene = pieces[0] + ('_PAR_Y' if versioned.endswith('_PAR_Y') else '')
            if gene in seen:
                raise ValueError(f'Ambiguous unversioned gene: {gene}')
            seen.add(gene)
            counts = [float(fields[i]) for i in indices]
            if any(not math.isfinite(x) or x < 0 for x in counts):
                raise ValueError('Invalid counts')
            genes.append((gene, versioned))
            values.append(counts)
    if len(genes) != ng:
        raise ValueError('GCT gene dimension mismatch')
    library = [math.fsum(row[i] for row in values) for i in range(len(samples))]
    if any(x <= 0 for x in library):
        raise ValueError('Empty SR library')
    out = new_output(out)
    fields = ['sr_sample_id', 'gene_id', 'sr_gene_id_versioned', 'n_reads_all', 'library_size', 'observed_average']
    with gzip.open(out / 'sr_total_counts.tsv.gz', 'wt') as h:
        w = csv.writer(h, delimiter='\t'); w.writerow(fields)
        for (gene, versioned), counts in zip(genes, values):
            for sample, count, total in zip(samples, counts, library):
                w.writerow([sample, gene, versioned, count, total, math.log2(1+1e6*count/total)])
    write_table(out/'sr_library_sizes.tsv', [dict(sr_sample_id=s, library_size=n, n_genes=ng)
                                            for s, n in zip(samples, library)])
    provenance(out, [gct, match], dict(normalization='log2(1+CPM)', denominator='all GCT gene reads',
                                      strip_gene_version=True, preserve_PAR_Y=True),
               dict(samples=len(samples), genes=ng))
    print(f'Extracted {len(samples)} samples, {ng} genes; SR normalization complete', flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--gct', type=Path, required=True)
    p.add_argument('--match', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a=p.parse_args(); extract(a.gct,a.match,a.out)


if __name__ == '__main__':
    main()
