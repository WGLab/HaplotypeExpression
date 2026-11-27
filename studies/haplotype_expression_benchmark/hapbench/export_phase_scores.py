"""Export gene QC from the blocks actually contributing to merged LR labels."""
import argparse
import math
from collections import defaultdict
from pathlib import Path
from .tables import read_table, write_table, new_output, provenance, number
from .la_light import SEP


def aggregate(rows):
    grouped=defaultdict(list);seen=set()
    for row in rows:
        if SEP not in row['gene_id']:raise ValueError('Expected gene/block keys')
        gene,block=row['gene_id'].rsplit(SEP,1)
        key=(row['sample_id'],gene,block)
        if key in seen:raise ValueError('Duplicate block key')
        seen.add(key)
        if set(row['qc_reasons'].split(';'))-{'','low_allelic_depth'}:continue
        depth=number(row['n_phasable'],'block depth',0)
        if depth==0:continue
        phi=number(row['phi_g'],'phi_g',0,1)
        anchors=number(row['n_anchors'],'n_anchors',0)
        effective=number(row['effective_anchors'],'effective_anchors',0)
        h1=number(row['n_H1'],'n_H1',0);h2=number(row['n_H2'],'n_H2',0)
        if not math.isclose(h1+h2,depth,rel_tol=1e-8,abs_tol=1e-8):raise ValueError('Block count mismatch')
        grouped[row['sample_id'],gene].append((depth,phi,anchors,effective,h1,h2))
    output=[]
    for (sample,gene),blocks in sorted(grouped.items()):
        depth=math.fsum(b[0] for b in blocks)
        output.append(dict(sample_id=sample,gene_id=gene,lr_kept_n_blocks=len(blocks),
          lr_kept_min_phi=min(b[1] for b in blocks),
          lr_kept_depth_weighted_phi=math.fsum(b[0]*b[1] for b in blocks)/depth,
          lr_kept_min_anchors=min(b[2] for b in blocks),
          lr_kept_min_effective_anchors=min(b[3] for b in blocks),
          lr_kept_depth=depth,lr_n_H1=math.fsum(b[4] for b in blocks),lr_n_H2=math.fsum(b[5] for b in blocks)))
    return output


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--block-labels',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    result=aggregate(read_table(a.block_labels,('sample_id','gene_id','phi_g','n_anchors','effective_anchors','n_phasable')))
    out=new_output(a.out);write_table(out/'lr_gene_phase_scores.tsv',result)
    provenance(out,[a.block_labels],dict(score='minimum/depth-weighted phi of contributing blocks',
               included_qc_reasons=['','low_allelic_depth']),dict(genes=len(result)))


if __name__=='__main__':main()
