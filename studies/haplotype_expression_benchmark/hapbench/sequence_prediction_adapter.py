"""Convert nonnegative sequence-model haplotype readouts to evaluation endpoints."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .tables import new_output, provenance, digest
from .gene_evaluate import require


def adapt(frame):
    out=frame.copy()
    require(not out.duplicated(['sample_id','gene_id','model']).any(),'Duplicate prediction keys')
    require(out.status.isin(['ok','unavailable','excluded']).all(),'Unknown prediction status')
    ok=out.status.eq('ok')
    h=out.loc[ok,['prediction_H1','prediction_H2']]
    require(np.isfinite(h).all().all() and (h>=0).all().all(),'Invalid successful sequence predictions')
    out['predicted_average']=np.nan;out['predicted_contrast']=np.nan
    out.loc[ok,'predicted_average']=np.log2(1+(h.prediction_H1+h.prediction_H2)/2)
    out.loc[ok,'predicted_contrast']=np.log2(h.prediction_H1+1e-6)-np.log2(h.prediction_H2+1e-6)
    out['qc_status']=np.where(ok,'complete','unavailable')
    out['missing_reasons']=out.reason.fillna('')
    out['prediction_scale']='log2_coverage_mean_plus1_and_log2_haplotype_ratio_eps1e-6'
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sequence-bundle',type=Path,required=True)
    p.add_argument('--linear',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    for line in (a.sequence_bundle/'sha256sums.txt').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        require(digest(a.sequence_bundle/name.strip().lstrip('*'))==expected,'Sequence bundle checksum mismatch')
    source=a.sequence_bundle/'predictions_alphagenome.tsv.gz'
    ag=adapt(pd.read_csv(source,sep='\t'))
    linear=pd.read_csv(a.linear,sep='\t')
    pd.concat([linear,ag],ignore_index=True).to_csv(out/'predictions.tsv.gz',sep='\t',index=False)
    provenance(out,[source,a.linear],dict(average='log2(1+(H1+H2)/2)',contrast='log2(H1+1e-6)-log2(H2+1e-6)',linear='unchanged'),dict(sequence_rows=len(ag),sequence_ok=int(ag.qc_status.eq('complete').sum())))


if __name__=='__main__':main()
