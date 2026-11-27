"""REF/H1/H2 representation-to-expression audit for a frozen Fig2 target.

One JSON manifest per task. Uses the benchmark AlphaGenome forward API; no
hand-reimplemented head or output scaling. Real-weight pilot required on server.
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import numpy as np


def sha(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
    return h.hexdigest()


def fasta(path):
    op=gzip.open if str(path).endswith('.gz') else open
    records={};name=None
    with op(path,'rt') as f:
        for line in f:
            line=line.strip()
            if line.startswith('>'):
                name=line[1:]
                if name in records: raise ValueError('Duplicate FASTA header')
                records[name]=[]
            elif line:
                if name is None: raise ValueError('Sequence before header')
                records[name].append(line.upper())
    return {k:''.join(v) for k,v in records.items()}


def summarize_track(ref,hap,mask,epsilon=1e-6):
    """Same-coordinate track decomposition; dimensionless cancellation only within track units."""
    ref=np.asarray(ref,dtype=np.float64);hap=np.asarray(hap,dtype=np.float64)
    assert ref.shape==hap.shape==mask.shape and mask.any()
    delta=hap-ref;dr=delta[mask];total_abs=np.abs(dr).sum();net=dr.sum()
    return dict(prediction_REF=float(ref[mask].sum()),prediction_HAP=float(hap[mask].sum()),
        hap_ref_log2fc=float(np.log2((hap[mask].sum()+epsilon)/(ref[mask].sum()+epsilon))),
        exon_delta_sum=float(net),exon_delta_abs_sum=float(total_abs),
        exon_positive_sum=float(dr[dr>0].sum()),exon_negative_sum=float(dr[dr<0].sum()),
        exon_cancellation=float(1-abs(net)/total_abs) if total_abs>0 else None,
        exon_mean_abs_delta=float(np.abs(dr).mean()),whole_window_mean_abs_delta=float(np.abs(delta).mean()))


def embedding_distance(ref,hap,chunk=4096):
    assert ref.shape==hap.shape and ref.ndim==2
    result=np.empty(len(ref),dtype=np.float32)
    for start in range(0,len(ref),chunk):
        delta=hap[start:start+chunk].astype(np.float32)-ref[start:start+chunk].astype(np.float32)
        result[start:start+chunk]=np.linalg.norm(delta,axis=1)
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest',required=True)
    p.add_argument('--weights',required=True)
    p.add_argument('--out',required=True)
    p.add_argument('--device',choices=['cpu','cuda'],default='cuda')
    p.add_argument('--save-full-embeddings',action='store_true')
    p.add_argument('--check-repeat',action='store_true')
    a=p.parse_args();m=json.loads(Path(a.manifest).read_text())
    if m.get('rc',False): raise ValueError('RC embedding alignment requires a separate audited implementation; do not silently average embeddings.')
    out=Path(a.out);out.mkdir(parents=True,exist_ok=False)
    seq=fasta(m['fasta']);assert set(seq)=={'REF','H1','H2'}
    size=m['window_end']-m['window_start'];assert all(len(s)==size and set(s)<=set('ACGTN') for s in seq.values())
    hashes={k:hashlib.sha256(v.encode()).hexdigest() for k,v in seq.items()}
    assert hashes==m['sequence_sha256'],'Sequence provenance mismatch'
    bases={k:np.frombuffer(v.encode(),dtype='S1') for k,v in seq.items()}
    # Mask/padding must be identical: altered N patterns are not SNV effects.
    assert all(np.array_equal(bases[k]==b'N',bases['REF']==b'N') for k in ['H1','H2'])
    exon=np.zeros(size,bool)
    for start,end in m['exon_intervals_0based']:
        assert m['window_start']<=start<end<=m['window_end']
        exon[start-m['window_start']:end-m['window_start']]=True
    assert exon.any()
    targets={}
    for v in m['target_variants']:
        pos=v['pos1']-1-m['window_start'];assert 0<=pos<size
        assert seq['REF'][pos]==v['ref'] and len(v['alt'])==1
        assert v['alt_haplotype'] in [1,2] and v['afc']!=0
        for h in [1,2]: assert seq[f'H{h}'][pos]==(v['alt'] if h==v['alt_haplotype'] else v['ref'])
        targets[pos]=v
    assert len(targets)==len(m['target_variants'])
    tracks=m['tracks'];ids=[int(t['track_id']) for t in tracks];assert len(ids)==len(set(ids))
    import torch
    import alphagenome_pytorch as agp
    model=agp.AlphaGenome.from_pretrained(a.weights).to(a.device).eval()
    lut=torch.zeros(256,4,device=a.device)
    for i,b in enumerate('ACGT'):lut[ord(b),i]=1
    organism=torch.tensor([0],device=a.device)

    def forward(s):
        x=lut[torch.tensor(list(s.encode()),device=a.device)].unsqueeze(0)
        with torch.inference_mode():
            y=model(x,organism,heads=('rna_seq',),resolutions=(1,),return_embeddings=True,return_scaled_predictions=False)
            emb=y['embeddings_1bp'];rna=y['rna_seq'][1]
            assert emb.ndim==3 and emb.shape[:2]==(1,size)
            assert rna.ndim==3 and rna.shape[:2]==(1,size) and rna.shape[2]>max(ids)
            e=emb[0].float().cpu().numpy().copy()
            t=rna[0,:,ids].float().cpu().numpy().copy()
        assert t.shape==(size,len(ids)) and np.isfinite(e).all() and np.isfinite(t).all() and (t>=0).all()
        return e,t

    ref_e,ref_t=forward(seq['REF'])
    repeat={}
    if a.check_repeat:
        e,t=forward(seq['REF'])
        repeat=dict(embedding_max_abs=float(np.max(abs(e-ref_e))),track_max_abs=float(np.max(abs(t-ref_t))))
        # Report, do not infer tiny effects before server has reviewed repeat drift.
        del e,t
    if a.save_full_embeddings:np.save(out/'REF_embeddings.npy',ref_e)
    all_sites=np.unique(np.concatenate([np.flatnonzero(bases[h]!=bases['REF']) for h in ['H1','H2']]))
    sparse=np.unique(np.concatenate([np.arange(max(0,i-128),min(size,i+129)) for i in all_sites])) if len(all_sites) else np.array([],dtype=int)
    np.savez_compressed(out/'REF_embedding_windows.npz',positions0=sparse,embedding=ref_e[sparse])
    summary=[];snv=[];gene_preds={}
    for hap in ['H1','H2']:
        emb,tr=forward(seq[hap]);dist=embedding_distance(ref_e,emb)
        changed=np.flatnonzero(bases[hap]!=bases['REF'])
        if not len(changed):
            np.testing.assert_allclose(emb,ref_e,rtol=1e-5,atol=1e-6)
            np.testing.assert_allclose(tr,ref_t,rtol=1e-5,atol=1e-6)
        if a.save_full_embeddings:np.save(out/f'{hap}_embeddings.npy',emb)
        np.savez_compressed(out/f'{hap}_embedding_windows.npz',positions0=sparse,embedding=emb[sparse])
        np.savez_compressed(out/f'{hap}_profiles.npz',embedding_delta_l2=dist,reference_track=ref_t,haplotype_track=tr,
                            exon_mask=exon,changed_positions0=changed,target_positions0=np.array(sorted(targets)),track_ids=np.array(ids))
        for j,track in enumerate(tracks):
            stat=summarize_track(ref_t[:,j],tr[:,j],exon)
            gene_preds[hap,j]=stat['prediction_HAP']
            signs={int(np.sign(v['afc'])) for v in targets.values() if v['alt_haplotype']==int(hap[-1])}
            direction=next(iter(signs)) if len(signs)==1 else None
            summary.append(dict(donor_id=m['donor_id'],gene_id=m['gene_id'],haplotype=hap,**track,
                target_supported_direction=direction,direction_status='coherent' if len(signs)==1 else ('no_target_alt' if not signs else 'mixed'),
                n_changed_snvs=len(changed),n_target_alts=sum(v['alt_haplotype']==int(hap[-1]) for v in targets.values()),
                embedding_exon_rms=float(np.sqrt(np.mean(dist[exon]**2))),**stat))
            for pos in changed:
                near=slice(max(0,pos-128),min(size,pos+129));v=targets.get(int(pos))
                snv.append(dict(haplotype=hap,**track,pos1=int(pos+m['window_start']+1),ref=seq['REF'][pos],alt=seq[hap][pos],
                    target=bool(v),pip=v['pip'] if v else None,in_exon=bool(exon[pos]),
                    embedding_site_l2=float(dist[pos]),embedding_near_rms=float(np.sqrt(np.mean(dist[near]**2))),
                    track_site_delta=float(tr[pos,j]-ref_t[pos,j]),track_near_mean_abs_delta=float(np.mean(abs(tr[near,j]-ref_t[near,j])))))
        del emb,tr
    for j,track in enumerate(tracks):
        for s in summary:
            if s['track_id']==track['track_id']:s['hap_pair_log2fc']=float(np.log2((gene_preds['H1',j]+1e-6)/(gene_preds['H2',j]+1e-6)))
    for filename,rows in [('gene_summary.tsv',summary),('snv_summary.tsv',snv)]:
        with open(out/filename,'w') as f:
            if rows:
                w=csv.DictWriter(f,list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
    provenance=dict(status='complete',arguments=vars(a),manifest=m,sequence_sha256=hashes,weights_sha256=sha(a.weights),
        code_sha256=sha(__file__),torch=torch.__version__,alphagenome_pytorch=getattr(agp,'__version__','unknown'),
        embedding_shape=list(ref_e.shape),embedding='decoder-side embeddings_1bp returned by benchmark API, verify exact head-input equivalence in pilot',
        repeat=repeat,units='Embedding L2 and RNA track units are different; do not compare their absolute magnitudes as attenuation.',
        interpretation='All hap variants changed jointly vs REF. SNV-local peaks are contextual responses, not isolated causal SNV contributions.')
    (out/'run.json').write_text(json.dumps(provenance,indent=2)+'\n')


if __name__=='__main__':main()
