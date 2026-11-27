"""Strict edit helper for ORIGINAL forward-oriented, SNV-only haplotype inputs.

Server adapter should import refize_pair and supply the frozen gene-tissue edit
rows. Not valid for indel-shifted sequences or reverse-complemented model tensors.
"""
def refize_pair(h1, h2, chrom, window_start, edits):
    if len(h1) != len(h2):
        raise ValueError('Haplotype lengths differ')
    edits=list(edits)
    if not edits:
        raise ValueError('Empty intervention')
    after=[list(h1),list(h2)];seen=set();expected=[set(),set()]
    for e in edits:
        pos=int(e['pos1'])-1;idx=pos-int(window_start)
        ref,alt=e['ref'],e['alt'];hap=int(float(e['alt_haplotype']))
        if e['chrom']!=chrom or not 0<=idx<len(h1):
            raise ValueError('Candidate outside original window')
        if pos in seen: raise ValueError('Duplicate edit position')
        seen.add(pos)
        if ref not in 'ACGT' or alt not in 'ACGT' or len(ref)!=1 or len(alt)!=1 or ref==alt or hap not in (1,2):
            raise ValueError('Invalid biallelic SNV')
        before=(h1[idx],h2[idx]);want=(alt,ref) if hap==1 else (ref,alt)
        if before!=want:
            raise ValueError(f'WGS/input allele mismatch at {chrom}:{pos+1}: {before} != {want}')
        after[0][idx]=ref;after[1][idx]=ref;expected[hap-1].add(idx)
    result=tuple(''.join(s) for s in after)
    for before,after_seq,changed in zip((h1,h2),result,expected):
        actual={i for i,(a,b) in enumerate(zip(before,after_seq)) if a!=b}
        if actual!=changed: raise AssertionError('Unexpected sequence changes')
    return result
