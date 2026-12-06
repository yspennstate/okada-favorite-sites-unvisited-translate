"""Compare Green predictions and fixed-design independent path replicates."""
from pathlib import Path
import csv
import math
import sys

base = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent

def read(name):
    with (base/name).open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def binomial_tail(trials,p,k,up):
    """Inclusive directional tail, summed from the observation toward the edge."""
    if k<0 or k>trials:
        return float((k<0)==up)
    mass = math.exp(math.lgamma(trials+1)-math.lgamma(k+1)-math.lgamma(trials-k+1)
                    +k*math.log(p)+(trials-k)*math.log1p(-p))
    terms=[mass]
    while (k<trials if up else k>0):
        if up:
            mass *= (trials-k)/(k+1)*p/(1-p)
            k+=1
        else:
            mass *= k/(trials-k+1)*(1-p)/p
            k-=1
        terms.append(mass)
        if mass==0: break
    return min(1., math.fsum(terms))

def main():
    sample=read('paths.tsv')
    expected=read('spectral.tsv')
    # Allow only completed batches. Each has all eight cases and three patterns.
    batches={}
    for r in sample:
        batch=int(r['batch'])
        key=int(r['case']),int(r['pattern'])
        assert key not in batches.setdefault(batch,{})
        batches[batch][key]=r
    last=max(b for b,rows in batches.items() if len(rows)==24)
    assert last>=12
    out=csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    out.writerow(('radius','edge','pattern','full_n','full_mean','pred_mean','full_frac_ge8',
                  'pred_frac_ge8','fixed_n','fixed_mean','fixed_frac_ge8','mean_p','tail_p'))
    for i,row in enumerate(expected):
        key=i//3,int(row['pattern'])
        r=batches[last][key]
        assert (r['radius'],r['edge'])==(row['radius'],row['edge'])
        start=batches[4][key]
        end=batches[12][key]
        def delta(k): return int(end[k])-int(start[k])
        n,total,tails=delta('trials'),delta('sum_visits'),delta('tail_ge8')
        g=float(row['g'])
        p=1/g
        q=(1-p)**7
        # S counts tosses through success n. P(S<=t)=P(Bin(t,p)>=n).
        if total < n*g:
            mean_p=2*binomial_tail(total,p,n,True)
        else:
            mean_p=2*binomial_tail(total-1,p,n-1,False)
        tail_p=2*binomial_tail(n,q,tails,tails>=n*q)
        m=int(r['trials'])
        out.writerow((r['radius'],r['edge'],r['pattern'],m,
                      f"{int(r['sum_visits'])/m:.9f}",f'{g:.9f}',
                      f"{int(r['tail_ge8'])/m:.9f}",f'{q:.9f}',
                      n,f'{total/n:.9f}',f'{tails/n:.9f}',f'{min(1.,mean_p):.9g}',
                      f'{min(1.,tail_p):.9g}'))

if __name__=='__main__':
    main()
