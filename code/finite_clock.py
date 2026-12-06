"""Integer renewal calculation of sum_path Z_n(k), with direct path enumeration."""
import math
import sys
from collections import Counter
from functools import lru_cache

ORIGIN = (0, 0)
STEPS = ((1, 0), (0, 1), (-1, 0), (0, -1))
PATTERNS = {
    'neighbor': ((1, 0),),
    'two_sided': ((-1, 0), (2, 1)),
    'singleton': ((12, 0),),
    'cluster7': tuple((x, 0) for x in range(9, 16)),
    'spread7': ((12, 0), (8, 8), (0, 12), (-8, 8), (-12, 0), (-8, -8), (0, -12))
}

@lru_cache(maxsize=None)
def unrestricted(dx, dy, length):
    # The two diagonal coordinates each follow a 1-D walk. Every pair
    # of their signs corresponds to exactly one planar increment.
    a, b = dx+dy, dx-dy
    if abs(a)>length or abs(b)>length or (length+a)%2:
        return 0
    return math.comb(length,(length+a)//2)*math.comb(length,(length+b)//2)

def convolution(left, right, n):
    return [sum(left[j]*right[k-j] for j in range(k+1)) for k in range(n+1)]

def renewal(n, traps, levels):
    sites = (ORIGIN,) + traps
    kernels = [[[unrestricted(b[0]-a[0],b[1]-a[1],k) for k in range(n+1)]
                for b in sites] for a in sites]
    first = [[0]*(n+1) for a in sites]
    avoid_all, avoid_traps = [1], [1]
    for k in range(1,n+1):
        for b in range(len(sites)):
            continuations = sum(first[c][j]*kernels[c][b][k-j]
                                for c in range(len(sites)) for j in range(1,k))
            first[b][k] = kernels[0][b][k] - continuations
            assert first[b][k]>=0
        avoid_all.append(4*avoid_all[-1] - sum(f[k] for f in first))
        avoid_traps.append(avoid_all[k] + sum(first[0][j]*avoid_traps[k-j] for j in range(1,k+1)))
    # Reversed discovery prefix and independent suffix, with further good
    # first returns convolved in to raise the site's visit requirement.
    counts = convolution(avoid_all,avoid_traps,n)
    result = {}
    for q in range(1,max(levels)+1):
        if q in levels:
            result[q]=counts[n]
        if q<max(levels):
            counts=convolution(counts,first[0],n)
    return result

def direct(n, patterns, levels):
    totals = {name: Counter() for name in patterns}
    visits = Counter({ORIGIN: 1})
    def walk(t,x,y):
        if t==n:
            for name,h in patterns.items():
                for (u,v),c in visits.items():
                    if any((u+dx,v+dy) in visits for dx,dy in h):
                        continue
                    for q in levels:
                        totals[name][q] += int(c>=q)
            return
        for dx,dy in STEPS:
            z = (x+dx,y+dy)
            visits[z]+=1
            walk(t+1,*z)
            visits[z]-=1
            if visits[z]==0:
                del visits[z]
    walk(0,0,0)
    return totals

if __name__=='__main__':
    n=8
    levels=(1,2,4)
    small_patterns={'neighbor':PATTERNS['neighbor'],'two_sided':PATTERNS['two_sided'],
                    'three_sided':((-1,0),(1,0),(0,-1)),
                    'diagonal':((1,1),(-1,-1))}
    observed=direct(n,small_patterns,levels)
    print('n\tpattern\tvisits_at_least\tsum_over_paths\texpected_count\tcheck')
    for name,traps in small_patterns.items():
        totals=renewal(n,traps,levels)
        for q in levels:
            assert totals[q]==observed[name][q]
            print(n,name,q,totals[q],format(totals[q]/4**n,'.10g'),'enumerated',sep='\t')
    for name,traps in PATTERNS.items():
        n=256
        for q,total in renewal(n,traps,(1,4,8,16)).items():
            print(n,name,q,total,format(total/4**n,'.10g'),'integer_renewal',sep='\t')
