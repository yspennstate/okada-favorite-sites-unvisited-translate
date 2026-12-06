"""Finite Dirichlet Green matrices on the horizontal axis of a lattice square."""
import csv
import math
import sys

CASES = [(64,8), (256,8), (512,100), (1024,12), (2048,900),
         (4096,16), (16384,7000), (65536,32)]

def patterns(edge):
    mid = edge + edge//2
    return [[mid], list(range(mid-3,mid+4)),
            [edge+j*edge//8 for j in range(1,8)]]

def green(radius, sites):
    # Odd sine modes alone are nonzero at y=0. Use expm1 to avoid
    # cancellation at the lowest frequency and exponentially scaled sinh.
    pairs = [(x,z) for x in sites for z in sites if x <= z]
    terms = {p:[] for p in pairs}
    block_sums = {p:[] for p in pairs}
    for k in range(1,2*radius,2):
        a = 2*math.asinh(math.sin(math.pi*k/(4*radius)))
        factor = 2/(radius*math.sinh(a)*(-math.expm1(-4*radius*a)))
        for p in pairs:
            x,z = p
            value = (factor * math.exp((x-z)*a)
                     * math.expm1(-2*(x+radius)*a) * math.expm1(-2*(radius-z)*a))
            terms[p].append(value)
        if k%512 == 511:
            for p in pairs:
                block_sums[p].append(math.fsum(terms[p]))
                terms[p].clear()
    return {p:math.fsum(block_sums[p]+terms[p]) for p in pairs}

def solve(matrix, b):
    rows = [r[:]+[v] for r,v in zip(matrix,b)]
    for i,row in enumerate(rows):
        # Leading Schur complements of a Green matrix are positive definite.
        d = row[i]
        assert d>0
        for j in range(i,len(row)):
            row[j] /= d
        for m,other in enumerate(rows):
            if m==i:
                continue
            c = other[i]
            for j in range(i,len(other)):
                other[j] -= c*row[j]
    return [r[-1] for r in rows]

def run():
    out = csv.writer(sys.stdout,delimiter='\t',lineterminator='\n')
    out.writerow(('radius','edge','pattern','g','p_ge8'))
    for radius,edge in CASES:
        traps = patterns(edge)
        values = green(radius,sorted({0}.union(*map(set,traps))))
        for j,h in enumerate(traps):
            row = [values[0,z] for z in h]
            mat = [[values[min(x,z),max(x,z)] for z in h] for x in h]
            coeff = solve(mat,row)
            g = values[0,0]-sum(x*z for x,z in zip(row,coeff))
            out.writerow((radius,edge,j,f'{g:.12f}',f'{(1-1/g)**7:.12f}'))
        sys.stdout.flush()

def endpoint_cases():
    radius=2**21
    sites=[0,2,radius//2]
    values=green(radius,sites)
    print('case\tradius\tg\tp_ge8')
    for name,h in zip(('near2m','far2m'),sites[1:]):
        g=values[0,0]-values[0,h]**2/values[h,h]
        print(name,radius,format(g,'.12f'),format((1-1/g)**7,'.12f'),sep='\t')

if __name__=='__main__':
    if sys.argv[1:]==['--endpoints']:
        endpoint_cases()
    elif len(sys.argv)==1:
        run()
    else:
        raise SystemExit('usage: spectral.py [--endpoints]')
