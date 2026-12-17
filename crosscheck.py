"""Cross-check selected spin sums with the earlier parity DP."""
from pathlib import Path
from math import comb
import importlib.util
import sys
from checks import counts, lift, need

def audit(verifier):
    path = Path(verifier)
    spec = importlib.util.spec_from_file_location('parity', path)
    parity = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(parity)
    # Build the two graphs from definitions in vertex order and
    # restore the edge index of checks.py to set the weight.
    for graph in ['cube', 'Wagner']:
        if graph == 'cube':
            order = sorted((u,v) for u in range(8) for v in range(u+1,8)
                           if (u^v).bit_count()==1)
            independent = [i for i in range(8) if i.bit_count()%2]
        else:
            order = [(i,(i+1)%8) for i in range(8)]+[(i,i+4) for i in range(4)]
            independent = [1,3,6]
        es = []
        for i,(u,v) in enumerate(order):
            match = list(range(3))
            if i<2:
                match[i],match[i+1] = match[i+1],match[i]
            es.append([u,v,3+i%5,9,match])
        base,lifted,_ = parity.parse(dict(vertices=8,sheets=3,edges=es,separator=[1,32]))
        need(lifted == lift(es), "sheet indexing")
        for m,edges in [(1,base),(3,lifted)]:
            n = 8*m
            c = counts(n,edges,[m*u+j for u in independent for j in range(m)])
            # Recover cut counts from the even boundary counts: replace
            # the field factor by 1+z or 1-z, then change to a minus-spin marker.
            by_sheet = sorted(edges, key=lambda e: (e[0]%m, e[0], e[1]))
            coeff = parity.high_temperature(by_sheet)
            back = [0]*(n+1)
            for j,p in enumerate(coeff):
                for k in range(2*j+1):
                    for l in range(n-2*j+1):
                        back[k+l] += (-1)**(j+k)*p*comb(2*j,k)*comb(n-2*j,l)
            need(c==back, "cut counts do not match parity")
            print(graph, "sheets", m, "all", n+1, "cut counts match",
                  "position", parity.position(coeff,1,32))

if __name__ == "__main__":
    audit(sys.argv[1])
