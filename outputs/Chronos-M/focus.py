"""Optional locally reviewed multi-night arcs."""
from common import ROOT,load

FILE=ROOT/'focus.json'

def targets():
    return load(FILE,{})

PAIRS=set(targets())

def priority_bonus(k,links,meta):
    arcs=targets()
    scores=[]
    for e,by_name in links.items():
        for name,link in by_name.items():
            if name not in arcs:continue
            nights={int(o['mjd']) for o in arcs[name]['observations']}
            scores.append(3000+2000*int(int(meta[e][0]) not in nights)
                          +round(50*link.get('samples',0)/max(1,link.get('total',1))))
    return max(scores,default=0)
