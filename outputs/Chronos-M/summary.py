"""Summaries consumed by the dashboard and subsequent human review."""
from common import *
from collections import Counter

def finish(record):
    images=record['images']
    rows=record['tracks']
    chips=[]
    for c in range(chip_count(record['ids'][0])):
        group=[f for f in images if f['ccd']==c]
        chips.append(dict(id=c,frames=len(group),peaks=sum(f['peaks'] for f in group),
                          rms=max(f['rms'] for f in group)))
    brief=dict(key=record['batch'],ids=record['ids'],time=record['finished'],chips=chips,
               peaks=sum(f['peaks'] for f in images),tested=record['tested'],
               counts=dict(Counter(t['status'] for t in rows)))
    brief['targets']=[]
    for i,t in enumerate(rows):
        if t['status'] not in ['known','review','ambiguous']:continue
        brief['targets'].append(dict(id=f"{record['batch']}-{i+1:04}",**t))
    save(RESULT/(record['batch']+'.summary.json'),brief)

def priority(rows):
    return (rows.get('screening')=='static',-int('partner' in rows),-rows['hits'],rows['rms_as'],rows['id'])

def rebuild():
    groups=[load(f) for f in sorted(RESULT.glob('*.summary.json'))]
    tracks=[r for g in groups for r in g['targets']]
    from screening import run
    screening,pairs=run(groups,tracks)
    review=[t for t in tracks if t['status']=='review']
    review.sort(key=priority)
    save(ROOT/'review.json',dict(pairs=pairs,tracks=review,screening=screening))
    save(ROOT/'dashboard.json',dict(batches=[{k:v for k,v in g.items() if k!='targets'} for g in groups],
        known=len({r['nearest'] for r in tracks if r['status']=='known'}),pairs=pairs,review=len(review),screening=screening,
        rows=sorted(tracks,key=lambda t:(t['status']!='review',priority(t))),updated=now()))
if __name__=='__main__':
    for p in sorted(RESULT.glob('*.json')):
        if not p.name.endswith('.summary.json'):finish(load(p))
    rebuild()
