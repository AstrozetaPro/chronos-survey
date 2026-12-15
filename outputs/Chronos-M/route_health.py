"""Per-run download host health. A target-specific failure is not a host outage."""
from collections import defaultdict
from common import WORK,RESULT,path_for,save,physical,source
import transport,preflight

REPORT=WORK/'route-health.json'

class Round:
    def __init__(self,normal,priority,note,reset=True):
        self.levels=sorted({normal,priority})
        self.note=note
        self.bad=defaultdict(set)
        self.down={}
        self.bench={}
        self.deferred=set()
        self.dirty=False
        if reset:self.publish()

    def publish(self):
        lines=list(self.down.values())
        for r in self.bench.values():
            if r['status'] not in ('slow','offline','priority'):continue
            lines.append(dict(domain=r['name']+' · '+r['host'],scope='普通任务' if r['status']=='priority' else '全部网络任务',
                              reason='启动测速未达门槛' if r['speed'] else '启动测速未取得有效图像'))
        save(REPORT,dict(lines=lines,deferred=sorted(self.deferred)))

    def speed(self,e,domain):
        return self.bench.get(preflight.key(e,domain),{}).get('speed',0)

    def eligible(self,e,domain,minimum):
        if not minimum:return True
        if not self.bench:return self.allows(domain,minimum)
        group=preflight.key(e,domain)
        row=self.bench.get(group)
        return self.allows(group,minimum) and (not row or row['status']=='retry' or row['speed']>=minimum*transport.M)

    def allows(self,domain,minimum):
        return not minimum or domain not in self.down or minimum<self.down[domain]['minimum']

    def failed(self,domain,e,minimum,why):
        # One exposure can be retried, use multiple threads or several variants on one host.
        # None of these is independent evidence. A failed high-value gate also fails normal.
        if not minimum:return
        if self.bench:domain=preflight.key(e,domain)
        for gate in self.levels:
            if why=='slow' and gate<minimum:continue
            self.bad[domain,gate].add(physical(e))
            if len(self.bad[domain,gate])<2 or not self.allows(domain,gate):continue
            scope='全部网络任务' if gate==self.levels[0] else '普通任务'
            reason='连续两幅曝光未达速度门槛或连接失败'
            self.down[domain]=dict(domain=domain,minimum=gate,scope=scope,reason=reason)
            self.dirty=True
            self.note(f'{domain} · {reason}，本轮跳过该线路的{scope}')

    def success(self,domain,minimum,e=None):
        if self.bench and e is not None:domain=preflight.key(e,domain)
        # A complete, validated transfer at the relaxed threshold says nothing
        # about the higher threshold. A small probe alone cannot reset a streak.
        for gate in self.levels:
            if minimum>=gate:self.bad.pop((domain,gate),None)

    def blocked(self,key,ids,minimum):
        if not (self.down or self.bench) or not minimum:return False
        if (WORK/(key+'.pending.json')).exists() or (RESULT/(key+'.json')).exists():return False
        for e in ids:
            if all(not self.eligible(e,transport.host(url),minimum) for url in transport.routes(e)):
                if not path_for(e).exists():return True
        return False

    def partition(self,todo,threshold):
        # Called only after a new host block or a refreshed queue.
        keep,skipped=[],[]
        for item in todo:
            _,key,ids,_=item
            if self.blocked(key,ids,threshold(key)):
                skipped.append(item)
                self.deferred.add(key)
            else:
                self.deferred.discard(key)
                keep.append(item)
        self.dirty=False
        if skipped:
            counts=defaultdict(int)
            for _,k,_,_ in skipped:counts[source(k)]+=1
            self.note('本轮批量暂缓 '+str(len(skipped))+' 组 · '+'、'.join(f'{s} {n} 组' for s,n in counts.items())+'，下次启动重新测速')
        self.publish()
        return keep,skipped
