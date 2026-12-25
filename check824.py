#!/usr/bin/env python3
"""Checker + negative controls for Erdos #824 package.
Parses census_1e7.log and verification_1e7.log, compares against the
July 2026 Erdős Problem a Day report table (x<=10^6) and the
2026-12-01 squarefree claim h'(10^6), h'(10^7); then runs negative
controls: tampered values must be rejected."""
import sys

KNOWN = {  # x: (h, E, h_sf, E_sf_le) from report 824 (2026-07-27), x<=1e6
 10:(0,0,0,0), 100:(37,56,26,35), 1000:(716,1562,448,791),
 10000:(15073,38383,8571,16897), 100000:(312096,861450,168079,345009),
 1000000:(6437809,18633435,3292499,6897233)}
CLAIM_H = 132135378

def parse_census(text):
    rows={}
    for line in text.splitlines():
        p=line.split()
        if len(p)==6 and p[0].isdigit():
            rows[int(p[0])]=tuple(int(v) for v in p[1:5])
    return rows

def validate(rows):
    for x,v in KNOWN.items():
        if rows.get(x)!=v: return False, f"known-table mismatch at x={x}: {rows.get(x)} != {v}"
    if rows.get(10000000,(None,))[0]!=CLAIM_H:
        return False, "h(10^7) mismatch"
    # E_sf_le(10^7) must equal the 2026-12-01 claimed h'(10^7)
    if rows[10000000][3]!=136180661: return False, "h'(10^7) mismatch"
    # monotonicity and h<=E, h_sf<=h sanity
    xs=sorted(rows)
    for a,b in zip(xs,xs[1:]):
        if rows[b][0]<rows[a][0]: return False,"h not monotone"
    for x,(h,E,hsf,Esf) in rows.items():
        if not (hsf<=h<=E and hsf<=Esf<=E): return False,f"ordering fail x={x}"
    return True,"ok"

def main():
    census=open("census_1e7.log").read()
    rows=parse_census(census)
    ok,msg=validate(rows)
    print("census log:",ok,msg)
    if not ok: sys.exit(1)
    ver=open("verification_1e7.log").read()
    assert "h=132135378" in ver and "E_sf_le=136180661" in ver, "verifier log mismatch"
    print("verifier log: ok")
    # negative controls
    for desc,mut in [
        ("tampered h(10^7)", lambda r: r.__setitem__(10000000,(CLAIM_H+1,)+r[10000000][1:])),
        ("tampered known h(10^6)", lambda r: r.__setitem__(1000000,(6437810,)+r[1000000][1:])),
        ("endpoint confusion E_sf_le", lambda r: r.__setitem__(10000000,r[10000000][:3]+(136180662,))),
        ("h>E ordering", lambda r: r.__setitem__(10000000,(999999999,)+r[10000000][1:])),
    ]:
        r=dict(rows); mut(r); ok2,_=validate(r)
        print(f"negative control [{desc}]: rejected={not ok2}")
        assert not ok2, desc
    # direct-definition spot check at x=100 by brute force
    def sigma(n): return sum(d for d in range(1,n+1) if n%d==0)
    import math
    h=sum(1 for a in range(1,100) for b in range(a+1,100)
          if sigma(a)==sigma(b) and math.gcd(a,b)==1)
    assert h==37, h
    print("brute-force h(100)=37 ok")
    print("ALL CHECKS PASS")
if __name__=="__main__": main()
