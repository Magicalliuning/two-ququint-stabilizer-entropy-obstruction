#!/usr/bin/env python3
"""The extra two-block drop for general denominators in residue field F3."""
from pathlib import Path
import json
import argparse
from local3 import check,field_checks
from pole3 import verify
from descent3 import (DIRECTIONS,ACT,ALL,terms,sign_classes,extensions,
                      diagonals,normalize,reason)

ROOT=Path(__file__).resolve().parent


def lines(d):
    blocks={tuple(sorted([i]+[ACT[u][i] for u in d])) for i in ALL}
    check(len(blocks)==5 and len(set().union(*blocks))==25,"parallel lines")
    return [set(t) for t in sorted(blocks)]


BLOCKS=[lines(d) for d in DIRECTIONS]


def good(A,B,H):
    # Such a direction has no leading terms internally, and at least
    # two blocks are either full on one side or empty on both.
    for d,L in enumerate(DIRECTIONS):
        if not L.isdisjoint(H):
            continue
        count=sum(t.isdisjoint(A+B) or t.issubset(A) or t.issubset(B) for t in BLOCKS[d])
        if count>=2:
            return d
    return None


def compute():
    field_checks()
    opts,_=diagonals()
    records=[]
    total=[0]*5
    excluded=[0]*4
    for T,n in sign_classes():
        rec=[0]*5
        note=[]
        for A,B in extensions(T):
            rec[0]+=1
            H=terms(A,B)
            if not any(k.isdisjoint(H) for k in DIRECTIONS):
                # Excluded by the first descent theorem.
                rec[1]+=1
                continue
            if good(A,B,H) is not None:
                rec[2]+=1
                continue
            singles=sum(len(L)==1 for L in H.values())
            if singles>2:
                rec[3]+=1
                continue
            check(singles>0,"missing anchor")
            rec[4]+=1
            a,b=normalize(A,B,H)
            unique=sorted((u,L[0]) for u,L in terms(a,b).items() if len(L)==1)
            codes=[reason(a,b,unique,p) for p in opts]
            check(0 not in codes,"unresolved anchor")
            for q in codes:
                excluded[q]+=1
            note.append([list(a),list(b),"".join(map(str,codes))])
        check(rec[0]==sum(rec[1:]),"partition")
        records.append(dict(allow=list(T),size=n,counts=rec,exceptions=note))
        total=[a+b for a,b in zip(total,rec)]
    check(total[0]==91138 and total[4]==21,"coverage")
    check(sum(excluded)==total[4]*len(opts),"diagonal mass")
    return dict(counts=total,rejection=excluded,flags=records)


def controls(result):
    raw=json.dumps(result)
    for mode in ("flag","point","diagonal","counts","duplicate","float","bool","nan"):
        q=json.loads(raw)
        if mode=="duplicate":
            bad='{"flags": [],'+raw[1:]
        elif mode in ("float","bool","nan"):
            s=dict(float="0.0",bool="false",nan="NaN")[mode]
            bad=raw.replace('"rejection": [0,','"rejection": ['+s+',',1)
        else:
            if mode=="flag":
                q["flags"].pop()
            elif mode=="point":
                next(v["exceptions"] for v in q["flags"] if v["exceptions"])[0][0].pop()
            elif mode=="diagonal":
                next(v["exceptions"] for v in q["flags"] if v["exceptions"])[0][2]="0"*40
            else:
                q["counts"][1]+=1
            bad=json.dumps(q)
        check(raw!=bad,"bad test setup")
        try:
            verify(bad,result)
        except ValueError as err:
            print("REJECT",mode,err)
        else:
            raise RuntimeError(mode)
    check(good((0,),(1,),terms((0,),(1,))) is not None,"two empty rows")
    check(good((0,),(1,),dict.fromkeys(range(1,25))) is None,"no possible direction")
    print("CONTROL separated and fully occupied shift families distinguished")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--generate",action="store_true")
    cli.add_argument("--tamper",action="store_true")
    args=cli.parse_args()
    dst=ROOT/"pole3_second.json"
    result=compute()
    if args.generate:
        dst.write_text(json.dumps(result,indent=2)+"\n")
    verify(dst.read_text(),result)
    print("counts",result["counts"],"rejections",result["rejection"])
    if args.tamper:
        controls(result)
    print("VERIFIED two extra drops in the five blocks")
