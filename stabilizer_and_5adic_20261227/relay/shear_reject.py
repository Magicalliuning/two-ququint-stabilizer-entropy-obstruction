#!/usr/bin/env python3
"""Supplement to the full shear_negative.py replay. Parser tests only.
The main computation rebuilt every row and checked the JSON before the
original shared six-column mutation hit a wrong index in the four-column
summary. This supplement exercises the dedicated mutations on those bytes.
For a fresh independent computation run shear_negative.py --tamper.
"""
import argparse
from hashlib import sha256
import json
from shear_negative import ROOT,verify,check,tamper

if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--transpose",action="store_true")
    flag=cli.parse_args().transpose
    f=ROOT/("shear_negative_transpose.json" if flag else "shear_negative.json")
    raw=f.read_bytes()
    c=json.loads(raw)
    verify(raw.decode("utf-8"),c)
    check(raw==(json.dumps(c,separators=(",",":"))+"\n").encode(),"canonical bytes")
    check(len(c["rows"])==29546 and sum(m for p,m,n,t in c["rows"])==590500,"diagonal mass")
    check(c["type"]==("transpose" if flag else "ordinary"),"mode")
    check(c["total"]==[sum(r[2][j] for r in c["rows"]) for j in range(4)],"four columns")
    check(all(len(r[2])==4 and r[2][-1]==len(r[3]) for r in c["rows"]),"emitted hits")
    print("parser supplement",f.name,sha256(raw).hexdigest())
    print("total",c["total"],flush=True)
    tamper(c)
    check(raw==f.read_bytes(),"input unchanged")
    print("VERIFIED 16 dedicated parser and field mutations")
