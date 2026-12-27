#!/usr/bin/env python3
"""Bind both inputs of the twelve-case supplement to their audited bytes.

The two large JSON files have their own full reconstruction verifier.
The supplement uses them to locate rows, so it additionally checks
strict syntax and the exact file identifiers before replaying them.
"""
import argparse
from hashlib import sha256
import json
from cycle_finalists import ROOT,load_strict_json,recover,tamper,field_checks,verify,check

INPUTS=(
    ("cycle_reflection.json","0b68e214155676ab63ad2417de10db5a03b4316a76f38a29db91afb741c063f7","ordinary"),
    ("cycle_reflection_transpose.json","237bd3b2cc5e4948fc484d48a9eed63d9c217ef77b07b21d90c7fdd310a063d5","transpose"),
)


def checked(raw,digest,mode):
    check(sha256(raw).hexdigest()==digest,"upstream byte mismatch")
    q=load_strict_json(raw.decode("utf-8"))
    check(q["type"]==mode and len(q["rows"])==50100,"upstream mode or count")
    check(sum(n for p,n,t,f in q["rows"])==1000000,"upstream weight")
    return q


def negative_controls(raw,digest,mode):
    tests=[("duplicate",b'{"type":"FAKE","type":"ordinary"}'),
           ("nested-duplicate",b'{"rows":[{"a":0,"a":1}]}'),
           ("nan",b'{"unused":NaN}'),("infinity",b'{"unused":Infinity}'),
           ("negative-infinity",b'{"unused":-Infinity}'),("decimal",b'{"x":0.0}'),
           ("exponent",b'{"x":2e1}'),("boolean",b'{"x":[[true]]}'),
           ("nested-false",b'{"x":[{"unused":false}]}')]
    for key,value in tests:
        try:
            load_strict_json(value.decode("utf-8"))
        except ValueError:
            print("REJECT syntax",mode,key)
        else:
            raise RuntimeError(key)
    for key,bad in (("duplicate",b'{"type":"FAKE",'+raw[1:]),
                    ("nan",b'{"unused":NaN,'+raw[1:]),
                    ("metadata",b'{"unused":1,'+raw[1:]),
                    ("unknown-null",b'{"unused":null,'+raw[1:]),
                    ("unused-record",raw.replace(b'"angles":[58320',b'"angles":[58321',1)),
                    ("whitespace",b" "+raw)):
        check(raw!=bad,"setup")
        try:
            checked(bad,digest,mode)
        except ValueError:
            print("REJECT file",mode,key)
        else:
            raise RuntimeError(key)


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--tamper",action="store_true")
    a=cli.parse_args()
    field_checks()
    out=dict(count=12)
    for name,digest,mode in INPUTS:
        raw=(ROOT/name).read_bytes()
        table=checked(raw,digest,mode)
        print("INPUT",mode,digest,table["total"][6])
        if a.tamper:
            negative_controls(raw,digest,mode)
        del table
        out[mode]=recover(mode=="transpose")
        check((ROOT/name).read_bytes()==raw,"upstream changed during run")
    verify((ROOT/"cycle_finalists.json").read_text(),out)
    if a.tamper:
        tamper(out)
    print("VERIFIED strict source parsing, bound inputs, 12 direct extension-field lifts")
