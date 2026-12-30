"""Optional manual-review aid for Apple's command-line tools.
Lists floating binary operations and compound assignments. It cannot
tell whether those operations require directed rounding."""
import os,sys,subprocess as sp
from pathlib import Path
from ctypes import (Structure,CDLL,c_void_p,c_uint,c_int,c_char_p,byref,CFUNCTYPE)
os.environ['LC_ALL']='C'
lib=CDLL('/Library/Developer/CommandLineTools/usr/lib/libclang.dylib')
P=c_void_p
class Cur(Structure):_fields_=[("k",c_int),("x",c_int),("data",P*3)]
class Typ(Structure):_fields_=[("k",c_int),("data",P*2)]
class Loc(Structure):_fields_=[("p",P*2),("x",c_uint)]
class Ext(Structure):_fields_=[("p",P*2),("a",c_uint),("b",c_uint)]
class Str(Structure):_fields_=[("p",P),("flags",c_uint)]
def fn(name,r,*args):
    f=getattr(lib,'clang_'+name)
    f.restype=r
    f.argtypes=args
    return f
def text(z):
    out=readstr(z)
    out=out.decode() if out else ""
    free(z)
    return out
idx=fn("createIndex",P,c_int,c_int)(0,1)
parse=fn("parseTranslationUnit",P,P,c_char_p,P,c_int,P,c_uint,c_uint)
readstr=fn("getCString",c_char_p,Str)
free=fn("disposeString",None,Str)
ctype=fn("getCursorType",Typ,Cur)
loc=fn("getCursorLocation",Loc,Cur)
where=fn("getExpansionLocation",None,Loc,P,P,P,P)
system=fn("Location_isInSystemHeader",c_int,Loc)
file=fn("getFileName",Str,P)
spelling=fn("getCursorKindSpelling",Str,c_int)
extent=fn("getCursorExtent",Ext,Cur)
start=fn("getRangeStart",Loc,Ext)
end=fn("getRangeEnd",Loc,Ext)
visit=CFUNCTYPE(c_uint,Cur,Cur,P)
apply=fn("visitChildren",c_uint,Cur,visit,P)
close=fn("disposeTranslationUnit",None,P)
num=fn("getNumDiagnostics",c_uint,P)
diag=fn("getDiagnostic",P,P,c_uint)
severity=fn("getDiagnosticSeverity",c_int,P)
top=fn("getTranslationUnitCursor",Cur,P)
canonical=fn("getCanonicalType",Typ,Typ)
cache={}
values=set()
def position(x):
    a=P();b=c_uint();o=c_uint();where(x,byref(a),byref(b),None,byref(o))
    if not a.value:return None,0,0
    path=Path(text(file(a)))
    return str(path.resolve().relative_to(Path.cwd())),b.value,o.value
@visit
def check(c,p,_):
    if system(loc(c)):return 1
    if c.k in (114,115) and canonical(ctype(c)).k in (21,22,23):
        ex=extent(c);name,line,off=position(start(ex));last,_,stop=position(end(ex))
        if name and name==last:
            if name not in cache:cache[name]=Path(name).read_bytes()
            src=cache[name][off:stop].decode()
            values.add((name,line,src.replace('\n',' ')))
    return 2
args=['-std=c++20','-fno-fast-math','-ffp-contract=off','-I.','-Iscratch/gen','-Iscratch/sweepinc','-isysroot',sp.check_output(['xcrun','--show-sdk-path'],text=True).strip(),'-resource-dir',sp.check_output(['clang','-print-resource-dir'],text=True).strip(),'-isystem','/Library/Developer/CommandLineTools/usr/include/c++/v1']
aa=(c_char_p*len(args))(*(a.encode() for a in args))
for arg in sys.argv[1:] or 'activation.cpp domain.cpp order.cpp ratio.cpp plateau.cpp uniform.cpp finite.cpp bend_finite.cpp bend_uniform.cpp stability.cpp limit.cpp solver_box.cpp values.cpp'.split():
    unit=parse(idx,arg.encode(),aa,len(args),None,0,0)
    assert unit and not any(severity(diag(unit,i))>=3 for i in range(num(unit)))
    apply(top(unit),check,None)
    close(unit)
for a,b,c in sorted(values):
    print(f"{a}:{b} {c}")
