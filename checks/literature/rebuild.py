"""Regenerate the two literature data files using version-pinned sources supplied by the reader."""
import csv, gzip, hashlib, json, math, re, sys
from collections import defaultdict
from itertools import product, permutations
from pathlib import Path
import numpy as np

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit("Usage: python3 rebuild.py source_directory empty_output_directory (do not use -O)")
src = Path(sys.argv[1])
out = Path(sys.argv[2])
if out.exists() and any(out.iterdir()): raise SystemExit("Output directory must be empty")
out.mkdir(parents=True, exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
for name, digest in {
'sc_3_3_2.txt': '6a87f182d334c89f8c7709a1d90cdea6ea38103bf1701ca2811e121042a749d3',
'sliwa.raw': '3fcc3cb51e848d3ab91cf75a58c6a66629aa72f133124cf36fea668973747357',
'wz.raw': 'ea47261c00f2de16ea2a21b80062767c21e17fb3f625a829e00d230f8c170e12',
'wbz.raw': '369685eac78ad9875ec949dc253daed69d98a2b6c68ae79b8d82ea582ab84e69',
'wbz2009.raw': '2e4fc8179bb35e4c0fe6afc7852205a18ef2854433d4a57a10e2476f3d9da5a7',
'chen.raw': 'a4e211024f5002e2e71bde7c2b8efe61f8581dec6aaa64990dfe37b9078fc092',
'dvp_sup.txt': '206bafc9bf09c1f1492500b5d580969243f50d8c0716881fb246160d5912cc8f',
}.items():
    assert sha(src/name) == digest, "Source differs from the specified version: " + name

def plain(name):
    return gzip.decompress((src/(name+'.raw')).read_bytes()).decode('latin1')

repfile = Path(__file__).resolve().parents[2] / "data" / "classical" / "reps.txt"
assert sha(repfile)=='d7bdfe9a390eb3516e010f3e2795b1e4c7cb5bfd24d7c7f74a441251af27e0fb'
reps={}
by_abs=defaultdict(list)
def akey(b,v): return (int(b),tuple(map(int,abs(v))))
for line in repfile.read_text().splitlines():
    i,b,size,*v=map(int,line.split()); v=np.array(v,dtype=int)
    assert len(v)==27 and math.gcd(b,*v)==1
    reps[i]=(b,v)
    by_abs[akey(b,v)].append(i)
assert sorted(reps)==list(range(1,1192))
p3=list(permutations(range(3)))
signs=np.array(list(product((1,-1),repeat=9))).reshape(-1,3,3)
def tensor_sign(s): return np.einsum('ni,nj,nk->nijk',s[:,0],s[:,1],s[:,2]).reshape(-1,27)
allverts=tensor_sign(signs)
vertices, sidx=np.unique(allverts,axis=0,return_index=True)
vs=signs[sidx]
assert len(vertices)==128
relab=[]; permidx=[]; ident=np.arange(27).reshape(3,3,3)
for ax in p3:
    for p in product(p3,repeat=3):
        relab.append((ax,p))
        permidx.append(ident.transpose(ax)[np.ix_(*p)].ravel())
permidx=np.array(permidx)

def match(b,v,omit=()):
    # new index (u,v,w) reads its old setting via perm arrays, after axes transposition.
    for j,w in enumerate(v[permidx]):
        for rid in by_abs[akey(b,w)]:
            if rid in omit: continue
            hits=np.flatnonzero(np.all(w*vertices==reps[rid][1],axis=1))
            if len(hits):
                ax,p=relab[j]
                return rid,dict(axes=list(ax),settings=[list(k) for k in p],output_signs=vs[hits[0]].tolist())
    return None,None

def exact_rank(matrix):
    # Row elimination with arbitrary-size integers and primitive row reductions.
    piv={}
    for row in matrix.tolist():
        for i in sorted(piv):
            if row[i]:
                a,b=piv[i][i],row[i]; row=[a*x-b*y for x,y in zip(row,piv[i])]
                g=math.gcd(*row)
                if g: row=[x//g for x in row]
        if any(row):
            idx=next(i for i,x in enumerate(row) if x); piv[idx]=row
    return len(piv)

rows=[]
def emit(family,label,line,b,v,extra=None):
    v=np.array(v,dtype=int).reshape(27); b=int(b)
    g=math.gcd(b,*v); n=v//g
    y=vertices@v; sat=vertices[y==b]
    rank=exact_rank(sat[1:]-sat[0]) if len(sat) else None
    rid,w=match(b//g,n)
    status='matched' if rid else 'invalid_local_bound' if max(y)>b else 'valid_nonfacet'
    assert (max(y)==b and rank==26)==bool(rid),(family,label,b,max(y),rank,rid)
    row=dict(family=family,label=label,source_line=line,source_bound=b,coeff_xyz=v.tolist(),gcd=g,
             local_max=int(max(y)),maximizing_signs=vs[np.argmax(y)].tolist(),saturated=len(sat),
             affine_rank_at_source_bound=rank,status=status,orbit=rid,source_to_rep=w)
    if extra: row.update(extra)
    rows.append(row); return row

# BGP. For p(0|x)=(1+A_x)/2, [2, 1+A0, 1+A1, 1+A2] / 2 once per party.
bgp=(src/'sc_3_3_2.txt').read_text().splitlines()
syms=set(map(int,next(t for t in bgp if t.startswith('symmetricFacets')).split(':')[1].split()))
T=np.eye(4,dtype=int); T[0]=[2,1,1,1]
q=np.concatenate((np.ones((512,3,1),int),(signs+1)//2),axis=2)
bgpi=0
for ln,line in enumerate(bgp,1):
    if line.startswith('('): section=line.rstrip(':')
    if not re.match(r'^[-0-9]',line): continue
    bgpi+=1; raw=np.array(line.split(),dtype=int).reshape(4,4,4).T  # x is fastest in file
    z=np.einsum('ia,jb,kc,abc->ijk',T,T,T,raw); v=z[1:,1:,1:].copy(); b=-int(z[0,0,0])
    z[1:,1:,1:]=0; z[0,0,0]=0; assert not np.any(z)
    probability_value=np.einsum('ijk,si,sj,sk->s',raw,q[:,0],q[:,1],q[:,2])
    assert np.array_equal(8*probability_value,allverts@v.ravel()-b)
    full=all(np.all(np.any(v!=0,axis=tuple(y for y in range(3) if y!=x))) for x in range(3))
    group=('sym_18' if full else 'sym_2_lower') if bgpi in syms else 'supp_13'
    emit('BGP',f'row{bgpi:02}',ln,b,v,dict(bgp_group=group,source_scenario=section))
assert bgpi==33 and len(syms)==20

# Polynomial scanner requires full consumption, rejecting partial/unknown tokens.
def polynomial(expr,form,pattern):
    t=re.sub(r'\s+','',expr); pos=0; vec=np.zeros((3,3,3),int)
    while pos<len(t):
        m=pattern.match(t,pos); assert m,(form,t[pos:]); pos=m.end()
        sg=(-1)**m[1].count('-'); coeff=sg*int(m[2] or 1)
        variables=m[3]
        if form=='E': pos3=tuple(map(int,variables))
        else:
            v=dict(re.findall(r'([abcABC])_([012])',variables.lower()))
            assert len(v)==len(variables)//3 and (form=='S' or len(v)==3)
            pos3=tuple(int(v.get(x,0)) for x in 'abc')
        vec[pos3]+=coeff
    return vec

wz=plain('wz')
rx=re.compile(r'^(H\d\d)\s*&[^$]*\$\|([^|]+)\|\\leq\s*(\d+)\s*\$',re.M)
for m in rx.finditer(wz):
    v=polynomial(m[2],'W',re.compile(r'([+-]*)(\d*)((?:[abc]_[012]){3})'))
    emit('WZ_print',m[1],1+wz[:m.start()].count('\n'),int(m[3]),v)
assert len([r for r in rows if r['family']=='WZ_print'])==34

# Reconstruct the 46 homogenizations independently using Sliwa's 64 deterministic strategies.
sliwa=plain('sliwa')
rx=re.compile(r'^\s*(\d+)\s*&\s*\\parbox\[t\]\{5in\}\{\\raggedright\s*\$0\s*\\leq\s*(\d+)([^$]+)\$',re.M)
local2=np.array(list(product((1,-1),repeat=6))).reshape(64,3,2)
ss=np.concatenate((np.ones((64,3,1),int),local2),axis=2)
for m in rx.finditer(sliwa):
    strv=re.sub(r'E\(([^)]+)\)',r'\1',m[3])
    v=polynomial(strv,'S',re.compile(r'([+-]?)(\d*)((?:[ABC]_[12]){1,3})'))
    v[0,0,0]=int(m[2]); vals=tensor_sign(ss)@v.ravel()
    M=int(vals.max()); assert min(vals)==0 and M%2==0
    v[0,0,0]-=M//2
    emit('WZ_from_Sliwa',f'H{int(m[1]):02}',1+sliwa[:m.start(1)].count('\n'),M//2,v)
assert len([r for r in rows if r['family']=='WZ_from_Sliwa'])==46

v=np.zeros(27,int); v[0]=1
emit('WBZ_coordinate','E000',135,1,v)
wbz=plain('wbz'); beg=wbz.index(r'\subsection{$2\times 2\times 2$ inequalities}')
end=wbz.index(r'\section{Conditions on state')
rx=re.compile(r'\\begin\{eqnarray\}(.+?)\\end\{eqnarray\}',re.S)
nums=[18,20,22,24,26,28,30,32,34]
for m in rx.finditer(wbz,beg,end):
    block=m[1].strip()
    if 'E_{' not in block or r'\label{ineq244}' in block: continue
    a,expr,tail=block.split('|'); assert r'\leq 1' in tail
    b=2 if r'\oh' in a else 4
    expr=expr.replace(r'\nonumber','').replace('\\','').replace('&','')
    v=polynomial(expr,'E',re.compile(r'([+-]?)(\d*)E_\{(\d{3})\}'))
    emit('WBZ_print',f'Eq{nums.pop(0)}',1+wbz[:m.start()].count('\n'),b,v)
assert not nums
# Eq.27 is the unambiguous factored sign expression; keep it distinct from literal Eq.28.
v=np.zeros((3,3,3),int)
v[0,1,:]=[0,1,-1]; v[0,2,:]=[0,1,-1]
v[1]=[[0,1,1],[1,1,0],[-1,0,1]]
v[2]=[[0,-1,-1],[1,0,1],[-1,1,0]]
emit('WBZ_factored','Eq27',282,4,v)
# Factored expression from a second paper, arXiv:0810.1169v1 Eq.18.
plain('wbz2009')
e0=np.array([1,0,0]); u=np.array([0,1,1]); d=np.array([0,1,-1])
def outer(a,b,c): return np.einsum('i,j,k->ijk',a,b,c)
num=2*(outer(e0,u,d)+outer(d,e0,u)+outer(u,d,e0))+outer(u,u,u)+outer(d,d,d)
assert (num%2==0).all() and np.array_equal(num//2,v)
emit('WBBZ_2009','Eq18',190,4,num//2)
# arXiv:0808.2287v2 Eq.5 uses one-based settings. Each term group is permutation invariant.
plain('chen'); cc=np.zeros((3,3,3),int)
for term,k in [('223',1),('112',-2),('122',1),('133',-1),('123',1),('111',2),('222',4),('333',-1)]:
    for ijk in set(permutations(int(i)-1 for i in term)): cc[ijk]=k
emit('CD_2009','Eq5',615,8,cc)
# DVP Eq.23 shifts one setting to another and changes sign upon crossing m.
dvpt=(src/'dvp_sup.txt').read_text()
for m in (2,3):
    k=re.search(rf'^GHZ3_{m}\n(\[[^\]]+\])\nL = (\d+)\n',dvpt,re.M)
    seed=json.loads(k[1]); dv=np.zeros((3,3,3),int)
    for t in product(range(m),repeat=3):
        cycles,residue=divmod(sum(t),m); dv[t]=(-1)**cycles*seed[residue]
    emit('DVP_sup',f'GHZ3_{m}',1+dvpt[:k.start()].count('\n'),int(k[2]),dv)
# Official normalization is retained for each record; only the primitive normal enters matching.
print({k:(sum(r['family']==k for r in rows),[(r['label'],r['local_max'],r['source_bound']) for r in rows if r['family']==k and not r['orbit']]) for k in sorted(set(r['family'] for r in rows))})
def jsonw(p,x): p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n')
jsonw(out/'witnesses.json',rows)
keys=('family','label','source_line','bgp_group','source_bound','local_max','saturated','affine_rank_at_source_bound','status','orbit')
with (out/'matches.csv').open('w',newline='') as f:
    cw=csv.DictWriter(f,keys,extrasaction='ignore'); cw.writeheader(); cw.writerows(rows)
r=rows[6]; n=np.array(r['coeff_xyz'])//r['gcd']; b=r['source_bound']//r['gcd']
assert match(b,n,omit={r['orbit']})==(None,None)
uv=np.zeros(27,int); uv[0]=uv[1]=1
y=vertices@uv; sat=vertices[y==2]; assert y.max()==2 and exact_rank(sat[1:]-sat[0])<26 and match(2,uv)==(None,None)
print("PASS: wrote matches.csv and witnesses.json with 128 records.")
