"""Simetrico: 50% dos ativos viram referencia, os outros 50% + inativos sao query.
Nenhum self-exclusion assimetrico. Se AUC_scaf volta a ~0.5+, o 0.235 era artefato.
"""
import json, sys, numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
sys.path.insert(0,"lab")
from chembl_cache import fetch_band

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

def auc(sc, lb):
    sc=np.asarray(sc,float); lb=np.asarray(lb)
    n1,n0=lb.sum(),(1-lb).sum()
    if n1==0 or n0==0: return float("nan")
    o=np.argsort(sc,kind="mergesort"); r=np.empty(len(sc))
    s=sc[o]; i=0
    while i<len(s):
        j=i
        while j+1<len(s) and s[j+1]==s[i]: j+=1
        r[i:j+1]=(i+j)/2.0+1; i=j+1
    rr=np.empty(len(sc)); rr[o]=r
    return (rr[lb==1].sum()-n1*(n1+1)/2)/(n1*n0)

def scaf_of(smis):
    out=[]
    for s in smis:
        m=Chem.MolFromSmiles(s)
        if m is None: out.append(None); continue
        sc=MurckoScaffold.GetScaffoldForMol(m)
        out.append(GEN.GetFingerprint(sc) if sc.GetNumAtoms() else None)
    return out

def maxT(fp, refs):
    if fp is None or not refs: return -1.0
    return float(np.max(DataStructs.BulkTanimotoSimilarity(fp, refs)))

rng=np.random.default_rng(7)
res=[]
print(f"{'alvo':9s} {'AUC_scaf_sim':>12s} {'AUC_mol_sim':>12s}")
for tid,name in [("CHEMBL251","A2A"),("CHEMBL209","A1"),("CHEMBL273","D2"),
                 ("CHEMBL1867","D3"),("CHEMBL233","Mu"),("CHEMBL204","Trombina"),
                 ("CHEMBL279","VEGFR2"),("CHEMBL203","EGFR"),("CHEMBL220","AChE"),
                 ("CHEMBL205","CA II"),("CHEMBL1914","Nav1.7")]:
    act=fetch_band(tid,hi=100,cap=1500,cut_name="act")
    ina=fetch_band(tid,lo=10000,cap=1500,cut_name="ina")
    if len(act)<60 or len(ina)<60: print(f"{name:9s} PULADO"); continue
    rng.shuffle(act)
    half=len(act)//2
    ref=act[:half]; qact=act[half:]
    # molecule axis symmetric
    mref=[GEN.GetFingerprint(m) for s in ref if (m:=Chem.MolFromSmiles(s))]
    ma=[GEN.GetFingerprint(m) for s in qact if (m:=Chem.MolFromSmiles(s))]
    mi=[GEN.GetFingerprint(m) for s in ina if (m:=Chem.MolFromSmiles(s))]
    sa=np.array([maxT(f,mref) for f in ma]); si=np.array([maxT(f,mref) for f in mi])
    a_mol=auc(np.r_[sa,si], np.r_[np.ones(len(sa)),np.zeros(len(si))])
    # scaffold axis symmetric
    sref=[x for x in scaf_of(ref) if x is not None]
    qa=[maxT(x,sref) for x in scaf_of(qact)]
    qi=[maxT(x,sref) for x in scaf_of(ina)]
    qa=np.array(qa); qi=np.array(qi)
    ok=np.r_[qa>-1,qi>-1]
    a_scaf=auc(np.r_[qa,qi][ok], np.r_[np.ones(len(qa)),np.zeros(len(qi))][ok])
    res.append((name,a_scaf,a_mol))
    print(f"{name:9s} {a_scaf:12.3f} {a_mol:12.3f}")

print(f"\nmediana AUC_scaf_sim = {np.median([r[1] for r in res]):.3f}")
print(f"mediana AUC_mol_sim  = {np.median([r[2] for r in res]):.3f}")
print(f"(antigo, com self-exclusion assimetrico: scaf 0.235 / mol 0.915)")
