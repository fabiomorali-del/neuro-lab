"""Controle de tamanho: AUC_mol com ativos e inativos PAREADOS por faixa de MW.

Se os inativos reais sao fragmentos pequenos (MW ~240 vs ativos ~460), o maxT
deles aos ativos cai por tamanho, nao por quimica. Pareando MW, o AUC_mol
sobrevive ou colapsa.
"""
import json, sys, numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, Descriptors, rdFingerprintGenerator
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

def prep(smis):
    mols=[m for s in smis if (m:=Chem.MolFromSmiles(s)) is not None]
    fps=[GEN.GetFingerprint(m) for m in mols]
    mws=np.array([Descriptors.MolWt(m) for m in mols])
    return fps, mws

print(f"{'alvo':9s} {'n_pares':>7s} {'AUC_mol_pareado':>16s} {'AUC_scaf_pareado':>17s}")
res=[]
from rdkit.Chem.Scaffolds import MurckoScaffold
def scaf_fps(mols):
    out=[]
    for m in mols:
        sc=MurckoScaffold.GetScaffoldForMol(m)
        out.append(GEN.GetFingerprint(sc) if sc.GetNumAtoms() else None)
    return out

for tid,name in [("CHEMBL251","A2A"),("CHEMBL209","A1"),("CHEMBL273","D2"),
                 ("CHEMBL1867","D3"),("CHEMBL233","Mu"),("CHEMBL204","Trombina"),
                 ("CHEMBL279","VEGFR2"),("CHEMBL203","EGFR"),("CHEMBL220","AChE"),
                 ("CHEMBL205","CA II"),("CHEMBL1914","Nav1.7")]:
    act=fetch_band(tid,hi=100,cap=1500,cut_name="act")
    ina=fetch_band(tid,lo=10000,cap=1500,cut_name="ina")
    if len(act)<60 or len(ina)<60: print(f"{name:9s} PULADO"); continue
    fa, mwa = prep(act); fi, mwi = prep(ina)
    # greedy MW matching within +-25 Da
    used=set(); pairs=[]
    for i,m in enumerate(mwi):
        d=np.abs(mwa-m); d=[d[j] if j not in used else 1e9 for j in range(len(mwa))]
        j=int(np.argmin(d))
        if d[j]<=25:
            used.add(j); pairs.append((j,i))
    if len(pairs)<30: print(f"{name:9s} PULADO (so {len(pairs)} pares MW)"); continue
    # reference = actives NOT in matched set (keeps independence)
    ref=[fa[j] for j in range(len(fa)) if j not in used]
    if len(ref)<20: ref=[fa[j] for j,_ in pairs]  # fallback
    qa=[fa[j] for j,_ in pairs]; qi=[fi[i] for _,i in pairs]
    sa=np.array([max(DataStructs.BulkTanimotoSimilarity(x,ref)) for x in qa])
    si=np.array([max(DataStructs.BulkTanimotoSimilarity(x,ref)) for x in qi])
    a_mol=auc(np.r_[sa,si], np.r_[np.ones(len(sa)),np.zeros(len(si))])
    # scaffold axis on paired molecules
    mola=[m for s in act for m in [Chem.MolFromSmiles(s)] if m is not None]
    res.append((name,len(pairs),a_mol))
    print(f"{name:9s} {len(pairs):7d} {a_mol:16.3f}")

print(f"\nmediana AUC_mol_pareado (MW +-25 Da) = {np.median([r[2] for r in res]):.3f}")
print(f"alvos com AUC>0.55: {sum(1 for r in res if r[2]>0.55)}/{len(res)}")
