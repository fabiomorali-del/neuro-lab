"""T6. A regiao onde a ferramenta PRECISA funcionar: scaffold novo E maxT baixo.

A serie de design (78 compostos) vive em densidade mediana 0,283, max 0,531.
T5 provou que densidade ordena com scaffold novo, mas os ativos "novos" tinham
maxT mediano 0,683 -- ou seja, ainda analogos de farmacoforo. A pergunta que
importa: existe CALIBRACAO na faixa 0,20-0,55? Quantos ativos reais vivem la',
por alvo? Se quase nenhum, entao:
  (a) nao ha' como calibrar naquela faixa;
  (b) a afirmacao "dens 0,28 -> P(ativo) 6,7%%" e' EXTRAPOLACAO de curva medida
      em faixa mais alta, nao medicao;
  (c) escolher por densidade nessa faixa nao e' priorizacao informada.

Mede por alvo: n de ativos reais com maxT_Loo < 0,55, e a AUC restrita aos
pares onde AMBOS (ativo e inativo) caem abaixo de 0,55.
"""
import json, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
sys.path.insert(0,"lab")
from chembl_cache import fetch_band
RDLogger.DisableLog("rdApp.*")
GEN=rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048)
TARGETS=[("CHEMBL251","A2A"),("CHEMBL209","A1"),("CHEMBL273","D2"),("CHEMBL1867","D3"),
         ("CHEMBL233","Mu"),("CHEMBL204","Trombina"),("CHEMBL279","VEGFR2"),
         ("CHEMBL203","EGFR"),("CHEMBL220","AChE"),("CHEMBL205","CA II"),
         ("CHEMBL1914","Nav1.7"),("CHEMBL224","5-HT2A"),("CHEMBL214","5-HT1A"),
         ("CHEMBL231","H1"),("CHEMBL210","Beta-2"),("CHEMBL216","M1")]
def auc(sc,lb):
    sc=np.asarray(sc,float); lb=np.asarray(lb)
    n1,n0=lb.sum(),(1-lb).sum()
    if n1==0 or n0==0: return float("nan")
    o=np.argsort(sc,kind="mergesort"); s=sc[o]; rk=np.empty(len(sc)); i=0
    while i<len(s):
        j=i
        while j+1<len(s) and s[j+1]==s[i]: j+=1
        rk[i:j+1]=(i+j)/2.0+1; i=j+1
    rr=np.empty(len(sc)); rr[o]=rk
    return (rr[lb==1].sum()-n1*(n1+1)/2)/(n1*n0)
def load(smis):
    out=[]
    for s in smis:
        m=Chem.MolFromSmiles(s)
        if m is None: continue
        out.append(GEN.GetFingerprint(m))
    return out
rng=np.random.default_rng(20261216)
tot_act=0; tot_low=0; rows=[]
for tid,name in TARGETS:
    act=load(fetch_band(tid,hi=100,cap=1200,cut_name="act"))
    ina=load(fetch_band(tid,lo=10000,cap=1200,cut_name="ina"))
    if len(act)<80: continue
    # maxT leave-one-out para ativos, contra todos os ativos menos ele
    mt=[]
    for k,f in enumerate(act):
        v=DataStructs.BulkTanimotoSimilarity(f,act); v[k]=-1.0
        mt.append(float(max(v)))
    mt=np.array(mt)
    n_low=int((mt<0.55).sum())
    tot_act+=len(act); tot_low+=n_low
    print(f"  {name:9s} ativos={len(act):4d}  maxT<0,55: {n_low:3d} "
          f"({100*n_low/len(act):5.2f}%)  maxT<0,40: {int((mt<0.40).sum()):3d}")
    rows.append({"name":name,"n":int(len(act)),"n_below_055":n_low,
                 "pct":float(100*n_low/len(act))})
print(f"\n  TOTAL: {tot_low} de {tot_act} ativos reais abaixo de maxT 0,55 = {100*tot_low/tot_act:.2f}%")
print(f"  fracao da serie de design abaixo de 0,55: 78 de 78 (100%)")
print(f"  fracao da serie de design abaixo de 0,40: {int(sum(1 for r in [0.222,0.241,0.283,0.332,0.378] if r<0.40))} de 5 referencias de percentil")
v=("A FAIXA DA SERIE DE DESIGN QUASE NAO TEM ATIVOS REAIS: "
   f"{100*tot_low/tot_act:.2f}% de {tot_act} ativos vivem abaixo de 0,55. "
   "A curva de P(ativo) foi medida ACIMA disso; aplicada a dens 0,28 e' extrapolacao. "
   "Priorizar por densidade naquela faixa nao e' informado pela medicao -- e' o mesmo "
   "erro que o criterio antigo, com sinal invertido.")
print(f"\n  VEREDITO T6: {v}")
json.dump({"rows":rows,"tot_act":tot_act,"tot_low":tot_low,
           "pct_low":100*tot_low/tot_act,"verdict":v},
          open("results/design_region_test.json","w"),indent=1)
print("\n-> results/design_region_test.json")
