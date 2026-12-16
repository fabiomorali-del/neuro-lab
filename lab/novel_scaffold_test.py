"""T5. O teste que falta: densidade sobrevive quando o scaffold e' NOVO?

T3 provou que maxT ordena analogos held-out. Mas a ferramenta afirma
"denso + substituicao NOVA". Se os ativos de query compartilham scaffold com a
referencia, T3 nao testou novidade nenhuma.

T5a: medir o overlap de scaffold entre query e referencia no desenho de T3.
T5b: restringir os ativos de query aos que tem scaffold AUSENTE da referencia
     (novidade de scaffold, nao de substituinte) e re-medir AUC.
T5c: o caso duro — novidade de scaffold E sem vizinho proximo (maxT baixo).
     Se densidade nao ordena nem ai, a ferramenta so' funciona dentro do
     espaco quimico ja' conhecido do alvo, e "novo" nao esta' demonstrado.
"""
import json, sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
sys.path.insert(0, "lab")
from chembl_cache import fetch_band
RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
TARGETS = [("CHEMBL251","A2A"),("CHEMBL209","A1"),("CHEMBL273","D2"),("CHEMBL1867","D3"),
           ("CHEMBL233","Mu"),("CHEMBL204","Trombina"),("CHEMBL279","VEGFR2"),
           ("CHEMBL203","EGFR"),("CHEMBL220","AChE"),("CHEMBL205","CA II"),
           ("CHEMBL1914","Nav1.7"),("CHEMBL224","5-HT2A"),("CHEMBL214","5-HT1A"),
           ("CHEMBL231","H1"),("CHEMBL210","Beta-2"),("CHEMBL216","M1")]

def auc(sc, lb):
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
        sc=MurckoScaffold.GetScaffoldForMol(m)
        out.append({"fp":GEN.GetFingerprint(m),"scaf":Chem.MolToSmiles(sc) if sc.GetNumAtoms() else ""})
    return out

def maxT(q,ref):
    return np.array([float(max(DataStructs.BulkTanimotoSimilarity(x,ref))) for x in q])

rng=np.random.default_rng(20261216)
rows=[]
for tid,name in TARGETS:
    act=load(fetch_band(tid,hi=100,cap=1500,cut_name="act"))
    ina=load(fetch_band(tid,lo=10000,cap=1500,cut_name="ina"))
    if len(act)<80 or len(ina)<80: continue
    idx=rng.permutation(len(act)); h=len(idx)//2
    refA=[act[k] for k in idx[:h]]; qA=[act[k] for k in idx[h:]]
    refscaf={a["scaf"] for a in refA if a["scaf"]}
    ref=[a["fp"] for a in refA]
    # T5a: overlap de scaffold
    n_ov=sum(1 for a in qA if a["scaf"] and a["scaf"] in refscaf)
    frac_ov=n_ov/max(len(qA),1)
    # T5b: so' query actives com scaffold AUSENTE
    nov=[a for a in qA if a["scaf"] and a["scaf"] not in refscaf]
    # inativos: casar n
    qi_sel=rng.choice(len(ina),size=min(max(len(nov),1)*2,len(ina)),replace=False)
    qi=[ina[k] for k in qi_sel]
    if len(nov)<25 or len(qi)<25:
        print(f"  {name:9s} PULADO (novos={len(nov)} ina={len(qi)})"); continue
    sa=maxT([a["fp"] for a in nov],ref); si=maxT([a["fp"] for a in qi],ref)
    lb=np.r_[np.ones(len(sa),int),np.zeros(len(si),int)]
    a_nov=auc(np.r_[sa,si],lb)
    # T5c: dos novos, quao longe estao
    print(f"  {name:9s} overlap_scaf={frac_ov:.2f}  n_novos={len(nov):4d}  "
          f"AUC(novos vs ina)={a_nov:.3f}  maxT_med_novos={np.median(sa):.3f}")
    rows.append({"name":name,"frac_overlap":float(frac_ov),"n_nov":int(len(nov)),
                 "auc_novel":float(a_nov),"mt_nov":float(np.median(sa))})

if rows:
    print(f"\n  alvos: {len(rows)}")
    print(f"  overlap de scaffold query/ref (mediana): {np.median([r['frac_overlap'] for r in rows]):.3f}")
    print(f"  AUC com scaffold NOVO (mediana): {np.median([r['auc_novel'] for r in rows]):.3f}")
    print(f"  maxT mediano dos ativos de scaffold novo: {np.median([r['mt_nov'] for r in rows]):.3f}")
    med=np.median([r["auc_novel"] for r in rows])
    if med>=0.80:
        v="NOVO SOBREVIVE: mesmo com scaffold ausente da referencia, densidade ordena. 'Denso + novo' esta' demonstrado."
    elif med>=0.65:
        v="NOVO DEGRADA MAS ORDENA: AUC cai mas fica acima de 0,65. Funciona, com perda."
    else:
        v="NOVO COLAPSA: densidade so' ordena dentro do espaco ja' visto. 'Novo + denso' NAO esta' demonstrado."
    print(f"  VEREDITO T5: {v}")
    json.dump({"rows":rows,"median_auc_novel":float(med),
               "median_overlap":float(np.median([r['frac_overlap'] for r in rows])),
               "verdict":v}, open("results/novel_scaffold_test.json","w"), indent=1)
    print("\n-> results/novel_scaffold_test.json")
