import sys
sys.path.insert(0,"lab")
from activity_by_tanimoto import auc
print("perfeito  AUC =", auc([0.9,0.8,0.2,0.1],[1,1,0,0]),  "(esperado 1.0)")
print("invertido AUC =", auc([0.1,0.2,0.8,0.9],[1,1,0,0]),  "(esperado 0.0)")
print("empate    AUC =", auc([0.5,0.5,0.5,0.5],[1,1,0,0]),  "(esperado 0.5)")
print("manual    AUC =", auc([0.9,0.4,0.6,0.1],[1,0,0,0]),  "(esperado 0.8333)")
print("manual2   AUC =", auc([0.1,0.9,0.0,0.2],[1,0,0,0]),  "(esperado 0.5)")
