"""List GBM-outcome associations that survive SD + race adjustment (raw CPM and log1p CPM)."""
import pandas as pd, numpy as np
r = pd.read_csv('results/fig3_glm_all_terms.csv'); g = r[r.Term == 'GBM_feature']
s9 = pd.read_csv('data/published_S9.csv'); names = dict(zip(s9.Feature, s9.Name))
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n+1))[::-1])[::-1]; return np.minimum(q, 1)
w = g.pivot_table(index=['Outcome','GBM_timepoint','Feature'], columns='Model', values=['Estimate','P','FDR_gbm']).reset_index()
w.columns = ['_'.join([c for c in col if c]) for col in w.columns]
for m in ['published','plus_SD_race','plus_SD_race_log']: w['FDRall_'+m] = bh(w['P_'+m])   # BH across all 3,037 tests
rob = w[(w.FDR_gbm_plus_SD_race < 0.10) | (w.FDR_gbm_plus_SD_race_log < 0.10)].copy()
rob['Name'] = rob.Feature.map(names)
rob['robust_both'] = (rob.FDR_gbm_plus_SD_race < 0.10) & (rob.FDR_gbm_plus_SD_race_log < 0.10)
cols = ['Outcome','GBM_timepoint','Feature','Name','Estimate_published','P_published','FDR_gbm_published','Estimate_plus_SD_race',
        'FDR_gbm_plus_SD_race','Estimate_plus_SD_race_log','FDR_gbm_plus_SD_race_log','FDRall_plus_SD_race','FDRall_plus_SD_race_log','robust_both']
rob[cols].sort_values('P_published').to_csv('results/fig3_adjusted_hits.csv', index=False)
print(rob[rob.robust_both][['Outcome','GBM_timepoint','Feature','Name','FDR_gbm_plus_SD_race','FDR_gbm_plus_SD_race_log']].round(4).to_string(index=False))
