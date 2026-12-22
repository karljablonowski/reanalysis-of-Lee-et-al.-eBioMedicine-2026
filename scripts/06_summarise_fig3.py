"""Summarise Fig 3 hits under each model / FDR scope; restrict to outcome x timepoint cells in S9."""
import pandas as pd, numpy as np
r = pd.read_csv('results/fig3_glm_all_terms.csv'); g = r[r.Term=='GBM_feature'].copy()
cmp = pd.read_csv('results/fig3_reproduction_vs_S9.csv')
cells = cmp[['Outcome','GBM_timepoint']].drop_duplicates()
pub_hits = cmp[cmp.FDR < 0.10]
print('Published S9 hits (FDR<0.10, as reported):', len(pub_hits))
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n+1))[::-1])[::-1]; return np.minimum(q, 1)
cmp['FDR_pub_gbmonly'] = cmp.groupby(['Outcome','GBM_timepoint'])['P-value'].transform(bh)
print('Published S9 p-values, BH over GBMs only within each cell:', (cmp.FDR_pub_gbmonly < 0.10).sum())
rows = []
for scope, gg in [('S9 cells (36 outcome x timepoint)', g.merge(cells)), ('All cells (74)', g)]:
    for mdl in ['published','plus_SD','plus_race','plus_SD_race','plus_SD_race_log']:
        x = gg[gg.Model==mdl]
        rows.append(dict(scope=scope, model=mdl, tests=len(x), nominal_p05=(x.P<0.05).sum(),
            FDR10_pooled=(x.FDR_pooled<0.10).sum(), FDR10_gbm_within_cell=(x.FDR_gbm<0.10).sum(),
            FDR10_gbm_all_cells=(bh(x.P)<0.10).sum(), expected_false_pos_p05=round(0.05*len(x),1)))
t = pd.DataFrame(rows); print(t.to_string(index=False)); t.to_csv('results/fig3_hit_counts.csv', index=False)
# per-hit detail: reproduced published-pooled hits and what happens after SD adjustment
w = g.pivot_table(index=['Outcome','GBM_timepoint','Feature'], columns='Model', values=['Estimate','P','FDR_pooled','FDR_gbm']).reset_index()
w.columns = ['_'.join([c for c in col if c]) for col in w.columns]
hits = w[(w.FDR_pooled_published < 0.10) | (w.FDR_gbm_published < 0.10)].copy()
hits['pct_change_est_SD'] = 100*(hits.Estimate_plus_SD - hits.Estimate_published)/hits.Estimate_published.abs()
hits = hits.sort_values('P_published')
hits.to_csv('results/fig3_hits_detail.csv', index=False)
print(hits[['Outcome','GBM_timepoint','Feature','P_published','FDR_pooled_published','FDR_gbm_published','P_plus_SD','FDR_gbm_plus_SD','FDR_gbm_plus_SD_race','FDR_gbm_plus_SD_race_log','pct_change_est_SD']].round(4).to_string(index=False))
print('median % change in GBM estimate after SD adj (hits):', hits.pct_change_est_SD.median().round(1))
