"""Compare reproduced Fig 3 GLMs with published S9; summarise effect of SD/race adjustment and FDR scope."""
import pandas as pd, numpy as np, re, sys
r = pd.read_csv('results/fig3_glm_all_terms.csv')
g = r[r.Term == 'GBM_feature'].copy()
s9 = pd.read_csv('data/published_S9.csv')
dom = {'cognitve':'cog','cognitive':'cog','language':'lang','motor':'mot'}
def map_out(o):
    m = re.match(r'Bayley-III (\w+) scores \((\d+) MOL\)', o)
    if m: return f"Bayley_{dom[m.group(1)]}_comp_{m.group(2)}MOL"
    m = re.match(r'(ITSEA|PAPA) (\w+) scores \((\d+) MOL\)', o)
    if m:
        k = {'ITSEA':{'externalizing':'ext','internalizing':'int','dysregulation':'dys'},'PAPA':{'externalizing':'en','internalizing':'in'}}[m.group(1)][m.group(2)]
        return f"{m.group(1)}_{k}_{m.group(3)}MOL"
s9['Outcome'] = s9.Outcome.map(map_out)
pub = g[g.Model=='published'].merge(s9, on=['Feature','Outcome','GBM_timepoint'], suffixes=('','_pub'))
pub = pub.dropna(subset=['P-value'])
print('matched rows', len(pub))
print('corr est', np.corrcoef(pub.Estimate, pub['Estimate_pub'])[0,1].round(4),
      'corr log p', np.corrcoef(np.log10(pub.P), np.log10(pub['P-value']))[0,1].round(4))
print('max |p diff|', (pub.P - pub['P-value']).abs().max(), ' median rel est diff', ((pub.Estimate-pub['Estimate_pub']).abs()/pub['Estimate_pub'].abs()).median())
print('FDR pooled vs published FDR corr', np.corrcoef(pub.FDR_pooled, pub.FDR)[0,1].round(4), ' max diff', (pub.FDR_pooled-pub.FDR).abs().max().round(4))
pub.to_csv('results/fig3_reproduction_vs_S9.csv', index=False)
bad = pub[(pub.P - pub['P-value']).abs() > 1e-3]
print('rows with p mismatch >1e-3:', len(bad)); print(bad.groupby(['Outcome','GBM_timepoint']).size())
