"""Parse published Tables S9 (GBM->outcome GLM) and S10 (covariate->GBM) to long format."""
import sys, openpyxl, pandas as pd, numpy as np
wb = openpyxl.load_workbook(sys.argv[1], read_only=True)
def parse(sheet, hdr_rows):
    rows = list(wb[sheet].iter_rows(values_only=True))
    h1, h2 = rows[hdr_rows[0]], rows[hdr_rows[1]]
    l1 = l2 = None; groups = []
    for c in range(3, len(h2)):
        if h1[c] is not None: l1 = str(h1[c]).strip()
        if h2[c] is not None: l2 = str(h2[c]).strip()
        groups.append((c, l1, l2, rows[hdr_rows[1]+1][c]))
    out = []
    for r in rows[hdr_rows[1]+2:]:
        if not r[1] or not str(r[1]).startswith('MGB'): continue
        for c, a, b, stat in groups:
            out.append(dict(Feature=r[1], Name=r[2], A=a, B=b, stat=stat, value=r[c]))
    d = pd.DataFrame(out)
    d['value'] = pd.to_numeric(d.value.replace({'–':np.nan,'-':np.nan}), errors='coerce')
    return d.pivot_table(index=['Feature','Name','A','B'], columns='stat', values='value', aggfunc='first').reset_index()
s9 = parse('Supp Table 9', (1, 2)).rename(columns={'A':'Outcome','B':'GBM_timepoint'})
s10 = parse('Supp Table 10', (1, 2)).rename(columns={'A':'GBM_timepoint','B':'Covariate'})
s9.to_csv(sys.argv[2] + '/published_S9.csv', index=False); s10.to_csv(sys.argv[2] + '/published_S10.csv', index=False)
print(s9.groupby(['Outcome','GBM_timepoint']).size().to_string())
print(s10.groupby(['GBM_timepoint','Covariate']).size().head(20).to_string())
