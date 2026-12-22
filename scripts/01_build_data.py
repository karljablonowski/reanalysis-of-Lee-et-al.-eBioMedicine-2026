"""Build tidy per-sample dataset from Supplementary Table S1 (mmc2.xlsx)."""
import sys, openpyxl, pandas as pd, numpy as np
src = sys.argv[1]; out = sys.argv[2]
wb = openpyxl.load_workbook(src, read_only=True)
rows = list(wb['Supp Table 1'].iter_rows(values_only=True))
hdr3, hdr2 = rows[3], rows[2]
names = {1:'Sample_ID',2:'SRA',4:'Actual_timepoint',5:'Timepoint',7:'SD_prenatal',8:'SD_Y1',9:'SD_Y2',10:'SD_Y3',
 11:'INR_T1',12:'INR_T2',13:'INR_T3',14:'INR_avg',15:'ADI',16:'Race',17:'Maternal_age_at_birth',18:'Pre_pregnancy_BMI',
 19:'Maternal_BMI_at_delivery',20:'Delivery_mode',21:'Gestational_age',23:'Birth_weight',24:'Sex',25:'Recent_antibiotics',
 26:'Breastfeeding_status',27:'Table_foods',28:'Solid_foods',29:'Fatty_and_sugary_foods',
 30:'Bayley_cog_comp_12MOL',31:'Bayley_cog_comp_24MOL',32:'Bayley_cog_comp_36MOL',
 33:'Bayley_lang_comp_12MOL',34:'Bayley_lang_comp_24MOL',35:'Bayley_lang_comp_36MOL',
 36:'Bayley_mot_comp_12MOL',37:'Bayley_mot_comp_24MOL',38:'Bayley_mot_comp_36MOL',
 39:'ITSEA_ext_12MOL',40:'ITSEA_ext_24MOL',41:'ITSEA_ext_36MOL',42:'ITSEA_int_12MOL',43:'ITSEA_int_24MOL',44:'ITSEA_int_36MOL',
 45:'ITSEA_dys_12MOL',46:'ITSEA_dys_24MOL',47:'ITSEA_dys_36MOL',48:'PAPA_in_24MOL',49:'PAPA_in_36MOL',50:'PAPA_en_24MOL',51:'PAPA_en_36MOL',
 53:'Read_counts'}
for c in range(55,109): names[c] = hdr2[c]
data = [r for r in rows[5:] if r[1] not in (None,'')]
df = pd.DataFrame([[r[c] for c in names] for r in data], columns=list(names.values()))
df = df.replace({'-':np.nan,' ':np.nan,'':np.nan})
cat = ['Sample_ID','SRA','Timepoint','Race','Delivery_mode','Sex','Recent_antibiotics','Breastfeeding_status','Table_foods','Solid_foods','Fatty_and_sugary_foods']
for c in df.columns:
    if c not in cat: df[c] = pd.to_numeric(df[c], errors='coerce')
# infer child ID from time-invariant maternal/child fields
# maternal age is recorded to ~12 decimals, so with birth weight and sex it identifies a child
# (a few other fields differ slightly at 36 MOL for 2 children, so they are not used)
df['_mab'] = df.Maternal_age_at_birth.round(6)
key = ['_mab','Birth_weight','Sex']
k = df[key].apply(lambda r: '|'.join(map(str, r.tolist())), axis=1)
df.insert(1,'Individual_ID', 'C' + pd.Series(pd.factorize(k)[0]+1).astype(str).str.zfill(3))
df = df.drop(columns='_mab')
df.to_csv(out, index=False)
print(df.shape, 'children:', df.Individual_ID.nunique())
print(df.groupby('Individual_ID').size().value_counts().sort_index())
print(df.Timepoint.value_counts())
ind = df.drop_duplicates('Individual_ID')
print('SD prenatal mean/sd', ind.SD_prenatal.mean().round(3), ind.SD_prenatal.std().round(3))
print('dup timepoint within child:', df.duplicated(['Individual_ID','Timepoint']).sum())
for c in ['Race','Recent_antibiotics','Breastfeeding_status','Fatty_and_sugary_foods']: print(df[c].value_counts(dropna=False).to_dict())
