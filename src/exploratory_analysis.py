"""Reproducible descriptive audit; Python 3 standard library only.
Run from any directory: python3 src/exploratory_analysis.py
"""
from pathlib import Path
import csv,json,math,statistics as st,collections,html
ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/'analysis'; OUT.mkdir(exist_ok=True)
def save(name,rows):
 if rows:
  with (OUT/name).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def metrics(d):
 s=[v for k,v in d.items() if k.startswith('Helsley')];b=[v for k,v in d.items() if k.startswith('MtdBlank')];q=[v for k,v in d.items() if k.startswith('PoolQC')]
 med=st.median(s);bm=st.median(b);qm=st.mean(q)
 cv=st.stdev(q)/qm if qm>0 else None
 prev=sum(v>0 for v in s)/len(s); blank=med>0 and med>=3*bm
 return prev,med,bm,cv,blank,prev>=.8 and blank and all(v>0 for v in q) and cv is not None and cv<=.3
inventory=[];samples=[];ann=[];features=[];quality=collections.Counter();pathcounts=collections.Counter();pathqc=collections.Counter()
pathways=json.load((ROOT/'data/sirius-predictions_final-aggregate-info.json').open());matched=set()
for p in sorted((ROOT/'data').glob('*/*/parent.csv')):
 print('Reading',p.relative_to(ROOT),flush=True)
 with p.open() as f:
  r=csv.DictReader(f);cols=r.fieldnames[3:];scols=[k for k in cols if k.startswith('Helsley')]; totals=collections.Counter();det=collections.Counter();ids=set();n=dup=missing=negative=zero=passed=blankpass=prevalent=0;mzs=[];rts=[]
  for row in r:
   n+=1;dup+=row['row ID'] in ids;ids.add(row['row ID']);mzs.append(float(row['row m/z']));rts.append(float(row['row retention time']))
   d={}
   for k in cols:
    try: v=float(row[k])
    except (ValueError,TypeError): v=float('nan')
    if not math.isfinite(v):missing+=1;v=0
    negative+=v<0;d[k]=v;totals[k]+=v;det[k]+=v>0
   zero+=sum(d[k]==0 for k in scols);a=metrics(d);passed+=a[5];blankpass+=a[4];prevalent+=a[0]>=.8
 inventory.append(dict(mode=p.parent.parent.name,export=p.parent.name,features=n,samples=len(scols),blanks=sum(k.startswith('MtdBlank') for k in cols),pooled_qcs=sum(k.startswith('PoolQC') for k in cols),duplicate_ids=dup,invalid_intensities=missing,negative_intensities=negative,sample_zero_pct=round(100*zero/(n*len(scols)),2),prevalent_features=prevalent,blank_pass=blankpass,screen_pass=passed,mz_min=min(mzs),mz_max=max(mzs),rt_min=min(rts),rt_max=max(rts)))
 for k in cols:samples.append(dict(mode=p.parent.parent.name,export=p.parent.name,sample=k,total_peak_height=totals[k],detected_features=det[k],detected_pct=100*det[k]/n))
 for kind in ['db-search','denovo']:
  with (p.parent/(kind+'.csv')).open() as f:
   rows=list(csv.DictReader(f)); fid={x['mappingFeatureId'] for x in rows};top=[x for x in rows if x['structurePerIdRank']=='1'];conf=[float(x['ConfidenceScoreExact']) for x in top if x.get('ConfidenceScoreExact') not in (None,'','NaN','nan')]
  ann.append(dict(mode=p.parent.parent.name,export=p.parent.name,source=kind,candidate_rows=len(rows),annotated_features=len(fid),coverage_pct=100*len(fid&ids)/n,unmatched_feature_ids=len(fid-ids),rank1_rows=len(top),rank1_exact_score_ge_0_5=sum(v>=.5 for v in conf)))
for p in sorted((ROOT/'data').glob('*/run_aggregate.json')):
 mode=p.parent.name;data=json.load(p.open())
 for i,x in enumerate(data):
  a=metrics(x['sample_intensities']);key=mode+'-compounds__'+str(x['m/z']);terms=set(pathways.get(key,[]))
  if key in pathways:matched.add(key)
  pathcounts.update(terms)
  if a[5]:pathqc.update(terms)
  for source in ['denovo','dbsearch']:
   quality.update((mode,source,exp,val or 'MISSING') for exp,val in x[source+'_quality'].items())
  features.append(dict(mode=mode,aggregate_index=i,mz=x['m/z'],rt=x['rt'],sample_prevalence=a[0],median_sample=a[1],median_blank=a[2],qc_cv=a[3],blank_pass=a[4],screen_pass=a[5],denovo_candidates=len(x['denovo']),db_candidates=len(x['dbsearch']),pathway_terms=len(terms),source_ids=json.dumps(x['id'],sort_keys=True)))
save('parent_inventory.csv',inventory);save('sample_qc.csv',samples);save('annotation_coverage.csv',ann);save('aggregate_feature_qc.csv',features)
save('annotation_quality.csv',[dict(mode=k[0],source=k[1],export=k[2],quality=k[3],count=v) for k,v in sorted(quality.items())])
save('pathway_term_counts.csv',[dict(term=k,aggregate_features=v,screened_features=pathqc[k]) for k,v in pathcounts.most_common()])
lines=['# Bay Area MS/MS exploratory analysis','', 'Analysis uses local files only. Raw files were left unchanged. Reproduce with `python3 src/exploratory_analysis.py`.','', '## Design and interpretation','', 'Four acquisition modes contain 17 sample columns, 3 method blanks and 3 pooled QCs per parent table. A–D exports share sample-column names; their biological/technical meaning is undocumented. They are analyzed separately, never counted as independent subjects. Run aggregates are analyzed as supplied, without asserting that their merging is valid. Sample order differs between HILIC and LIPIDS: match using the trailing sample identifier, not the Helsley injection number. No phenotype/group metadata were found.','', '## Parent-table quality','', '| Mode/export | Features | Sample zeros % | Screening pass |','|---|---:|---:|---:|']
for r in inventory:lines.append(f"| {r['mode']}/{r['export']} | {r['features']:,} | {r['sample_zero_pct']} | {r['screen_pass']:,} |")
lines+=['','Screening is an exploratory choice: positive intensity in at least 80% of sample columns; median sample intensity at least 3× median blank and greater than zero; all 3 QC intensities positive; QC sample-standard-deviation / mean ≤30%. Zeros are treated as nondetections, not imputed measurements. Invalid/nonfinite values are counted and treated as zero only for these summaries. These cutoffs are not validated identification criteria.','',f"Across parent tables: {sum(r['duplicate_ids'] for r in inventory)} duplicate row IDs, {sum(r['invalid_intensities'] for r in inventory)} invalid intensities, {sum(r['negative_intensities'] for r in inventory)} negative intensities.",'','## Supplied aggregate features','','| Mode | Features | Screening pass | With DB candidates | With pathway terms |','|---|---:|---:|---:|---:|']
for mode in sorted({r['mode'] for r in features}):
 rs=[r for r in features if r['mode']==mode];lines.append(f"| {mode} | {len(rs):,} | {sum(r['screen_pass'] for r in rs)} | {sum(r['db_candidates']>0 for r in rs)} | {sum(r['pathway_terms']>0 for r in rs)} |")
mass_duplicates=len(features)-len({(r['mode'],r['mz']) for r in features})
lines+=['',f'The aggregates contain {mass_duplicates} repeated mode/mass entries beyond the first occurrence. Pathway keys cannot distinguish these entries; pathway feature counts may therefore repeat the same mass-level mapping.','','## Annotation and pathway limitations','',f"The supplied aggregates contain {len(features):,} mode-specific features; these are not necessarily unique compounds. The pathway file has {len(pathways):,} keys; {len(matched):,} matched aggregate keys exactly using mode and the stored m/z string. {len(set(pathways)-matched):,} pathway keys did not match. No approximate mass matching was attempted.",'','Candidate lists contain alternative predicted structures, not confirmed identifications. Annotation coverage and rank-1 score counts are in annotation_coverage.csv; overallFeatureQuality is not proof of structure identity. Pathway mappings use mass-only keys within each mode and mix broad categories, pathway identifiers, and species-specific terms. Counts indicate annotation coverage, not enrichment or pathway activity. Candidate-to-pathway provenance is unavailable, so even screened counts do not establish a pathway association for a confirmed compound.','','Most common supplied pathway terms (feature counts; overlapping categories):','']
for k,v in pathcounts.most_common(15):lines.append(f'- {k}: {v} ({pathqc[k]} pass intensity screening)')
lines+=['','## Next analysis decisions','','Obtain a sample sheet linking trailing sample IDs to experimental groups, covariates and acquisition batches; establish what A–D represent and how run aggregates were generated. Confirm retention-time units and investigate the nested `data/negHILIC/D/A/posHILIC` export before using it (excluded here because its provenance conflicts with its enclosing path). With these resolved, select one defensible feature matrix per mode, normalize, evaluate sample/QC clustering, and test group differences with multiple-testing correction. No differential abundance, significance, enrichment, or biological group claims are made in this descriptive audit.','','## Outputs','','CSV tables contain per-export feature inventories, per-column total signal and detection, annotation coverage, aggregate feature screening, annotation quality, and pathway-term counts. `overview.html` provides a standalone visual overview.']
(OUT/'report.md').write_text('\n'.join(lines)+'\n')
parts=['<!doctype html><meta charset="utf-8"><title>MS/MS data overview</title><style>body{font:16px system-ui;max-width:1100px;margin:40px auto;color:#203040} .bar{background:#347ea0;height:18px;display:inline-block}td,th{padding:8px;text-align:left}small{color:#555}</style><h1>Bay Area MS/MS data overview</h1><p>Separate export summaries; A–D are not assumed to be independent subjects.</p><h2>Features passing exploratory intensity screening</h2><table><tr><th>Export</th><th>Percent passing</th><th>Features</th></tr>']
for r in inventory:
 pct=100*r['screen_pass']/r['features'];parts.append(f"<tr><td>{r['mode']}/{r['export']}</td><td><span class='bar' style='width:{pct*5}px'></span> {pct:.1f}%</td><td>{r['screen_pass']:,} / {r['features']:,}</td></tr>")
parts+=['</table><p>Screen: ≥80% sample detection, ≥3× median blank, all pooled QCs detected, QC CV ≤30%.</p><h2>Full report</h2><pre style="white-space:pre-wrap">',html.escape('\n'.join(lines)),'</pre>']
(OUT/'overview.html').write_text(''.join(parts))
print('\n'.join(lines))
