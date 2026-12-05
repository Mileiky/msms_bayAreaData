"""Validate the mentor-directed outputs and package only newly generated PNGs."""
from pathlib import Path
import csv, json, math, statistics, zipfile
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'graph/mentor_qaqc'

def read(path):
    with path.open() as f:return list(csv.DictReader(f))

def main():
    jobs=read(OUT/'input_manifest.csv')
    assert len(jobs)==14
    stems=['heatmap_all_samples_numeric','heatmap_all_samples_clustered',
        'heatmap_biological_only_numeric','heatmap_biological_only_clustered',
        'completeness','median_within_class_ici','pca_all_samples','pca_biological_only']
    expected=[f'S{i}' for i in range(1,18)]+[f'PoolQC{i}' for i in range(1,4)]+[f'Blank{i}' for i in range(1,4)]
    checks=[]
    for job in jobs:
        p=OUT/job['mode']/job['export']
        for stem in stems:
            for ext in ['png','pdf']:assert (p/f'{stem}.{ext}').stat().st_size>0
        info=read(p/'sample_metadata.csv');assert len(info)==23
        assert {r['label'] for r in info}==set(expected)
        feature_count=sum(1 for _ in csv.DictReader((p/'features.csv').open()))
        assert feature_count==int(job['features'])
        errors=read(p/'engine_validation.csv');assert all(float(r['maximum_error'])<1e-10 for r in errors)
        matrices={}
        for field in ['cor','raw','taumax','completeness']:
            with (p/f'ici_{field}.csv').open() as f:rows=list(csv.reader(f))
            labels=rows[0][1:];matrix=[[float(v) for v in row[1:]] for row in rows[1:]]
            assert len(matrix)==23 and all(len(row)==23 for row in matrix)
            assert all(math.isfinite(v) for row in matrix for v in row)
            assert all(abs(matrix[i][j]-matrix[j][i])<1e-12 for i in range(23) for j in range(23))
            if field=='cor':assert all(abs(v)<=1+1e-10 for row in matrix for v in row)
            matrices[field]={a:dict(zip(labels,row)) for a,row in zip(labels,matrix)}
        for selection,labels in [('all_samples',expected),('biological_only',expected[:17])]:
            for ordering in ['numeric','clustered']:
                observed=[r['label'] for r in read(p/f'heatmap_{selection}_{ordering}_order.csv')]
                assert set(observed)==set(labels)
                if ordering=='numeric':assert observed==labels
            scores=read(p/f'pca_{selection}_scores.csv');assert len(scores)==len(labels)
            assert {r['label'] for r in scores}==set(labels)
            variance=read(p/f'pca_{selection}_variance.csv')
            assert abs(sum(float(r['variance_fraction']) for r in variance)-1)<1e-10
            loadings=read(p/f'pca_{selection}_loadings.csv')
            assert 1<len(loadings)<=feature_count
        classes={r['label']:r['class'] for r in info}
        for r in read(p/'median_within_class_ici.csv'):
            peers=[label for label in expected if label!=r['label'] and classes[label]==r['class']]
            assert int(r['peers'])==len(peers)
            assert math.isclose(float(r['median_ici']),statistics.median(matrices['cor'][r['label']][b] for b in peers),abs_tol=1e-12)
        checks.append(dict(mode=job['mode'],export=job['export'],features=feature_count,
            samples=23,pngs=len(stems),status='passed'))
    scales=read(OUT/'heatmap_scales.csv');assert len(scales)==28
    for row in scales:
        assert float(row['minimum'])<=float(row['observed_min'])+1e-12
        assert float(row['maximum'])>=float(row['observed_max'])-1e-12
    pngs=sorted(OUT.rglob('*.png'));assert len(pngs)==len(jobs)*len(stems)==112
    archive=ROOT/'graph/mentor_qaqc_pngs.zip'
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for path in pngs:z.write(path,path.relative_to(OUT))
    with zipfile.ZipFile(archive) as z:
        assert len(z.namelist())==112 and all(name.endswith('.png') for name in z.namelist())
        assert z.testzip() is None
    with (OUT/'output_checks.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(checks[0]));w.writeheader();w.writerows(checks)
    summary=dict(datasets=14,pngs=112,pdfs=112,zip=str(archive.relative_to(ROOT)),
        zip_bytes=archive.stat().st_size,all_checks='passed')
    (OUT/'validation_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
