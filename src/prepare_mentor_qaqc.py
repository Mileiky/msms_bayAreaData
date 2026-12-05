"""Compile/validate the 64-bit global ICI backend and compute every full table.
Then run src/mentor_qaqc.R in R to verify against ICIKendallTau and make figures.
"""
from pathlib import Path
import csv, json, subprocess, tempfile, random, math, hashlib
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'graph/mentor_qaqc'

def run(matrix, binary, path):
    with tempfile.NamedTemporaryFile(mode='w', suffix='.txt', dir='/tmp') as f:
        f.write(f'{len(matrix)} {len(matrix[0])}\n')
        for row in matrix: f.write(' '.join(map(str, row))+'\n')
        f.flush()
        subprocess.run([str(binary), f.name, str(path)], check=True)

def brute(x,y):
    con=dis=tx=ty=both=0
    for i in range(len(x)):
        for j in range(i):
            dx=(x[i]>x[j])-(x[i]<x[j]); dy=(y[i]>y[j])-(y[i]<y[j])
            con+=dx*dy>0;dis+=dx*dy<0;tx+=dx==0;ty+=dy==0;both+=dx==dy==0
    n=len(x)*(len(x)-1)/2;den=math.sqrt((n-tx)*(n-ty))
    return ((con-dis)/den,(n-tx-ty+both)/den,sum(a>0 and b>0 for a,b in zip(x,y))/len(x))

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    binary=OUT/'ici_global64'
    subprocess.run(['g++','-O2','-std=c++17',str(ROOT/'src/ici_global64.cpp'),'-o',str(binary)],check=True)
    rng=random.Random(42)
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'test.csv';matrix=[[rng.randrange(6) for _ in range(6)] for _ in range(80)]
        run(matrix,binary,path)
        for row in csv.DictReader(path.open()):
            i,j=int(row['i'])-1,int(row['j'])-1
            expected=brute([r[i] for r in matrix],[r[j] for r in matrix])
            assert all(math.isclose(float(row[k]),v,abs_tol=1e-12) for k,v in zip(['raw','taumax','completeness'],expected))
        run([[i+1,121306-i] for i in range(121306)],binary,path)
        assert math.isclose(float(list(csv.DictReader(path.open()))[1]['raw']),-1,abs_tol=1e-12)
    jobs=[]
    for mode in ['negHILIC','negLIPIDS','posHILIC','posLIPIDS']:
        jobs.extend((mode,p.parent.name,'parent',p) for p in sorted((ROOT/'data'/mode).glob('*/parent.csv')))
        jobs.append((mode,'aggregate','aggregate',ROOT/'data'/mode/'run_aggregate.json'))
    manifest=[]
    for mode,export,kind,path in jobs:
        target=OUT/mode/export; target.mkdir(parents=True,exist_ok=True)
        if kind=='parent':
            with path.open() as f:
                reader=csv.DictReader(f); columns=[k for k in reader.fieldnames if k.startswith(('Helsley','PoolQC','MtdBlank'))]
                rows=list(reader)
            matrix=[[float(r[k]) for k in columns] for r in rows]
            features=[dict(feature_id=r['row ID'],mz=r['row m/z'],rt=r['row retention time']) for r in rows]
        else:
            rows=json.loads(path.read_text());columns=list(rows[0]['sample_intensities'])
            matrix=[[r['sample_intensities'][k] for k in columns] for r in rows]
            features=[dict(feature_id=f'{mode}_{i+1}',mz=r['m/z'],rt=r['rt']) for i,r in enumerate(rows)]
        assert len(columns)==23 and all(len(r)==23 for r in matrix)
        print(f'{mode}/{export}: {len(matrix):,} features, all 23 injections',flush=True)
        run(matrix,binary,target/'ici_pairs.csv')
        # Fixed subset is only for engine validation; figures use the full matrix.
        validation=matrix[:1000];run(validation,binary,target/'engine_validation_pairs.csv')
        with (target/'engine_validation_input.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(columns);w.writerows(validation)
        with (target/'features.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['feature_id','mz','rt']);w.writeheader();w.writerows(features)
        manifest.append(dict(mode=mode,export=export,kind=kind,input=str(path.relative_to(ROOT)),
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),features=len(matrix),samples=len(columns),
            all_zero_features=sum(all(v==0 for v in r) for r in matrix)))
    with (OUT/'input_manifest.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(manifest[0]));w.writeheader();w.writerows(manifest)
    (OUT/'backend_checks.txt').write_text('Passed: 21 tied/missing synthetic pair comparisons against brute-force counts;\n121306-feature reverse ordering returns -1.\nAll figure correlations use every input row; no random subsampling.\n')

if __name__=='__main__':main()
