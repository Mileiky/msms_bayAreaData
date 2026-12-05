"""Audit existing aggregation files without changing inputs (standard library only)."""
from pathlib import Path
import collections
import csv
import json
import math
import statistics

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'analysis' / 'aggregation_audit'


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-10)


def save(name, rows):
    if rows:
        with (OUT / name).open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    passes, records, mixed_zeros, summaries = [], [], [], []
    for mode in ['negHILIC', 'negLIPIDS', 'posHILIC', 'posLIPIDS']:
        folder = ROOT / 'data' / mode
        sources = {}
        for path in sorted(folder.glob('*/parent.csv')):
            export = path.parent.name
            with path.open() as handle:
                parent_rows = list(csv.DictReader(handle))
            parent = {int(row['row ID']): row for row in parent_rows}
            aggregate = json.loads((path.parent / 'aggregate.json').read_text())
            sources[export] = {row['id']: row for row in aggregate}
            annotated = set()
            for name in ['denovo.csv', 'db-search.csv']:
                with (path.parent / name).open() as handle:
                    annotated.update(int(row['mappingFeatureId']) for row in csv.DictReader(handle))
            mismatches = collections.Counter()
            for row in aggregate:
                original = parent.get(row['id'])
                if original is None:
                    mismatches['missing_parent'] += 1
                    continue
                mismatches['mz'] += float(original['row m/z']) != row['m/z']
                mismatches['rt'] += float(original['row retention time']) != row['rt']
                mismatches['intensity'] += any(float(original[k]) != v
                    for k, v in row['sample_intensities'].items())
            passes.append(dict(mode=mode, export=export, parent_features=len(parent),
                duplicate_parent_ids=len(parent_rows)-len(parent),
                aggregate_features=len(aggregate), duplicate_aggregate_ids=len(aggregate)-len(sources[export]),
                annotated_features=len(annotated),
                aggregate_annotation_id_difference=len(set(sources[export]) ^ annotated),
                missing_parent=mismatches['missing_parent'], mz_mismatches=mismatches['mz'],
                rt_mismatches=mismatches['rt'], intensity_vector_mismatches=mismatches['intensity']))
        combined = json.loads((folder / 'run_aggregate.json').read_text())
        used = collections.Counter()
        start = len(records)
        for index, row in enumerate(combined):
            refs = row['id']
            used.update(refs.items())
            missing = [(e, i) for e, i in refs.items() if i not in sources.get(e, {})]
            if missing:
                raise ValueError((mode, index, 'missing source', missing))
            originals = [sources[e][i] for e, i in refs.items()]
            columns = set(row['sample_intensities'])
            assert all(set(s['sample_intensities']) == columns for s in originals)
            all_mean = positive_mean = True
            changed_cells = zero_disagreements = 0
            max_relative_spread = 0.0
            for sample, value in row['sample_intensities'].items():
                values = [s['sample_intensities'][sample] for s in originals]
                assert all(math.isfinite(v) and v >= 0 for v in [value] + values)
                positive = [v for v in values if v > 0]
                expected = statistics.mean(positive) if positive else 0
                all_mean &= close(value, statistics.mean(values))
                positive_mean &= close(value, expected)
                changed_cells += min(values) != max(values)
                if expected:
                    max_relative_spread = max(max_relative_spread, (max(values)-min(values))/expected)
                if min(values) == 0 < max(values):
                    zero_disagreements += 1
                    mixed_zeros.append(dict(mode=mode, aggregate_index=index,
                        source_ids=json.dumps(refs, sort_keys=True), sample=sample,
                        source_heights=json.dumps(dict(zip(refs, values))), aggregate_height=value,
                        ordinary_mean=statistics.mean(values), positive_mean=expected))
            candidates_ok = all(set(row[target]) == set().union(*(set(s[source]) for s in originals))
                for target, source in [('denovo', 'denovo'), ('dbsearch', 'db-search')])
            qualities_ok = all(row[field] == {e: sources[e][i][field] for e, i in refs.items()}
                for field in ['denovo_quality', 'dbsearch_quality'])
            records.append(dict(mode=mode, aggregate_index=index, source_ids=json.dumps(refs, sort_keys=True),
                source_passes=len(refs), matches_positive_mean=positive_mean,
                matches_ordinary_mean=all_mean,
                matches_mz_mean=close(row['m/z'], statistics.mean(s['m/z'] for s in originals)),
                matches_rt_mean=close(row['rt'], statistics.mean(s['rt'] for s in originals)),
                matches_candidate_union=candidates_ok, matches_quality_maps=qualities_ok,
                differing_source_cells=changed_cells, mixed_zero_cells=zero_disagreements,
                maximum_relative_source_spread=max_relative_spread))
        current = records[start:]
        summaries.append(dict(mode=mode, combined_features=len(combined),
            source_references=sum(used.values()), reused_references=sum(n-1 for n in used.values() if n>1),
            omitted_source_records=sum((e, i) not in used for e, rows in sources.items() for i in rows),
            multiple_pass_features=sum(r['source_passes'] > 1 for r in current),
            differing_intensity_profiles=sum(r['differing_source_cells'] > 0 for r in current),
            matches_positive_mean=sum(r['matches_positive_mean'] for r in current),
            matches_ordinary_mean=sum(r['matches_ordinary_mean'] for r in current),
            matches_mz_rt_means=sum(r['matches_mz_mean'] and r['matches_rt_mean'] for r in current),
            matches_candidate_union=sum(r['matches_candidate_union'] for r in current),
            matches_quality_maps=sum(r['matches_quality_maps'] for r in current),
            mixed_zero_cells=sum(r['mixed_zero_cells'] for r in current)))
    save('per_pass_checks.csv', passes)
    save('combined_record_checks.csv', records)
    save('zero_disagreements.csv', mixed_zeros)
    save('mode_summary.csv', summaries)
    print(json.dumps(summaries, indent=2))
    print('Per-pass failures:', [r for r in passes if any(r[k] for k in
        ['duplicate_parent_ids', 'duplicate_aggregate_ids', 'aggregate_annotation_id_difference',
         'missing_parent', 'mz_mismatches', 'rt_mismatches', 'intensity_vector_mismatches'])])
    print('Saved audit to', OUT)


if __name__ == '__main__':
    main()
