"""Compare a completed fresh order-23 census with the two reference key sets."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re


def read_census(path):
    rows = {}
    for number, line in enumerate(path.read_text().splitlines(), 1):
        value, key = line.split()
        if not re.fullmatch(r'[0-9a-f]{64}', key) or key in rows:
            raise ValueError(f'{path}:{number}: invalid or repeated Gram key')
        rows[key] = int(value)
    return rows


def compare(case, directory, baseline):
    inputs = json.loads((directory / 'inputs.json').read_text())
    expected_inputs = json.loads((baseline / 'verification.json').read_text())['cases'][case]['seeds']
    if inputs != expected_inputs or sha256((directory/'seeds.txt').read_bytes()).hexdigest() != inputs['seeds_sha256']:
        raise ValueError(f'{case}: seed catalogue does not match')
    work = directory / 'closure'
    expanded, nodes, visits, kept, discovered, squares = map(int, (work/'cursor.txt').read_text().split())
    if expanded < 1 or expanded != discovered:
        raise ValueError(f'{case}: unfinished queue ({expanded} expanded out of {discovered} discovered)')
    if (work/'cores.bin').stat().st_size != 32*discovered:
        raise ValueError(f'{case}: binary journal and cursor disagree')
    refpath = baseline / (case + '.txt')
    expected = read_census(refpath)
    actual = read_census(work/'squares.txt')
    target = {'ordinary': 6456, 'negative': 5266}[case]
    missing = expected.keys() - actual.keys()
    extra = actual.keys() - expected.keys()
    changed = {key for key in actual.keys() & expected.keys() if actual[key] != expected[key]}
    if missing or extra or changed or len(actual) != squares or squares != target:
        raise ValueError(f'{case}: {len(missing)} missing, {len(extra)} extra, {len(changed)} altered scores, '
                         f'{len(actual)} observed, {squares} in cursor, {target} expected')
    canonical = ''.join(f'{actual[k]} {k}\n' for k in sorted(actual)).encode('ascii')
    digest = sha256(canonical).hexdigest()
    if digest != sha256(refpath.read_bytes()).hexdigest():
        raise ValueError(f'{case}: canonical list checksum differs from archive bytes')
    return dict(case=case, threshold=inputs['threshold'], expanded=expanded, discovered=discovered,
                candidates=squares, missing=0, extra=0, altered_scores=0, duplicate_keys=0,
                canonical_sha256=digest, seeds_sha256=inputs['seeds_sha256'], border_nodes=nodes,
                above_threshold_visits=visits, cache_insertions=kept)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ordinary', type=Path)
    parser.add_argument('negative', type=Path)
    parser.add_argument('--records', type=Path, default=Path(__file__).resolve().parent / 'records')
    args = parser.parse_args()
    results = [compare(c, getattr(args,c), args.records) for c in ('ordinary','negative')]
    print(json.dumps(results, indent=2, sort_keys=True))
