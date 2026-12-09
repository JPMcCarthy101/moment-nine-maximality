"""Required certificate coverage. These are assertions, not discovery criteria."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(name):
    return json.loads((HERE / name).read_text())


def check_coverage():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    base = load('certificates.json')
    assert set(base['bases']) == {'7/0','7/1','8/0','8/1','8/2','8/4'}
    assert set(base['small']) == {f'{n}/{j}' for n in (6,7) for j in (0,2,4)}
    assert set(base['uniform']) == {'0','2','4'}
    for j, tail in [('0',63),('2',47),('4',60)]:
        cert = base['uniform'][j]
        assert cert['tail_start'] == tail
        points = [n for c in cert['finite'] for n in c['parameters']]
        assert sorted(points) == list(range(tail))
    assert set(load('four_leg_weights.json')) == {'11','12','13'}
    assert set(load('nine_character_weights.json')) == (
        {f'{n}/{j}' for n in (7,8,9,10) for j in range(5)} |
        {'6/0','6/2','6/4'})
    assert set(load('nine_endpoint_weights.json')) == (
        {f'7/{j}' for j in range(5)} | {'8/0','8/3','6/4'})
    final = load('remaining_six.json')
    assert set(final) == {'1','3'}
    for item in final.values():
        assert [r[0] for r in item['vectors']] == [2,4]
        assert all(len(r) == 3 and len(r[1]) == len(r[2]) == 307
                   for r in item['vectors'])
    print('Certificate keys and every finite parameter interval: complete.', flush=True)


if __name__ == '__main__':
    check_coverage()
