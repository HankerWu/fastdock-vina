"""Post hoc workload screen at all accepted, full-worker-pool visits on the frozen production path."""
import argparse
import csv
import os
from pathlib import Path
import tempfile

from study import CASE, BANKS, SEED, argv, dump, load_events, read_inputs, run_panel, scan, sha, table


def main(work, out, binary):
    inputs, q, r, ref, rms = read_inputs(work)
    events = load_events(work, 'last_trial', rms)
    by_id = {e['key']: e for e in events}
    feed = work / 'screen.bank'
    lines = []
    for e in events:
        if e['i'] == 0:
            lines.append('T')
        if e['accepted'] and len(e['pool']) == 9:
            lines.append(' '.join(['Q', str(e['i']), *e['h'][2:4]]))
        if e['d']:
            lines.append(' '.join(['D', str(e['i']), *e['d'][2:4]]))
    feed.write_text('\n'.join(lines) + '\n')
    if binary:
        out.mkdir(parents=True, exist_ok=True)
        os.environ.update(FD_GATE_LOG=str(out/'screen.tsv'), FD_GATE_BANK=str(feed))
        cmd=argv(binary, inputs, q, r, SEED, out/'screen.pdbqt')
        stats=run_panel.execute(cmd,out/'screen.log',120)
        assert stats['status']=='ok',stats
        dump(out/'process.json',dict(argv=cmd,binary=sha(binary),bank=sha(feed),**stats))
    assert sha(out/'screen.pdbqt')==sha(BANKS/f'{CASE}-last_trial.pdbqt')
    rows=[]
    visited=[e['key'] for e in events if e['accepted'] and len(e['pool'])==9]
    screen=scan(out/'screen.tsv')['screen']
    assert list(map(lambda r:int(r[0]),screen))==visited
    for k,h,a,b,be,w,we in screen:
        e=by_id[int(k)]
        assert abs(float(h)-float(e['h'][2]))<1e-8
        assert e['triggered'] == (float(h)<float(be))
        rows.append(dict(id=k,hunt_A=e['rms'],hunt=h,authentic=a,best_id=b,best_auth=be,
                         tail_id=w,tail_auth=we,original_save=e['triggered'],
                         auth_lt_best=float(a)<float(be),auth_lt_tail=float(a)<float(we)))
    if binary:
        table(out/'full_pool.csv',rows)
    else:
        check=list(csv.DictReader((out/'full_pool.csv').open()))
        assert check==[{k:str(v) for k,v in row.items()} for row in rows]
    print(len(rows),'accepted full-pool events')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--binary',type=Path)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as work:
        main(Path(work),args.out.resolve(),args.binary and args.binary.resolve())
