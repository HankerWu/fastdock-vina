"""Rebuild frozen C++ event banks or remeasure every crystal-informed counterfactual from raw output."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import lzma
import os
from pathlib import Path
import sys
import tarfile
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'proposal_fork'))
from rescue import argv, native, run_panel, structures

CASE = '1X7R-1QKT-85231'
ARMS = ('last_trial', 'stable')
SEED = 85231
ARCHIVE = HERE.parent / 'stage_local_structure/external/inputs.tar.xz'
BANKS = HERE.parent / 'proposal_fork/free'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')


def table(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def scan(path):
    by_tag = defaultdict(list)
    for line in path.read_text().splitlines():
        label, *fields = line.split('\t')
        by_tag[label].append(fields)
    return by_tag


def read_inputs(work):
    inputs = work / 'external'
    with tarfile.open(ARCHIVE) as archive:
        archive.extractall(inputs, filter='data')
    (r, q), omitted = structures(inputs)
    assert not omitted and (q['pdb'], r['pdb']) == ('1X7R', '1QKT')
    ref = run_panel.replay.reciprocal.reference(q, r)
    serials = [int(l[6:11]) for l in (inputs/q['pdb']/'ligand.pdbqt').read_text().splitlines()
               if l.startswith(('ATOM  ', 'HETATM')) and l[77:].strip() not in {'H','HD','HS'}]
    order = [serials.index(i) for i in q['serial']]

    def rms(values):
        coords = np.asarray(values, float).reshape(-1, 3)[order]
        return float(np.sqrt(np.square(coords[None] - ref).sum(-1).mean(-1).min()))
    return inputs, q, r, ref, rms


def load_events(work, arm, rms):
    trace = work / (arm + '.tsv')
    trace.write_bytes(lzma.decompress((BANKS / f'{CASE}-{arm}.xz').read_bytes()))
    paths, _ = native(trace)
    events = []
    for t, steps in enumerate(paths, 1):
        ids = {}
        residents = ()
        for i, step in enumerate(steps):
            h = step['H'][0]
            sid = t*10000+i
            events.append(dict(key=sid, t=t, i=i, accepted=bool(step['A']), triggered=bool(step['D']),
                               pool=residents, rms=rms(np.fromstring(h[8], sep=' ')/1000), h=h,
                               d=step['D'][0] if step['D'] else None))
            if step['D']:
                # Equivalent exact-state arrivals cannot be new members if an earlier same-state resident wins ties.
                ds = step['D'][0][3]
                if ds not in ids or ids[ds] not in residents:
                    ids[ds] = sid
                residents = tuple(ids[row[3]] for row in step['M'])
    return events


def select(events, arm):
    strata, matches = {}, []
    for e in events:
        if e['rms'] > 2 or not e['accepted']:
            continue
        if arm == 'stable' and e['triggered']:
            strata[e['key']] = 'native_near_positive'
        if arm != 'last_trial':
            continue
        assert not e['triggered'] and len(e['pool']) == 9
        strata[e['key']] = 'blocked_near'
        for accepted in (True, False):
            category = 'blocked_far_accepted' if accepted else 'far_mc_rejected'
            available = [x for x in events if x['t']==e['t'] and x['pool']==e['pool']
                         and x['accepted']==accepted and not x['triggered'] and x['rms']>5]
            pick = min(available, key=lambda x: (abs(x['i']-e['i']), x['i'])) if available else None
            if pick:
                strata[pick['key']] = category
            matches.append(dict(near=e['key'], control_type=category,
                                matched=pick['key'] if pick else '', available=len(available)))
    return strata, matches


def bank(events, key, path):
    track = 0
    lines = []
    for e in events:
        if e['t'] != track:
            track = e['t']
            lines.append('T')
        tag = 'H' if e['key']==key else 'D'
        record = e['h'] if e['key']==key else e['d']
        if record:
            lines.append(' '.join([tag, str(e['i']), record[2], record[3]]))
    path.write_text('\n'.join(lines)+'\n')


def study(work, raw, tables, binary):
    inputs, q, r, ref, rms = read_inputs(work)
    raw.mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)
    rows, matches, receipts, all_modes = [], [], [], []
    def execute(arm, events, key, variant, reference=None):
        slug=f'{arm}-{key}-{variant}'
        pose=raw/(slug+'.pdbqt')
        trace=raw/(slug+'.tsv')
        log=raw/(slug+'.log')
        feed=work/'arrivals.tsv'
        bank(events, key, feed)
        if binary:
            cmd = argv(binary, inputs, q, r, SEED, pose)
            os.environ.update(FD_GATE_LOG=str(trace), FD_GATE_BANK=str(feed))
            for k in ('FD_GATE_REFERENCE','FD_GATE_SLOT'):
                os.environ.pop(k, None)
            if reference is not None: os.environ['FD_GATE_REFERENCE']=reference
            if variant=='forced': os.environ['FD_GATE_SLOT']='1'
            stats=run_panel.execute(cmd,log,120)
            if stats['status']!='ok':
                raise RuntimeError((slug,stats,log.read_text()))
            receipts.append(dict(key=slug, argv=cmd, feed_sha256=sha(feed), binary=sha(binary), **stats))
        data=scan(trace)
        ids=[int(f[0]) for f in data['published']]
        ranks=run_panel.replay.reciprocal.measure(pose, q['serial'], ref)
        assert len(ids)==len(ranks)
        return data, dict(zip(ids,ranks)), sha(pose), slug

    for arm in ARMS:
        events=load_events(work, arm, rms)
        lookup={e['key']:e for e in events}
        strata, paired=select(events,arm)
        matches.extend(paired)
        baseline, orig, basehash, slug=execute(arm,events,0,'base')
        assert basehash==sha(BANKS/f'{CASE}-{arm}.pdbqt'), arm
        reference=baseline['score'][0][1]
        assert all(x[1]==reference for x in baseline['score'])
        def members(trace, stage, idx=0):
            return list(map(int,trace[stage][idx][1:]))
        for key,kind in sorted(strata.items()):
            e=lookup[key]
            loss=None
            for variant in ('native','forced'):
                if variant=='forced' and (kind!='blocked_near' or not loss): continue
                d, ranks, digest, slug=execute(arm,events,key,variant,reference)
                before=members(d,'before')
                assert tuple(before)==e['pool'], (slug,before,e['pool'])
                assert e['h'][3]==d['hunt'][0][2]
                assert abs(float(e['h'][2])-float(d['objectives_h'][0][1]))<1e-7
                pos=kind=='native_near_positive'
                if pos:
                    assert d['saved'][0][2]==e['d'][3] and float(d['saved'][0][1])==float(e['d'][2])
                    assert digest==basehash
                post=members(d,'after')
                worker=members(d,'worker',e['t']-1)
                merged=members(d,'merged')
                natural=members(d,'native_explicit')
                loss=key not in natural
                explicit=members(d,'explicit')
                common={int(x[0]):float(x[3]) for x in d['score']}
                pub=list(ranks)
                want=lambda field,j:float(d[field][0][j]) if d[field] else None
                bh=want('objectives_best',1)
                ba=want('objectives_best',2)
                h=want('objectives_h',1)
                a=want('objectives_h',2)
                w=want('objectives_worst',2)
                def changed(a,b): return ' '.join(str(x) for x in a if x not in b)
                rows.append(dict(arm=arm,key=key,kind=kind,variant=variant,hunt_A=rms(d['hunt'][0][3:]),
                        H_hunt=h,H_auth=a,best_hunt=bh,best_auth=ba,worst_auth=w,
                        H_auth_lt_best_auth=a<ba if ba is not None else '',
                        H_hunt_lt_best_hunt=h<bh if bh is not None else '',
                        H_auth_lt_worst_auth=a<w if w is not None else '',
                        saved_A=rms(d['saved'][0][3:]),saved_E=float(d['saved'][0][1]),
                        save_evals=int(d['save_evals'][0][0]),diag_EG=2*(1+bool(d['objectives_best'])+bool(d['objectives_worst'])),
                        inserted=key in post,displaced_at_insert=changed(before,post),
                        kept_worker=key in worker,displaced_worker=changed(members(baseline,'worker',e['t']-1),worker),
                        kept_merge=key in merged,displaced_merge=changed(members(baseline,'merged'),merged),
                        kept_native_explicit=key in natural, reached_explicit=key in explicit,
                        forced_replaced=changed(natural,explicit), common_rank=sorted(common,key=common.get).index(key)+1 if key in common else '',
                        common_score=common.get(key,''),best_other_score=min(v for k,v in common.items() if k!=key),
                        common_reference=reference,published_rank=pub.index(key)+1 if key in pub else '',
                        published_A=ranks.get(key,''),displaced_published=changed(orig,pub),
                        top1_A=next(iter(ranks.values())),oracle_A=min(ranks.values()),pdbqt_sha256=digest,
                        explicit_evals=sum(int(x[1]) for x in d['explicit_evals']),
                        baseline_explicit_evals=sum(int(x[1]) for x in baseline['explicit_evals'])))
                for i,(k,rmsval) in enumerate(ranks.items(),1):
                    all_modes.append(dict(run=slug,rank=i,id=k,rmsd_A=rmsval,common_score=common[k]))
    table(tables/'events.csv',rows)
    table(tables/'controls.csv',matches)
    table(tables/'modes.csv',all_modes)
    if binary:
        dump(tables/'receipts.json',dict(inputs={str(x.relative_to(inputs)):sha(x) for x in
             [inputs/q['pdb']/'ligand.pdbqt', inputs/r['pdb']/'receptor.pdbqt']},
             source_archive=sha(ARCHIVE),source_paths={a:sha(BANKS/f'{CASE}-{a}.xz') for a in ARMS},
             runs=receipts))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('raw', type=Path)
    parser.add_argument('tables', type=Path)
    parser.add_argument('--binary',type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        work=Path(temp)
        raw=args.raw.resolve()
        if raw.is_file():
            with tarfile.open(raw) as tar: tar.extractall(work/'raw', filter='data')
            raw=work/'raw'
        study(work,raw,args.tables.resolve(),args.binary and args.binary.resolve())
