"""Instrument one MC translation unit. Native binaries provide the other object files."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

HERE=Path(__file__).resolve().parent

def build(role, source, native, dest, boost):
    mc=source/"src/lib/monte_carlo.cpp"
    content=mc.read_text()
    def patch(old,new):
        nonlocal content
        assert content.count(old)==1, old
        content=content.replace(old,new)
    patch('#include "quasi_newton.h"', '#include "quasi_newton.h"\n#include "tape.h"\n#include "observer.h"')
    patch('VINA_U_FOR(step, global_steps)', '''transition_audit::tape tape(generator);
        observer::events events(m);
        VINA_U_FOR(step, global_steps)''')
    patch('if((max_evals > 0) & (evalcount > max_evals))','if (!tape.active(step, max_evals>0 && evalcount>max_evals))')
    anchor='candidate.c = tmp.c;' if role=='parent' else 'candidate.c = separate_hunt_chain ? tmp.c : walk;'
    patch(anchor,'tape.before_mutation(step, generator);\n        '+anchor)
    anchor='if(step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator)) {'
    patch(anchor,'''events.emit('H', step, candidate.c, candidate.e, evalcount - observer_begin);
        tape.before_acceptance(step, generator);
        bool accepted = step == 0 || metropolis_accept(tmp.e, candidate.e, temperature, generator);
        tape.after_acceptance(generator);
        if(accepted) {
            events.out << "A\\t" << step << '\\n';''')
    if role=='parent':
        anchor='quasi_newton_par(m, p, ig, candidate, g, hunt_cap, evalcount);'
        patch(anchor,'''events.replace(candidate.c);
            events.emit('P',step,candidate.c,0,0);
            const int observer_begin=evalcount;
            '''+anchor)
        anchor='quasi_newton_par(m, p, ig, tmp, g, authentic_v, evalcount);'
        patch(anchor,'const int observe_save=evalcount;\n                '+anchor+'''
                events.emit('S',step,tmp.c,tmp.e,evalcount-observe_save);''')
    else:
        anchor='if (!separate_hunt_chain)\n\t\t\tproposed_walk = candidate.c;'
        marker= 'const bool transferred = probe.available;' if role=='transition' else anchor
        patch(marker,"events.replace(candidate.c);\n        "+marker)
        if role=='transition':
            patch('if (transferred)\n            std::swap(candidate.c, probe.point);', '''if (transferred) {
                events.emit('N', step, candidate.c, 0, 0);
                std::swap(candidate.c, probe.point);
            }''')
        patch(anchor,'''events.emit('P',step,candidate.c,0,0);
            const int observer_begin=evalcount;
            '''+anchor)
        if role=='transition':
            patch('transferred ? nullptr : &probe);','''transferred ? nullptr : &probe);
            if (probe.available)
                events.emit('Q',step,probe.point,0,probe.trial+1);''')
        anchor='quasi_newton_par(m, p, ig, saved, authentic_v, evalcount);'
        patch(anchor,anchor+"\n                events.emit('S',step,saved.c,saved.e,evalcount-before_second);")
    dest.mkdir(parents=True)
    patched=dest/"monte_carlo.cpp"
    patched.write_text(content)
    flags=['c++','-O3','-DNDEBUG','-std=c++14','-pthread','-fvisibility=hidden','-DVERSION="v1.2.7-27-g3c65c0b"',
        '-I'+str(mc.parent),'-I'+str(boost/'include'),'-I'+str(HERE),'-I'+str(HERE.parent/'optimizer_transition_audit')]
    obj=dest/'monte_carlo.o'
    objects=[str(obj if p.name==obj.name else p) for p in sorted((native/'obj').glob('*.o'))]
    assert len(objects)==18 and str(obj) in objects
    commands=[flags+['-c',str(patched),'-o',str(obj)],flags+objects+['-L'+str(boost/'lib'),'-Wl,-rpath,'+str(boost/'lib'),
        '-lboost_system','-lboost_thread','-lboost_serialization','-lboost_filesystem','-lboost_program_options','-o',str(dest/'vina')]]
    for cmd in commands: subprocess.run(cmd,check=True)
    def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
    (dest/'build.json').write_text(json.dumps(dict(role=role,commands=commands,original=digest(mc),instrumented=digest(patched),
        native=digest(native/'vina'),observer=digest(dest/'vina')),indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('role',choices=['parent','prior','transition'])
    for arg in ['source','native','dest','boost']:p.add_argument(arg,type=lambda x:Path(x).resolve())
    build(**vars(p.parse_args()))
