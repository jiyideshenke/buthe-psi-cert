# -*- coding: utf-8 -*-
import sys, math, json
sys.stdout.reconfigure(encoding='utf-8', errors='replace')
sys.path.insert(0, r'C:\Users\qin\Desktop\项目\歌德猜想\buthe-psi-cert\cert')
import numpy as np
import rs_hardylittlewood as R

ts = R.grid(2, 6, 4)
zex = R.z_exact_mp(ts, dps=40)
print('%-10s %-6s %-5s %-28s %-12s %-12s' % ('phase','alpha','chi','correction','max e*t^1/4','slope'))
rows = []
for phase in ('nlogt','tlogn'):
    for alpha in (0.25, 0.5):
        for chi in (False, True):
            ms = R.rs_sum(ts, alpha=alpha, chi=chi, phase=phase)
            for cname, corr in [('none', np.zeros_like(ts))] + [
                    ('sf%+.0f_cs%+.0f_off%+.4f'%(sf,cs,off), R.hl_corr(ts,sf=sf,cs=cs,off=off))
                    for sf in (1.0,-1.0) for cs in (1.0,-1.0) for off in (1.0/16.0,-1.0/16.0)]:
                err = np.abs(ms + corr - zex)
                rows.append((phase, alpha, chi, cname, float(np.max(err*ts**0.25)), R.fit_exponent(ts, err)))
rows.sort(key=lambda r: r[4])
for r in rows[:14]:
    print('%-10s %-6s %-5s %-28s %-12.4f %-12.4f' % r)

print()
print('--- per-point for the top structural variants (correction=none) ---')
for phase, alpha, chi in [('nlogt',0.25,True),('nlogt',0.25,False),('tlogn',0.5,False),('tlogn',0.5,True)]:
    ms = R.rs_sum(ts, alpha=alpha, chi=chi, phase=phase)
    err = np.abs(ms - zex)
    print('%s alpha=%.2f chi=%s : e*t^0.25 = %s' % (phase, alpha, chi, np.array2string(err*ts**0.25, precision=3, max_line_width=200)))
    print('        e*t^0.75 = %s' % np.array2string(err*ts**0.75, precision=4, max_line_width=200))
