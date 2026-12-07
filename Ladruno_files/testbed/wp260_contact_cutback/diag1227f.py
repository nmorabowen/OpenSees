# #1227/#1229 diagnostic (run from the fork root: python Ladruno_files/testbed/wp260_contact_cutback/diag1227f.py [arg]); see the issue comments.
import sys, types
sys.path.insert(0, 'Ladruno_files/testbed/wp260_contact_cutback')
import study as S
ops = S.load_ops('dist/bin')
off = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
a = types.SimpleNamespace(nel=8, vfrac=0.5, hfrac=0.25, kn=1.5e4, mu=0.5, dlam0=0.1, tol=1e-8, maxit=25, exact_tangent=False, offset=off)
m = S.Footing(a)
if off == 0.0:
    run = S.timed_run(ops, m, m.inc0 / 2**6)
    r = run['rejected'][0]
    print('attempt t=%.5f h=%.3g' % (r['t'], r['h']))
else:  # reference: same load level, converged state, how many pairs per slave?
    run = None
for k in range(0, 6):
    if run is not None:
        S.replay_to(ops, m, run, r)
        if k:
            m.set_test(ops, fixed_k=k); m.step(ops, r['h'])
    else:
        if k: break
        m.build(ops)
        for _ in range(9): m.step(ops, 0.1)
    g = m.gaps(ops)
    npairs = [ops.ladrunoContactForce(t) / (m.kn * max(-gg, 1e-30)) for t, gg in zip(m.slaves, g)]
    print('k=%d pairs/slave %s' % (k, ' '.join('%.2f' % x for x in npairs)))
