# #1227/#1229 diagnostic (run from the fork root: python Ladruno_files/testbed/wp260_contact_cutback/diag1227.py [arg]); see the issue comments.
import sys, types
sys.path.insert(0, 'Ladruno_files/testbed/wp260_contact_cutback')
import study as S
ops = S.load_ops('dist/bin')
a = types.SimpleNamespace(nb=4, kn=1e9, tend=0.06, dt0=2e-4, tol=1e-8, maxit=25, pscale=10.0, exact_tangent=False, inset=0.0)
m = S.Pound(a)
run = S.timed_run(ops, m, m.inc0 / 2**12)
r = run['rejected'][int(sys.argv[1]) if len(sys.argv) > 1 else 5]
print('attempt t=%.7f h=%.3g iters=%d' % (r['t'], r['h'], r['iters']))
print('norms', ' '.join('%.2e' % x for x in r['norms'][:12]))
for k in range(0, 9):
    S.replay_to(ops, m, run, r)
    if k:
        m.set_test(ops, fixed_k=k); rc = m.step(ops, r['h'])
    g = m.gaps(ops)
    f = [ops.ladrunoContactForce(m.tnode(0, j)) for j in range(1, 5)]
    uz = [ops.nodeDisp(m.tnode(0, j), 3) for j in range(1, 5)]
    print('k=%d gaps %s  F %s  uz_slave %s' % (k, ' '.join('%.6e' % x for x in g), ' '.join('%.4e' % x for x in f), ' '.join('%.9e' % x for x in uz)))
