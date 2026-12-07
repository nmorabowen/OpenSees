# #1227/#1229 diagnostic (run from the fork root: python Ladruno_files/testbed/wp260_contact_cutback/smooth2.py [arg]); see the issue comments.
import sys, types
sys.path.insert(0, 'Ladruno_files/testbed/wp260_contact_cutback')
import study as S
ops = S.load_ops('dist/bin')
for kn, flag in ((1.5e4, ['-smoothNormal']), (1.5e4, []), (1.5e6, ['-smoothNormal']), (1.5e6, [])):
    real = ops.contact
    ops.contact = lambda *a, real=real, flag=flag: real(*a, *flag)
    a = types.SimpleNamespace(nel=8, vfrac=0.5, hfrac=0.0, kn=kn, mu=0.5, dlam0=0.1, tol=1e-8, maxit=25, exact_tangent=False, offset=0.0)
    m = S.Footing(a)
    m.build(ops)
    ok = all(m.step(ops, 0.1) == 0 for _ in range(10))
    uz_f = ops.nodeDisp(m.fnode(1, 1, 0), 3)
    uz_s = ops.nodeDisp(m.snode(m.i0 + 1, m.i0 + 1, m._nz), 3)
    F = sum(ops.ladrunoContactForce(t) for t in m.slaves)
    print('kn=%g %-15s ok=%s  uz footing centre %.4e  uz soil under it %.4e  sum contact F %.1f (V=%.1f)' % (kn, flag, ok, uz_f, uz_s, F, m.V))
    ops.contact = real
