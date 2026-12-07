# Functions of the time-dependent laws: EN 1992-1-1 creep and shrinkage, relaxation,
# time-dependent loss (Eq. 5.46), coded law, hereditary integral and Kelvin chain.
import keta

fck, rh, h0 = 35e6, 70.0, 0.3
print(f"Ecm = {keta.ec2.ecm(fck) / 1e9:.3f} GPa")
for t0 in (7, 28, 90):
    print(f"phi(10000, {t0:2d}) = {keta.ec2.phi(10000, t0, fck, rh=rh, h0=h0):.4f}")
for t in (28, 365, 10000):
    print(f"shrinkage at {t:5d} days (drying from day 3): "
          f"{keta.ec2.shrinkage(t, fck, rh=rh, h0=h0, cement='N', ts=3) * 1e6:8.2f} µm/m")
print(f"age-adjusted modulus (E = 34 GPa, dphi = 2, chi = 0.8): {keta.prestress.aaem_modulus(34e9, 2.0) / 1e9:.4f} GPa")
print(f"nonlinear creep factor (|sigma| = 0.6 fcm): {keta.ec2.nonlinear_creep_factor(-0.6 * 43e6, 43e6):.4f}")

# Relaxation of a strand stressed to 0.75 fpk (class 2, rho1000 = 2.5 %) and time-dependent loss
fpk = 1860e6
for th in (1000, 5e5):
    r = keta.ec2.relaxation_ratio(th, 0.75 * fpk, fpk, cls=2, rho1000=2.5)
    print(f"EC2 relaxation at {th:8.0f} h: {100 * r:.3f} % of the initial stress")
print(f"BPEL relaxation at 3000 days under 1400 MPa: "
      f"{keta.prestress.bpel_relaxation(3000, 1400e6, fprg=fpk, rho1000=2.5) / 1e6:.3f} MPa")
dp = keta.ec2.deferred_loss(eps_cs=-3e-4, Ep=195e9, d_sigma_pr=60e6, Ecm=34e9, phi=2.0, sigma_c=8e6, Ap=3e-3,
                            Ac=0.5, Ic=0.05, zcp=0.3)
print(f"time-dependent loss (Eq. 5.46): {dp / 1e6:.3f} MPa")

# Coded law: time functions of a code law
law = keta.prestress.concrete_law(keta.params.Ec2CreepLaw(fck=fck, rh=rh, h_mm=300, cement="N"))
print(f"EC2 law: E(28) = {law.E(28) / 1e9:.3f} GPa, E_ref(28) = {law.E_ref(28) / 1e9:.3f} GPa, "
      f"phi(10000, 28) = {law.phi(10000, 28):.4f}, J(10000, 28) = {law.compliance(10000, 28) * 1e12:.3f} 1/TPa")
t = keta.prestress.log_time_grid(28, dt_min=0.01, dt_max=1e4, n=60)
eps = keta.prestress.volterra_strain(law, t, [-10e6] * len(t))
print(f"constant stress -10 MPa: final strain {eps[-1] * 1e6:.2f} µm/m "
      f"(= sigma J: {-10e6 * law.compliance(t[-1], 28) * 1e6:.2f})")
R = keta.prestress.relaxation_function(law, 28.0, t)
print(f"relaxation under a unit strain imposed at 28 days: R(28) = {R[0] / 1e9:.3f} GPa, "
      f"R(10028) = {R[-1] / 1e9:.3f} GPa")
ch = keta.prestress.fit_kelvin_chain(law, 28.0)
print(f"fitted Kelvin chain: {len(ch.tau)} units, maximum deviation {100 * ch.max_rel_error:.3f} %")
