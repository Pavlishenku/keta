# Sections: catalogue, parametric sections and direct properties.
import keta

for name in ("IPE300", "HEA400", "HEB1000"):
    p = keta.sections.catalog(name)
    print(f"{name:8} A = {p.A * 1e4:8.2f} cm2  Iy = {p.Iy * 1e8:10.1f} cm4  "
          f"Iz = {p.Iz * 1e8:9.1f} cm4  J = {p.J * 1e8:7.2f} cm4")

m = keta.Model()
steel = m.materials.steel()
sections = {
    "catalogue HEB 300": m.sections.catalog("heb 300"),          # case and spaces tolerated
    "rectangle 0.4 x 0.8": m.sections.rect(b=0.4, h=0.8),
    "tube 323.9 x 10": m.sections.tube(d=0.3239, t=0.010),
    "welded I 1200 x 400": m.sections.i_shape(h=1.2, b=0.4, tw=0.012, tf=0.030),
    "direct properties": m.sections.props(A=0.25, Iy=0.02, Iz=0.01, J=0.015, Avy=0.2, Avz=0.2, name="box"),
}
# the shear areas of the parametric sections are fixed when the first bar is created
# (they depend on the Poisson's ratio of the material)
n0 = m.nodes.add(0, 0, 0)
for i, s in enumerate(sections.values()):
    m.bars.add(n0, m.nodes.add(1.0, i, 0), section=s, material=steel)
for name, s in sections.items():
    print(f"{name:27} A = {s.A:.5e}  Iy = {s.Iy:.5e}  Avz = {s.Avz:.5e}  J = {s.J:.5e}")
print("shear area convention:", m.shear_areas)
