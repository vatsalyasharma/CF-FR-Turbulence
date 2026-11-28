#!/usr/bin/env python3
"""Q2 (9-node quad) mesh of Kimmel's sharp 7-degree cone, axisymmetric (x along the axis, y = r), msh 2.2 ASCII.

Geometry (as Jatayu v1.5's grid G1N, the one that converged with turbulence models): the grid begins at the tip (no
axis segment ahead of it: thin cells on an axis in the free stream did not settle); the lines across are normal to the
cone; the outer boundary is a straight line at 14 degrees through the point 0.012 m above the axis 0.02 m ahead of the
tip; the cone ends at x = 1.0 m. Cells: nx along the cone (geometric from dx0 at the tip), ny across (geometric from h1
at the wall, ratio per line so that the line ends on the outer boundary).
Physical groups: inflow (the normal line at the tip, supersonic inflow), plate (the cone surface, isothermal wall; named plate for the wall-flux probe), outer (supersonic
inflow), outlet (normal line at the end of the cone, supersonic outflow), fluid.
Tip refinement (optional, tip_dx > 0): the first tip_k cells along the cone are replaced by cells growing geometrically
from tip_dx so that they end exactly at the same station; downstream of it the grid lines are those of the unrefined
mesh, so solutions there compare point by point.
    python3 make_cone_mesh.py [nx ny dx0 h1 name [tip_dx tip_k]]
Other cones (2026-11-24, DiCristina): environment CONE_DEG (default 7), OUTER_DEG (14), X_END (1.0 m) and OUT_DIR
(default: this folder); the defaults give Kimmel's meshes unchanged.
"""
import json, math, os, sys
from pathlib import Path

nx = int(sys.argv[1]) if len(sys.argv) > 1 else 120
ny = int(sys.argv[2]) if len(sys.argv) > 2 else 56
dx0 = float(sys.argv[3]) if len(sys.argv) > 3 else 3.0e-3
h1 = float(sys.argv[4]) if len(sys.argv) > 4 else 3.0e-5
name = sys.argv[5] if len(sys.argv) > 5 else 'kimmel_cone_q2'
tip_dx = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
tip_k = int(sys.argv[7]) if len(sys.argv) > 7 else 0
CONE_DEG, OUTER_DEG = float(os.environ.get('CONE_DEG', 7.0)), float(os.environ.get('OUTER_DEG', 14.0))
cone, outer = math.radians(CONE_DEG), math.radians(OUTER_DEG)
x_up, r_up, x_end = 0.02, 0.012, float(os.environ.get('X_END', 1.0))
L = x_end/math.cos(cone)                      # length of the cone surface
c, s_ = math.cos(cone), math.sin(cone)
nrm = (-s_, c)                                # unit normal of the cone surface, into the flow

def ratio(first, n, total):
    """geometric ratio q with first*(q^n - 1)/(q - 1) = total (q > 1)"""
    lo, hi = 1.0 + 1e-12, 2.0
    while first*(hi**n - 1)/(hi - 1) < total: hi *= 2
    for _ in range(200):
        q = 0.5*(lo + hi)
        if first*(q**n - 1)/(q - 1) < total: lo = q
        else: hi = q
    return 0.5*(lo + hi)

def geo(first, q, xi):
    return first*(q**xi - 1)/(q - 1)

def height(sw):
    """distance along the normal from the wall point at surface coordinate sw to the outer line"""
    t14 = math.tan(outer)
    return (r_up + x_up*t14 + sw*(c*t14 - s_))/(c + s_*t14)

qx = ratio(dx0, nx, L)
# surface coordinate of every node line (half-cell steps for the Q2 mid-nodes)
sline = [geo(dx0, qx, 0.5*I) for I in range(2*nx + 1)]
nx_base, tip = nx, None
if tip_dx > 0 and tip_k > 0:
    s_k = geo(dx0, qx, tip_k)                                  # station where the refined block ends
    d_k = geo(dx0, qx, tip_k) - geo(dx0, qx, tip_k - 1)        # unrefined cell size there
    n_tip = max(tip_k + 1, round(1 + math.log(d_k/tip_dx)/math.log((s_k - tip_dx)/(s_k - d_k))))
    q_tip = ratio(tip_dx, n_tip, s_k)
    sline = [geo(tip_dx, q_tip, 0.5*I) for I in range(2*n_tip)] + sline[2*tip_k:]
    nx = n_tip + nx_base - tip_k
    tip = dict(tip_dx_m=tip_dx, replaced_cells=tip_k, refined_cells=n_tip, refined_block_end_m=s_k, ratio_tip=q_tip,
               last_refined_cell_m=geo(tip_dx, q_tip, n_tip) - geo(tip_dx, q_tip, n_tip - 1), first_unrefined_cell_m=d_k)
nodes = {}
NI, NJ = 2*nx + 1, 2*ny + 1
for I in range(NI):
    sw = sline[I]
    H = height(sw)
    qy = ratio(h1, ny, H)
    for J in range(NJ):
        t = geo(h1, qy, 0.5*J)
        nodes[(I, J)] = (sw*c + t*nrm[0], sw*s_ + t*nrm[1])
nid = lambda I, J: 1 + J*NI + I
quads, lines = [], []
for i in range(nx):
    for j in range(ny):
        I, J = 2*i, 2*j
        quads.append([nid(I, J), nid(I+2, J), nid(I+2, J+2), nid(I, J+2),
                      nid(I+1, J), nid(I+2, J+1), nid(I+1, J+2), nid(I, J+1), nid(I+1, J+1)])
for i in range(nx):   # cone (j = 0) and outer (j = ny)
    lines.append((2, [nid(2*i, 0), nid(2*i+2, 0), nid(2*i+1, 0)]))
    lines.append((3, [nid(2*i+2, 2*ny), nid(2*i, 2*ny), nid(2*i+1, 2*ny)]))
for j in range(ny):   # inflow (i = 0) and outlet (i = nx)
    lines.append((1, [nid(0, 2*j+2), nid(0, 2*j), nid(0, 2*j+1)]))
    lines.append((4, [nid(2*nx, 2*j), nid(2*nx, 2*j+2), nid(2*nx, 2*j+1)]))
here = Path(os.environ.get('OUT_DIR', Path(__file__).resolve().parent)); here.mkdir(parents=True, exist_ok=True)
with open(here/(name + '.msh'), 'w') as f:
    f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n5\n1 1 "inflow"\n1 2 "plate"\n1 3 "outer"\n'
            '1 4 "outlet"\n2 5 "fluid"\n$EndPhysicalNames\n$Nodes\n%d\n' % (NI*NJ))
    for J in range(NJ):
        for I in range(NI):
            x, y = nodes[(I, J)]
            f.write('%d %.17g %.17g 0\n' % (nid(I, J), x, y))
    f.write('$EndNodes\n$Elements\n%d\n' % (len(lines) + len(quads)))
    k = 0
    for tag, nl in lines:
        k += 1; f.write('%d 8 2 %d %d %s\n' % (k, tag, tag, ' '.join(map(str, nl))))
    for q in quads:
        k += 1; f.write('%d 10 2 5 5 %s\n' % (k, ' '.join(map(str, q))))
    f.write('$EndElements\n')
# manifest
wall0 = nodes[(1, 0)]; first_pt = 0.5*(1 - 1/math.sqrt(3))*h1
man = dict(name=name, nx=nx, ny=ny, cells=nx*ny, nodes=NI*NJ, dx0_m=dx0, h1_m=h1, cone_half_angle_deg=CONE_DEG,
           outer_line_deg=OUTER_DEG, outer_line_point_m=[-x_up, r_up], x_end_m=x_end, surface_length_m=L,
           ratio_along=qx, last_cell_along_m=geo(dx0, qx, nx) - geo(dx0, qx, nx - 1),
           height_at_tip_m=height(0.0), height_at_end_m=height(L),
           first_solution_point_P1_wall_distance_m=first_pt)
if tip: man.update(nx_unrefined=nx_base, tip_refinement=tip)
(here/(name + '_manifest.json')).write_text(json.dumps(man, indent=2))
print(json.dumps(man, indent=2))
