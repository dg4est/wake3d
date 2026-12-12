#!/usr/bin/env python3
"""
Sets up a 2D overset case for wake3d with dg4est 2D in both groups
(input "dimension: 2"; needs a TIOGA with tioga_init_dim_):

  cylinder  group0: Cartesian off-body grid [-4,4]^2 (p4est), characteristic
                    boundaries;
            group1: unstructured annulus around a cylinder (Gmsh), slip wall
                    (with --reynolds viscous, no-slip adiabatic wall) at
                    r = 0.5 ("WALL"), overset boundary at r = 1.2 ("FARFIELD").
  vortex    group0: periodic Cartesian off-body grid [-10,10]^2;
            group1: unstructured block [-3,3]^2 whose whole boundary is overset.
            An isentropic vortex starts at the origin and convects out of the
            block (dg4est writes the error against the exact solution:
            WRK/.../analytic_solution_norm.dat). With --single, group0 alone,
            for comparison.

    python3 setup_case.py cylinder run_cyl --dg4est <dg4est source> \\
        --dg4est-lib <dir of libdg4est2d.so> --tioga-lib <dir of libtioga.so> [-p 2]
    cd run_cyl && mpiexec -n 4 <wake3d.mpi> input.wake3d

Each group runs on --np ranks (default 2).
"""
import argparse
import math
import os
import re
import sys


def write_msh(path, xy, quads, patches):
    """Gmsh 4.1 2D mesh: nodes xy, counterclockwise quadrilaterals, boundary
    patches {name: [segments]}."""
    names = list(patches)
    nphys = len(names) + 1
    with open(path, "w") as f:
        f.write("$MeshFormat\n4.1 0 8\n$EndMeshFormat\n")
        f.write("$PhysicalNames\n%d\n" % nphys)
        for k, name in enumerate(names):
            f.write('1 %d "%s"\n' % (k + 1, name))
        f.write('2 %d "FLUID"\n$EndPhysicalNames\n' % nphys)
        f.write("$Entities\n0 %d 1 0\n" % len(names))
        for k in range(len(names)):
            f.write("%d -1e3 -1e3 0 1e3 1e3 0 1 %d 0\n" % (k + 1, k + 1))
        f.write("1 -1e3 -1e3 0 1e3 1e3 0 1 %d 0\n$EndEntities\n" % nphys)
        nn = len(xy)
        f.write("$Nodes\n1 %d 1 %d\n2 1 0 %d\n" % (nn, nn, nn))
        for t in range(1, nn + 1):
            f.write("%d\n" % t)
        for x, y in xy:
            f.write("%.17g %.17g 0\n" % (x, y))
        f.write("$EndNodes\n")
        tot = len(quads) + sum(len(s) for s in patches.values())
        f.write("$Elements\n%d %d 1 %d\n" % (len(names) + 1, tot, tot))
        e = 0
        for k, name in enumerate(names):
            f.write("1 %d 1 %d\n" % (k + 1, len(patches[name])))
            for s in patches[name]:
                e += 1
                f.write("%d %d %d\n" % (e, s[0], s[1]))
        f.write("2 1 3 %d\n" % len(quads))
        for q in quads:
            e += 1
            f.write("%d %d %d %d %d\n" % (e, q[0], q[1], q[2], q[3]))
        f.write("$EndElements\n")


def annulus(path, nu, nr, r0=0.5, r1=1.2):
    nid = lambda i, k: 1 + (i % nu) + nu * k
    xy = []
    for k in range(nr + 1):
        r = r0 + (r1 - r0) * k / nr
        for i in range(nu):
            xy.append((r * math.cos(2 * math.pi * i / nu), r * math.sin(2 * math.pi * i / nu)))
    quads = [[nid(i, k), nid(i, k + 1), nid(i + 1, k + 1), nid(i + 1, k)] for k in range(nr) for i in range(nu)]
    write_msh(path, xy, quads, {"WALL": [[nid(i, 0), nid(i + 1, 0)] for i in range(nu)],
                                "FARFIELD": [[nid(i, nr), nid(i + 1, nr)] for i in range(nu)]})


def block(path, a, n):
    nid = lambda i, j: 1 + i + (n + 1) * j
    xy = [(-a + 2 * a * i / n, -a + 2 * a * j / n) for j in range(n + 1) for i in range(n + 1)]
    quads = [[nid(i, j), nid(i + 1, j), nid(i + 1, j + 1), nid(i, j + 1)] for j in range(n) for i in range(n)]
    bnd = [[nid(i, 0), nid(i + 1, 0)] for i in range(n)] + [[nid(n, j), nid(n, j + 1)] for j in range(n)] + \
          [[nid(i + 1, n), nid(i, n)] for i in range(n)] + [[nid(0, j + 1), nid(0, j)] for j in range(n)]
    write_msh(path, xy, quads, {"FARFIELD": bnd})


def dg4est_input(template, path, overrides):
    """dg4est's input template with 'key: value' lines replaced."""
    out, done = [], set()
    for line in open(template):
        m = re.match(r"^([A-Za-z_0-9]+):", line)
        if m and m.group(1) in overrides:
            out.append("%s: %s\n" % (m.group(1), overrides[m.group(1)]))
            done.add(m.group(1))
        else:
            out.append(line)
    missing = set(overrides) - done
    if missing:
        sys.exit("keys not in the dg4est template: %s" % ", ".join(sorted(missing)))
    open(path, "w").writelines(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=["cylinder", "vortex"])
    ap.add_argument("dir")
    ap.add_argument("--dg4est", required=True, help="dg4est source directory (example/input.dg4est.v3)")
    ap.add_argument("--dg4est-lib", required=True, help="directory of libdg4est2d.so")
    ap.add_argument("--tioga-lib", required=True, help="directory of libtioga.so")
    ap.add_argument("-p", type=int, default=2, help="polynomial degree (default 2)")
    ap.add_argument("--np", type=int, default=2, help="ranks per group (default 2)")
    ap.add_argument("--steps", type=int, default=None, help="time steps (cylinder 400, vortex 200)")
    ap.add_argument("--exchange", choices=["volume", "face"], default="volume",
                    help="where dg4est receives: solution points of receptor cells, or flux points of overset faces")
    ap.add_argument("--refine", type=int, default=0, help="halve the cell sizes of both grids this many times")
    ap.add_argument("--dt", type=float, default=None,
                    help="time between exchanges (cylinder 0.02, vortex 0.05); the default --steps keep the end time")
    ap.add_argument("--amr", type=int, default=0, metavar="LEVELS",
                    help="refine the background around the vortex, or where the density around the cylinder varies, "
                         "regridding every 10 steps")
    ap.add_argument("--reynolds", type=float, default=None, help="cylinder: viscous flow at this Reynolds number")
    ap.add_argument("--single", action="store_true", help="vortex: the background grid alone")
    o = ap.parse_args()
    n = 2 ** o.refine
    dt = o.dt or (0.02 if o.case == "cylinder" else 0.05)

    template = os.path.join(o.dg4est, "example", "input.dg4est.v3")
    for g in ("group0", "group1"):
        os.makedirs(os.path.join(o.dir, g), exist_ok=True)
    common = {"log_display": 5, "checkpoint_interval": 100000, "regrid_interval": 100000,
              # the template's names of these patches match "WALL"
              "es_adiabatic_wall0": "'none'", "es_isothermal_wall0": "'none'",
              "min_amr_level": 0, "max_amr_level": 0, "pdegree_min": o.p, "pdegree_max": o.p}
    if o.case == "cylinder":
        steps = o.steps or round(8.0 / dt)
        common.update({"mach": 0.2, "initial_condition": 0, "bc_initial_condition": 0, "wake3d_dt": dt,
                       "visualization_interval": 1, "flowstatistics_interval": 1, "forces_comp": 1})
        if o.reynolds:
            common.update({"iturb": 1, "reynolds_num": o.reynolds})
        dg4est_input(template, os.path.join(o.dir, "group0", "input.dg4est.v3"), dict(common, **{
            "nelem": "%d %d 1" % (32 * n, 32 * n), "domain_lo": "-4.0 -4.0 0.0", "domain_hi": "4.0 4.0 1.0",
            "periodic_flag": "0 0 0", "unstructured_flag": 0,
            "bc_xlo": 4, "bc_xhi": 4, "bc_ylo": 4, "bc_yhi": 4},
            **({"max_amr_level": o.amr, "tag0": "5 0.03"} if o.amr else {})))
        annulus(os.path.join(o.dir, "group1", "annulus.msh"), 64 * n, 12 * n)
        dg4est_input(template, os.path.join(o.dir, "group1", "input.dg4est.v3"), dict(common, **{
            "periodic_flag": "0 0 0", "unstructured_flag": 1, "unstructured_file": "annulus.msh",
            "wake3d_wbc": "'WALL'", "wake3d_obc": "'FARFIELD'",
            "slip_wall0": "'none'" if o.reynolds else "'WALL'", "no_slip_wall0": "'WALL'" if o.reynolds else "'none'",
            "characteristic0": "'FARFIELD'"}))
        groups = 2
    else:
        steps = o.steps or round(10.0 / dt)
        common.update({"mach": 0.5, "initial_condition": 1, "bc_initial_condition": 1, "wake3d_dt": dt,
                       "analytic_solution_norm": 1, "visualization_interval": 100000,
                       "flowstatistics_interval": 10})
        dg4est_input(template, os.path.join(o.dir, "group0", "input.dg4est.v3"), dict(common, **{
            "nelem": "%d %d 1" % (16 * n, 16 * n), "domain_lo": "-10.0 -10.0 0.0", "domain_hi": "10.0 10.0 1.0",
            "periodic_flag": "1 1 0", "unstructured_flag": 0},
            **({"max_amr_level": o.amr, "tag0": "3 0.02"} if o.amr else {})))
        block(os.path.join(o.dir, "group1", "block.msh"), 3.0, 8 * n)
        dg4est_input(template, os.path.join(o.dir, "group1", "input.dg4est.v3"), dict(common, **{
            "periodic_flag": "0 0 0", "unstructured_flag": 1, "unstructured_file": "block.msh",
            "wake3d_obc": "'FARFIELD'", "characteristic0": "'FARFIELD'"}))
        groups = 1 if o.single else 2

    lines = ["dimension: 2", "regrid_interval: %d" % (10 if o.amr else -1), "plot_interval: %d" % (steps if o.case == "vortex" else 100),
             "restart_counter: 0", "ncyc: 1", "atm_group: -1", "off_body_group: 0",
             "number_time_steps: %d" % steps, "overset_stat_output: 1",
             "overset_exchange: %s" % o.exchange,
             "tioga_so_file: %s" % os.path.join(os.path.abspath(o.tioga_lib), "libtioga.so"),
             "number_solver_so_files: 1",
             "so0: %s" % os.path.join(os.path.abspath(o.dg4est_lib), "libdg4est2d.so"),
             "number_groups: %d" % groups]
    for g in range(groups):
        lines += ["group%d: 0 %d" % (g, o.np), "receptor_only%d: 0" % g]
    open(os.path.join(o.dir, "input.wake3d"), "w").write("\n".join(lines) + "\n")
    print("%s case in %s: run with %d ranks" % (o.case, o.dir, groups * o.np))


if __name__ == "__main__":
    main()
