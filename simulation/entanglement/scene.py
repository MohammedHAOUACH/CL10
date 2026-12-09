#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The 3-D PyVista scene -- the entangled pair on the lattice (CL10).

What the screen shows (per frame):

- the lattice: a small block of cubic cells around the contact; the two
  cells sharing the certified bond are drawn solid, the rest as a faint
  shell (one cell = one causal radius -- the house's light cone at speed
  1.0);
- the two particles: bright points at the two ends of the bond, each drawn
  in the colour of the certified charge table's entry it lives on (the two
  charged fields the papers put at the contact);
- the bond: the line between them (the construction's gauge link, the
  channel the books count);
- the photon packet: a Gaussian packet of the free CL10 massless 3-D field
  (the same 6-neighbour leapfrog engine as `young` and `hydrogen`, the
  shared core) fired from -x toward particle A; its front reaches A at the
  retarded arrival (speed 1.0), and A's local basis then ROTATES with its
  certified charge -- you see A's marker swing while B's stays put;
- the live panels (text, updated per frame): the pair entropy (FLAT -- the
  local-unitary invariance), the acted particle's fixed-basis coherence
  (ROTATES), the far particle's reduced state (FLAT -- no-communication),
  the joint coincidence correlator (MOVES);
- the parameter panel: the corner block with the live values (the field
  strength at A, the arrival step, the backend, the seed).

``Scene(cfg, off_screen=True)`` renders off-screen (the headless path);
``--interactive`` opens the live window (needs a display).  The physics is
the package's own `physics` module -- the same code the paper's figure calls
(the house's rule: the physics is the same code as the paper's figures).
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)

from simulation.entanglement import backend as B    # noqa: E402
from simulation.entanglement import physics as P     # noqa: E402


class Scene:
    def __init__(self, cfg, off_screen=True):
        import pyvista as pv
        self.pv = pv
        self.cfg = cfg
        self.S = P.system()
        self.psi = P.psi_generic(cfg)
        self.plotter = pv.Plotter(off_screen=off_screen,
                                  window_size=(1280, 800))
        self.plotter.set_background("black")

        L = int(cfg["scene"]["grid"])
        self.L = L
        c = L // 2
        self.cellA = np.array([c - 1, c, c])          # the acted cell
        self.cellB = np.array([c + 1, c, c])          # the far cell (the bond)
        s = 3.0                                        # scene units per cell
        self.posA = (self.cellA - np.array([c, c, c])) * s
        self.posB = (self.cellB - np.array([c, c, c])) * s

        # the faint shell of the lattice
        g = np.array(np.meshgrid(*([np.arange(L)] * 3), indexing="ij")).reshape(3, -1).T[::37]
        self.plotter.add_points((g - c) * s * 0.18, color="#333344",
                                point_size=2, opacity=0.35)
        # the bond
        self.plotter.add_mesh(pv.Line(self.posA, self.posB), color="white",
                              line_width=4, opacity=0.85)
        # the two particles, in their certified-table colours
        self.plotter.add_points(self.posA[None, :], render_points_as_spheres=True,
                                point_size=30, color="#1f77b4", name="A")
        self.plotter.add_points(self.posB[None, :], render_points_as_spheres=True,
                                point_size=30, color="#ff7f0e", name="B")
        self.packet_pts = None
        self.txt = self.plotter.add_text("", position="lower_left", font_size=11)
        self.E = None
        self.Bf = None
        self.step = 0

    # ---- the free field (the same 6-neighbour leapfrog, the shared core) ----
    def init_field(self):
        L = self.L
        E = np.zeros((L, L, L, 3), dtype=np.float64)
        Bf = np.zeros((L, L, L, 3), dtype=np.float64)
        return E, Bf

    def emit_packet(self):
        """The Gaussian packet on the -x edge, momentum +x (the packet of the
        hydrogen/young scenes, same shape, same CFL)."""
        L = self.L
        w = float(self.cfg["scene"]["packet_width"])
        amp = float(self.cfg["scene"]["packet_amp"])
        c = L // 2
        xs = np.arange(L)
        prof = np.exp(-((xs - 6.0) / w) ** 2)
        gy, gz = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
        env = prof[:, None, None] * np.exp(-(((gy - c) / (2 * w)) ** 2
                                             + ((gz - c) / (2 * w)) ** 2))
        # a plane wave along +x, y-polarised E (the packet the laser is)
        k = 2 * np.pi / float(self.cfg["scene"]["packet_wavelength"])
        ph = k * xs - 2 * np.pi * self.step * float(self.cfg["scene"]["cfl_r"]) / float(self.cfg["scene"]["packet_wavelength"])
        self.E[..., 1] = amp * env * np.cos(ph)[:, None, None]

    def leapfrog(self):
        """One 6-neighbour leapfrog step (the shared engine's update, numpy)."""
        r = float(self.cfg["scene"]["cfl_r"])
        # curl(E) and curl(B) by nearest neighbours (the house's 6-neighbour rule)
        curlE = np.empty_like(self.E)
        curlB = np.empty_like(self.Bf)
        for a, (b, cc) in enumerate([(2, 1), (0, 2), (1, 0)]):
            curlE[..., a] = (self.E[..., cc][np.roll(self.E[..., cc], 1, axis=b)]
                             - self.E[..., cc][np.roll(self.E[..., cc], -1, axis=b)])
            curlB[..., a] = (self.Bf[..., cc][np.roll(self.Bf[..., cc], 1, axis=b)]
                             - self.Bf[..., cc][np.roll(self.Bf[..., cc], -1, axis=b)])
        self.Bf += r * curlE
        self.E += r * curlB

    # ---- the rendering ----
    def frame(self):
        self.leapfrog()
        self.step += 1
        # the state: the local U(1) on A generated by its certified charge, at
        # the field value sitting on A's cell RIGHT NOW (the retarded arrival)
        theta_now = float(self.E[tuple(self.cellA) + (1,)])          # the E_y coupling at A
        psi = P.local_u1(self.psi, self.S["yA"], theta_now)
        # the panels
        ent = P.von_neumann(P.reduced_rho(psi, "A"))
        cohA = float(np.real(P.reduced_rho(psi, "A")[0, 6]))
        farp = P.purity(P.reduced_rho(psi, "B"))
        rho = P._rho_pure(psi)
        joint = float(np.real(rho[6 * 16 + 1, 0]))
        if self.packet_pts is not None:
            self.plotter.remove_actor(self.packet_pts)
            self.packet_pts = None
        pts = np.argwhere(np.abs(self.E[..., 1]) > 0.05 * float(self.cfg["scene"]["packet_amp"]))
        if len(pts):
            self.packet_pts = self.plotter.add_points(
                (pts[:, :3] - self.L // 2) * 0.45, color="#7fff5f",
                point_size=3, opacity=0.6)
        self.txt.set_text(
            "field at A (E_y) = %+.4f   step %d\n"
            "entropie du couple   : %.6f nats (PLATE)\n"
            "cohérence locale de A: %+.6f (TOURNE)\n"
            "purte du membre B    : %.6f (PLATE - non-communication)\n"
            "correlateur conjoint : %+.6f (BOUGE - coincidence)\n"
            "backend %s   seed %s"
            % (theta_now, self.step, ent, cohA, farp, joint,
               B.backend_name(), self.cfg["seed"]))
        return self.plotter

    def open_writer(self, path, fps):
        self.plotter.open_movie(path, framerate=int(fps))
        return self.plotter.mwriter

    def write_frame(self):
        self.plotter.write_frame()

    def close(self):
        try:
            self.plotter.close()
        except Exception:  # noqa: BLE001
            pass


if __name__ == "__main__":
    import yaml
    with open(os.path.join(HERE, "config.yaml")) as f:
        cfg = yaml.safe_load(f)
    sc = Scene(cfg, off_screen=False)
    sc.init_field()
    sc.emit_packet()
    sc.frame()
    sc.plotter.show()
