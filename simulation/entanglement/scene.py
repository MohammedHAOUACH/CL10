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
        s = 6.0                                        # scene units per cell (markers)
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
                                point_size=44, color="#1f77b4", name="A")
        self.plotter.add_points(self.posB[None, :], render_points_as_spheres=True,
                                point_size=44, color="#ff7f0e", name="B")
        self.packet_pts = None
        self.arrowA = None
        self.arrowB = None
        self.txt = self.plotter.add_text("", position="lower_left", font_size=11)
        self.psi_f = None
        self.psi_prev = None
        self.step = 0
        self.plotter.reset_camera()
        self.plotter.camera.zoom(1.4)     # the frames are for the screen, not the wall

    def overlay(self, img):
        """PIL overlay for the frames: the legend top-left, the live panel
        bottom-left (the house's genre -- hydrogen's frame text is PIL-drawn;
        the VTK text actor does not render off-screen)."""
        from PIL import Image, ImageDraw, ImageFont

        im = Image.fromarray(img).convert("RGB")
        d = ImageDraw.Draw(im)
        font = ImageFont.truetype(
            "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf", 18)
        legend = [("#1f77b4", "BLEU   = A frappe : sa base TOURNE (charge certifiee)"),
                  ("#ff7f0e", "ORANGE = B lointain : PLAT (non-communication)"),
                  ("#ffffff", "BLANC  = la liaison (le canal certifie)"),
                  ("#7fff5f", "VERT   = le paquet du champ libre (va vers A)"),
                  ("#333344", "GRIS   = le reseau cubique (1 cellule = 1 rayon causal)"),
                  ("#1f77b4", "FLECHE bleue  = le spin de A : il TOURNE a l'arrivee"),
                  ("#ff7f0e", "FLECHE orange = le spin de B : il reste FIXE"),
                  (None,      "(fleches : orientation de la base locale, longueur fixe)")]
        y = 12
        for col, lab in legend:
            if col is not None:
                d.rectangle([12, y, 34, y + 18], fill=col)
                d.text((44, y - 2), lab, font=font, fill="white")
            else:
                d.text((12, y - 2), lab, font=font, fill="white")
            y += 26
        panel = [
            "champ en A (psi) = %+8.4f   pas %d" % (self.panel[0], self.step),
            "entropie du couple    : %.6f nats (PLATE)" % self.panel[1],
            "coherence locale de A : %+.6f (TOURNE)" % self.panel[2],
            "purete du membre B    : %.6f (PLATE)" % self.panel[3],
            "correlateur conjoint  : %+.6f (BOUGE - coincidence)" % self.panel[4],
            "backend %s   seed %s" % (B.backend_name(), self.cfg["seed"]),
        ]
        y = im.height - 26 * (len(panel) + 1)
        for line in panel:
            d.text((12, y), line, font=font, fill="white")
            y += 26
        return np.asarray(im)

    # ---- the free field (the same 6-neighbour leapfrog, the shared core) ----
    def init_field(self):
        L = self.L
        self.psi_f = np.zeros((L, L, L), dtype=np.float64)
        self.psi_prev = np.zeros((L, L, L), dtype=np.float64)
        return self.psi_f, self.psi_prev

    def emit_packet(self):
        """The Gaussian packet on the -x edge, momentum +x (the packet of the
        hydrogen/young scenes, same shape, same CFL).  The carrier is matched to
        the lattice dispersion (phi = 2 pi / lambda, omega = asin(r sin phi), the
        house's rule); psi_prev is set so the packet travels TOWARD +x (the
        initial data psi_0 and psi_t(0) = +omega sin, read through the
        three-term recurrence)."""
        import math
        L = self.L
        w = float(self.cfg["scene"]["packet_width"])
        amp = float(self.cfg["scene"]["packet_amp"])
        r = float(self.cfg["scene"]["cfl_r"])
        c = L // 2
        xs = np.arange(L)
        prof = np.exp(-((xs - 6.0) / w) ** 2)
        gy, gz = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
        env = prof[:, None, None] * np.exp(-(((gy - c) / (2 * w)) ** 2
                                             + ((gz - c) / (2 * w)) ** 2))
        phi = 2.0 * math.pi / float(self.cfg["scene"]["packet_wavelength"])
        omega = math.asin(r * math.sin(phi))          # the house dispersion
        carr = np.cos(phi * xs)[:, None, None] * env
        self.psi_f = amp * carr
        self.psi_prev = amp * (carr - omega * np.sin(phi * xs)[:, None, None] * env)

    def leapfrog(self):
        """One step of the house's discrete wave equation (the shared core, the
        same 6-neighbour Laplacian leapfrog as young and hydrogen):

            psi_{t+1} = 2 psi_t - psi_{t-1} + r^2 (sum 6 neighbours - 6 psi_t)

        with r = c dt/dx = 0.5 (the 3-D CFL is r <= 1/sqrt(3))."""
        r = float(self.cfg["scene"]["cfl_r"])
        lap = (np.roll(self.psi_f, 1, 0) + np.roll(self.psi_f, -1, 0)
               + np.roll(self.psi_f, 1, 1) + np.roll(self.psi_f, -1, 1)
               + np.roll(self.psi_f, 1, 2) + np.roll(self.psi_f, -1, 2)
               - 6.0 * self.psi_f)
        nxt = 2.0 * self.psi_f - self.psi_prev + r * r * lap
        self.psi_prev, self.psi_f = self.psi_f, nxt

    # ---- the rendering ----
    def frame(self):
        self.leapfrog()
        self.step += 1
        # the state: the local U(1) on A generated by its certified charge, at
        # the field value sitting on A's cell RIGHT NOW (the retarded arrival)
        theta_now = float(self.psi_f[tuple(self.cellA)])             # the field value at A
        psi = P.local_u1(self.psi, self.S["yA"], theta_now)
        # the panels
        ra = P.reduced_rho(psi, "A")
        rb = P.reduced_rho(psi, "B")
        ent = P.von_neumann(ra)
        cohA = float(np.real(ra[0, 6]))
        farp = P.purity(rb)
        rho = P._rho_pure(psi)
        joint = float(np.real(rho[6 * 16 + 1, 0]))
        # the panel values, kept for the frames path (deterministic, comparable)
        self.panel = (theta_now, ent, cohA, farp, joint)
        # the spin arrows: the Bloch vector of the subspace the panels watch
        # (Re, Im, population imbalance) at a FIXED display length -- the
        # direction is the information.  A's arrow swings at the arrival; B's
        # is frozen (the no-communication theorem, drawn).
        for tag, pos, vec, col in (
                ("arrowA", self.posA,
                 np.array([np.real(ra[0, 6]), np.imag(ra[0, 6]),
                           float(np.real(ra[0, 0] - ra[6, 6]))]), "#1f77b4"),
                ("arrowB", self.posB,
                 np.array([np.real(rb[0, 6]), np.imag(rb[0, 6]),
                           float(np.real(rb[0, 0] - rb[6, 6]))]), "#ff7f0e")):
            if getattr(self, tag) is not None:
                self.plotter.remove_actor(getattr(self, tag))
                setattr(self, tag, None)
            n = float(np.linalg.norm(vec))
            if n > 1e-12:
                tip = np.asarray(pos) + 8.0 * np.asarray(vec) / n
                setattr(self, tag, self.plotter.add_mesh(
                    self.pv.Line(np.asarray(pos), tip), color=col, line_width=9))
        if self.packet_pts is not None:
            self.plotter.remove_actor(self.packet_pts)
            self.packet_pts = None
        pts = np.argwhere(np.abs(self.psi_f) > 0.05 * float(self.cfg["scene"]["packet_amp"]))
        if len(pts):
            self.packet_pts = self.plotter.add_points(
                (pts[:, :3] - self.L // 2) * 0.45, color="#7fff5f",
                point_size=2, opacity=0.35)
        self.txt.set_text("lower_left",
            "field at A (psi) = %+.4f   step %d\n"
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
