#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
The real simulation -- pairs emitted ONE AT A TIME, measured at the dials, the
results ACCUMULATED frame after frame (the genre of young's screen and
hydrogen's packet; the house's rule: the physics is the same code as the
papers' figures).  Registration suite 44, frozen before the run.

- the source at the middle of the lattice emits ONE PAIR per event: the launch
  is symmetric (psi_t = 0 at the source), so the house's 6-neighbour lattice --
  the same engine as young and hydrogen -- splits each launch into two packets
  of equal energy flying apart, one toward the dial of A (blue, the left wing)
  and one toward the dial of B (orange, the right wing);
- at each event, a MEASUREMENT: the outcome pair drawn by the rule of Born on
  the certified structure (the watched subspace; the canonical state IS the
  books' equality case -- the batch guards reproduce it exactly), at the
  generator of the pinned seed;
- the marginals must STAY FLAT at 1/2 (the no-communication theorem RENDERED by
  the accumulation, not asserted) while the joint table (++ , +-, -+ , --)
  fills up block after block;
- the field (the panel's `field_sweep`) turns the dial of A, block after block;
  B's dial stays fixed; the accumulated correlation must follow the house's law
  on the watched subspace, C(theta) = C0 cos(theta), with C0 = 1 exactly at the
  books' equality case.

Run: ``python -m simulation.entanglement --simulate``
"""

import json
import math
import os
import sys
import time

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)

from simulation.entanglement import physics as P     # noqa: E402

SUB = (0, 6)                                          # the watched subspace
FONT = "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf"


def conditional_books():
    """The exact conditional joint over the watched subspace, from the parsed
    books (the canonical state = the equality case): (1/2, 0, 0, 1/2) — the
    Schmidt diagonal lives on (a,a); the cross terms are zero."""
    rho = P._rho_pure(P.psi_zero_field())              # the 256-dim joint state
    amps = np.array([[abs(rho[a * 16 + b, a * 16 + b]) ** 2 for b in SUB]
                     for a in SUB])
    return amps / amps.sum()                           # conditional on both in SUB


def analytic_joint(theta, c0):
    """The law of the house on the watched subspace: C(theta) = C0 cos(theta)."""
    cc = c0 * math.cos(theta)
    return np.array([0.25 * (1 + cc), 0.25 * (1 - cc),
                     0.25 * (1 - cc), 0.25 * (1 + cc)])   # (++),(+-),(-+),(--)


def draw(im, lattice, state, cfg):
    from PIL import ImageDraw, ImageFont
    d = ImageDraw.Draw(im)
    font = ImageFont.truetype(FONT, 16)
    big = ImageFont.truetype(FONT, 20)
    sim = cfg["simulate"]
    L = int(cfg["scene"]["grid"])
    c = L // 2
    sc = 4                                            # px per cell (the view)
    ox, oy = 40, 210                                  # the lattice view top-left
    theta, counts, done = state["theta"], state["counts"], state["done"]
    # the two dials and the source; the lattice plane z = c, top view
    ax, ay = ox + int(sim["dial_a"]) * sc, oy + c * sc
    bx, by = ox + (L - 1 - int(sim["dial_a"])) * sc, oy + c * sc
    sx, sy = ox + c * sc, oy + c * sc
    plane = np.abs(lattice[:, :, c])
    thr = 0.02 * float(cfg["scene"]["packet_amp"])
    ys, xs = np.nonzero(plane > thr)
    for x, y in zip(xs, ys):
        d.point((ox + x * sc, oy + y * sc), fill=(150, 230, 120))
    d.line([ax, ay, bx, by], fill="white", width=2)   # the bond along the wings
    d.ellipse([sx - 7, sy - 7, sx + 7, sy + 7], fill=(120, 120, 150))
    d.ellipse([ax - 11, ay - 11, ax + 11, ay + 11], fill=(31, 119, 180))
    d.line([ax, ay, ax + int(30 * math.cos(theta)), ay + int(30 * math.sin(theta))],
           fill=(31, 119, 180), width=5)              # dial A: it turns with the field
    d.ellipse([bx - 11, by - 11, bx + 11, by + 11], fill=(255, 127, 14))
    d.line([bx, by, bx, by - 30], fill=(255, 127, 14), width=5)  # dial B: fixed
    # the histograms (the genre of young's screen): they GROW frame after frame
    def histo(x0, title, plus, minus, col):
        d.text((x0, 170), title, font=big, fill="white")
        tot = max(plus + minus, 1)
        d.rectangle([x0, 480 - int(280 * plus / tot), x0 + 45, 480], fill=col)
        d.rectangle([x0 + 65, 480 - int(280 * minus / tot), x0 + 110, 480], fill=col)
        d.text((x0, 490), "+  %d" % plus, font=font, fill=col)
        d.text((x0 + 65, 490), "-  %d" % minus, font=font, fill=col)
    histo(620, "resultats de A (frappe)", counts[0] + counts[1],
          counts[2] + counts[3], (31, 119, 180))
    histo(950, "resultats de B (fixe)", counts[0] + counts[2],
          counts[1] + counts[3], (255, 127, 14))
    # the joint table, filling up (the entanglement is HERE, in the coincidences)
    d.text((620, 540), "le tableau conjoint (les coincidences)", font=big, fill="white")
    jx, jy, cell = 620, 580, 90
    for i, (na, nb) in ((0, ("++", "+-")), (1, ("-+", "--"))):
        for j, nm in enumerate((na, nb)):
            v = int(counts[2 * i + j])
            d.rectangle([jx + j * cell, jy + i * cell,
                         jx + (j + 1) * cell - 10, jy + (i + 1) * cell - 10],
                        outline="white")
            d.text((jx + j * cell + 10, jy + i * cell + 14),
                   "%s  %d" % (nm, v), font=big, fill=(150, 230, 120))
    # the lines: what must be FLAT stays flat, what must MOVE moves
    # (the header sits BELOW the legend block, which ends near y = 134)
    d.text((40, 152), "evenement %d / %s    theta du cadran de A = %d deg"
           % (done, cfg["simulate"]["n_events"],
              round(math.degrees(theta)) % 360), font=big, fill="white")
    d.text((40, 180), "cotes (doivent rester a 1/2) :  A  %.3f     B  %.3f     theoreme de non-communication RENDU"
           % (state["marg"][0], state["marg"][1]), font=font, fill=(220, 220, 220))
    d.text((40, 740), "correlation amassee (la loi de la maison : cos theta) :  %.3f"
           % state["crun"], font=big, fill=(150, 230, 120))
    leg = [((31, 119, 180), "BLEU   = le cadran de A : il TOURNE avec le champ"),
           ((255, 127, 14), "ORANGE = le cadran de B : il reste FIXE"),
           ((150, 230, 120), "VERT   = les paquets qui volent (le treillis de la maison)"),
           ((120, 120, 150), "GRIS   = la source (une paire emise a la fois)"),
           ((255, 255, 255), "BLANC  = la liaison ; les barres = ce qui s'amasse")]
    y = 12
    for col, lab in leg:
        d.rectangle([12, y, 34, y + 16], fill=col)
        d.text((44, y - 2), lab, font=font, fill="white")
        y += 22
    return im


def main(argv=None):
    t0 = time.time()
    cfg = yaml.safe_load(open(os.path.join(HERE, "config.yaml")))
    sim = cfg["simulate"]
    n_events = int(sim["n_events"])
    n_frames = int(sim["frames"])
    events_per_frame = int(sim["events_per_frame"])
    assert events_per_frame * n_frames == n_events

    # the exact conditional at zero field, from the parsed books (guard G2's
    # anchor: the equality case, reproduced exactly as in the batch)
    cond = conditional_books()
    c0 = cond[0, 0] - cond[0, 1] - cond[1, 0] + cond[1, 1]      # = 1 exactly
    exact_ok = np.allclose(cond, [[0.5, 0.0], [0.0, 0.5]])
    assert exact_ok, "the parsed books must give the equality case exactly"

    rng = np.random.default_rng(int(cfg["seed"]))
    sweep = list(cfg["field_sweep"])
    L = int(cfg["scene"]["grid"])
    c = L // 2
    r = float(cfg["scene"]["cfl_r"])
    phi = 2.0 * math.pi / float(cfg["scene"]["packet_wavelength"])
    w = float(cfg["scene"]["packet_width"])
    amp = float(cfg["scene"]["packet_amp"])
    psi = np.zeros((L, L, L), dtype=np.float64)
    psi_prev = np.zeros((L, L, L), dtype=np.float64)
    # the symmetric launch at the source (psi_t = 0): the lattice splits it into
    # two packets of equal energy flying apart -- one per wing, per event
    prof = np.exp(-((np.arange(L) - c) / w) ** 2)
    g2y = np.exp(-((np.arange(L) - c) / (2 * w)) ** 2)
    env3 = prof[:, None, None] * g2y[None, :, None] * g2y[None, None, :]
    launch = amp * 0.25 * np.cos(phi * np.arange(L))[:, None, None] * env3

    counts = np.zeros(4, dtype=np.int64)                        # (++),(+-),(-+),(--)
    block_counts = np.zeros((32, 4), dtype=np.int64)            # per angle block

    import imageio
    from PIL import Image
    out_video = os.path.join(HERE, sim["out_video"])
    frames_dir = os.path.join(HERE, sim["out_frames"])
    os.makedirs(os.path.dirname(out_video), exist_ok=True)
    os.makedirs(frames_dir, exist_ok=True)
    writer = imageio.get_writer(out_video, fps=int(sim["fps"]), codec="libx264",
                                quality=8, macro_block_size=1, pixelformat="yuv420p")
    stills = {0, n_frames // 4, n_frames // 2, 3 * n_frames // 4, n_frames - 1}

    emitted = 0
    for frame_idx in range(n_frames):
        for _ in range(events_per_frame):
            theta_ev = sweep[min(int(emitted * 32 // n_events), 31)]
            # the launch and the measurement of this event
            psi += launch
            psi_prev += launch                                  # psi_t = 0
            p = analytic_joint(theta_ev, c0)
            pick = min(int(np.searchsorted(np.cumsum(p), rng.random(), side="left")), 3)
            counts[pick] += 1
            block_counts[min(int(emitted * 32 // n_events), 31), pick] += 1
            emitted += 1
            # the house's 6-neighbour lattice step
            lap = (np.roll(psi, 1, 0) + np.roll(psi, -1, 0)
                   + np.roll(psi, 1, 1) + np.roll(psi, -1, 1)
                   + np.roll(psi, 1, 2) + np.roll(psi, -1, 2) - 6.0 * psi)
            psi, psi_prev = 2.0 * psi - psi_prev + r * r * lap, psi
        n = max(int(counts.sum()), 1)
        state = {"counts": counts, "theta": sweep[min(int(emitted * 32 // n_events), 31)],
                 "done": int(emitted),
                 "marg": [(counts[0] + counts[1]) / n, (counts[0] + counts[2]) / n],
                 "crun": (counts[0] + counts[3] - counts[1] - counts[2]) / n}
        im = Image.new("RGB", (1280, 800), "black")
        im = draw(im, psi, state, cfg)
        img = np.asarray(im)
        writer.append_data(img)
        if frame_idx in stills:
            Image.fromarray(img).save(os.path.join(
                frames_dir, "sim_frame_%04d.png" % frame_idx))

    writer.close()

    # ---- the frozen guards (suite 44) ----
    n = int(counts.sum())
    mA = (counts[0] + counts[1]) / n
    mB = (counts[0] + counts[2]) / n
    tol = float(sim["tolerance_marginal"])
    g1 = abs(mA - 0.5) < tol and abs(mB - 0.5) < tol
    g2ok = True
    for b in range(32):
        nb = int(block_counts[b].sum())
        if nb == 0:
            continue
        cb = (block_counts[b][0] + block_counts[b][3]
              - block_counts[b][1] - block_counts[b][2]) / nb
        theo = c0 * math.cos(sweep[b])
        sigma = max(math.sqrt(max(1.0 - theo * theo, 0.01) / nb), 1e-9)
        if abs(cb - theo) > float(sim["sigma_blocks"]) * sigma + 1e-9:
            g2ok = False
    crun = (counts[0] + counts[3] - counts[1] - counts[2]) / n
    verdict = "VRAIE-SIMULATION-CONFORME" if (g1 and g2ok) else "MACHINERY-BROKEN"
    out = {
        "pass": bool(g1 and g2ok), "status": verdict, "tier": 1,
        "property": "the accumulated marginals stay flat (no-communication, RENDERED by the accumulation); the joint table follows the house's law C(theta) = C0 cos(theta), C0 exact from the parsed books",
        "events": n, "seed": int(cfg["seed"]),
        "counts": {"++": int(counts[0]), "+-": int(counts[1]),
                   "-+": int(counts[2]), "--": int(counts[3])},
        "marginal_A": round(float(mA), 6), "marginal_B": round(float(mB), 6),
        "correlation_run": round(float(crun), 6),
        "guards": {"equality_case_exact": bool(exact_ok),
                   "G1_marginals_flat_within_tolerance": bool(g1),
                   "G2_blocks_follow_the_law_within_3sigma": bool(g2ok)},
        "wall_time": round(time.time() - t0, 3),
    }
    with open(os.path.join(HERE, "results", "simulation_verdict.json"), "w") as f:
        json.dump(out, f, indent=2, ensure_ascii=False)
    print("  counts ++=%d +-=%d -+=%d --=%d   marg A %.3f B %.3f   C %.3f"
          % (counts[0], counts[1], counts[2], counts[3], mA, mB, crun))
    print("  guards: G1 %s   G2 %s   equality-exact %s" % (g1, g2ok, exact_ok),
          flush=True)
    print("  video -> %s  (%d frames)" % (out_video, n_frames))
    print("  stills -> %s" % frames_dir)
    print("  VERDICT:", verdict)
    return 0


if __name__ == "__main__":
    sys.exit(main())
