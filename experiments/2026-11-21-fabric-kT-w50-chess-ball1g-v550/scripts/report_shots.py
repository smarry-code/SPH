#!/usr/bin/env python3
"""Визуализация выстрелов итоговой шахматной ткани для отчёта: flip и same, 14T (пробит) и 15T (не пробит).

Рисунки (каждый -- .png и .svg в --out-dir):
  chess_shot_<mode>_<k>T  -- сечение y = 0 по кадрам: бусины с |y0| < 0,3 мм (основа j = 21 и узлы утка на ней),
                             связи между ними (нить -- цвет слоя, стяжки -- чёрные), частицы шара с |y| < 0,35 мм;
  chess_shots_history     -- v_z(t), z_c(t), порванные нити и стяжки по monitor.csv для четырёх выстрелов;
  chess_shots_energy      -- баланс энергии по energy_log.csv для четырёх выстрелов.
Вызов: report_shots.py --shot flip14=КАТАЛОГ --shot flip15=... --shot same14=... --shot same15=... --out-dir DIR
"""
import argparse, csv, glob, os, re

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

from chess_fib_view import read_scene

LAYCOL = ["#8e44ad", "#2e86c1", "#d35400", "#16a085", "#c0392b", "#7f8c8d", "#b7950b", "#1abc9c"]
YSEL = 0.3e-3
NAME = {"flip": "flip", "same": "same"}
VERD = {14: "пробит", 15: "не пробит"}


def read_frame(path):
    with open(path) as f:
        head = f.readline().split()
        t = float(head[1])
        f.readline(); f.readline()
        n = int(head[5])
        P = np.loadtxt(f, max_rows=n, usecols=(3, 4, 5))
        f.readline()  # "# i j l0 ..."
        f.readline()  # "BONDS"
        B = np.loadtxt(f, usecols=(0, 1), dtype=int)
    return t, P, B.reshape(-1, 2)


def read_ball(path):
    A = np.loadtxt(path, skiprows=1, usecols=(3, 4, 5))
    return A


def frames(d):
    fs = sorted(glob.glob(os.path.join(d, "fiber_output_*.txt")))
    out = []
    for f in fs:
        with open(f) as h:
            t = float(h.readline().split()[1])
        out.append((t, f, f.replace("fiber_output_", "sph_output_")))
    return out


def shot_page(d, mode, k, times_us, out):
    X0, yarns, _ = read_scene(d)
    sub = np.full(len(X0), -1)
    for y in yarns:
        sub[y["a"]:y["b"] + 1] = y["sub"]
    sel = np.abs(X0[:, 1]) < YSEL
    fr = frames(d)
    pick = []
    for tu in times_us:
        j = int(np.argmin([abs(t * 1e6 - tu) for t, _, _ in fr]))
        if fr[j] not in pick:
            pick.append(fr[j])
    nc = 3
    nr = (len(pick) + nc - 1) // nc
    fig, axs = plt.subplots(nr, nc, figsize=(4.6 * nc, 6.2 * nr), squeeze=False)
    for ax in axs.flat[len(pick):]:
        ax.axis("off")
    for ax, (t, ff, fs) in zip(axs.flat, pick):
        _, P, B = read_frame(ff)
        m = sel[B[:, 0]] & sel[B[:, 1]]
        Bs = B[m]
        same_sub = sub[Bs[:, 0]] == sub[Bs[:, 1]]
        for flag, lw in ((True, 1.0), (False, 0.9)):
            bb = Bs[same_sub == flag]
            segs = np.stack([P[bb[:, 0]][:, [0, 2]], P[bb[:, 1]][:, [0, 2]]], 1) * 1e3
            if flag:
                cols = [LAYCOL[(s // 2) % len(LAYCOL)] for s in sub[bb[:, 0]]]
            else:
                cols = "k"
            ax.add_collection(LineCollection(segs, colors=cols, linewidths=lw, zorder=2))
        idx = np.where(sel)[0]
        ax.scatter(P[idx, 0] * 1e3, P[idx, 2] * 1e3, s=1.2, c=[LAYCOL[(s // 2) % len(LAYCOL)] for s in sub[idx]],
                   zorder=3, linewidths=0)
        if os.path.exists(fs):
            S = read_ball(fs)
            s = np.abs(S[:, 1]) < 0.35e-3
            ax.scatter(S[s, 0] * 1e3, S[s, 2] * 1e3, s=2.0, c="#7f8c8d", zorder=4, linewidths=0)
        ax.set_xlim(-15, 15)
        ax.set_ylim(-50, 8)
        ax.set_aspect("equal")
        ax.set_title("t = %.0f мкс" % (t * 1e6), fontsize=9)
        ax.set_xlabel("x, мм", fontsize=8)
        ax.set_ylabel("z, мм", fontsize=8)
        ax.tick_params(labelsize=7)
    fig.suptitle("Шахматная ткань %s, %dT — %s. Сечение y = 0: нити (цвет — слой), стяжки — чёрные, шар — серый"
                 % (NAME[mode], k, VERD[k]), fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out + ".png", dpi=120)
    fig.savefig(out + ".svg")
    plt.close(fig)
    print("записан", out, [round(p[0] * 1e6) for p in pick])


def read_csv(path, cols):
    with open(path) as f:
        r = csv.reader(f)
        h = next(r)
        ix = [h.index(c) for c in cols]
        rows = [[float(row[i]) for i in ix] for row in r if row]
    return np.array(rows)


STY = {("flip", 14): dict(color="#c0392b", ls="-"), ("flip", 15): dict(color="#2471a3", ls="-"),
       ("same", 14): dict(color="#e67e22", ls="--"), ("same", 15): dict(color="#17a589", ls="--")}


def history(shots, out):
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.5))
    for (mode, k), d in shots.items():
        M = read_csv(os.path.join(d, "monitor.csv"), ["t", "z_c", "v_z", "n_broken_v", "n_broken_h", "n_stitch_broken"])
        t = M[:, 0] * 1e6
        lab = "%s %dT (%s)" % (mode, k, VERD[k])
        st = STY[(mode, k)]
        axs[0, 0].plot(t, M[:, 2], label=lab, **st)
        axs[0, 1].plot(t, M[:, 1] * 1e3, label=lab, **st)
        axs[1, 0].plot(t, M[:, 3] + M[:, 4], label=lab, **st)
        axs[1, 1].plot(t, M[:, 5], label=lab, **st)
    for ax, yl in zip(axs.flat, ["v_z шара, м/с", "z_c центра шара, мм", "порвано нитей (о + у)", "порвано стяжек"]):
        ax.set_xlabel("t, мкс")
        ax.set_ylabel(yl)
        ax.grid(alpha=0.3)
    axs[0, 0].axhline(0, color="k", lw=0.6)
    axs[0, 0].legend(fontsize=8)
    fig.suptitle("Шахматная ткань (сдвиг 2, стяжки из нити в слоях и между слоями), шар 1 г, 550 м/с", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out + ".png", dpi=120)
    fig.savefig(out + ".svg")
    plt.close(fig)
    print("записан", out)


def energy(shots, out):
    cols = ["time", "KE_solid", "KE_fiber", "U_bond", "D_friction", "D_break", "W_p_fiber"]
    names = ["кин. энергия шара", "кин. энергия нитей", "упругая энергия связей", "трение", "разрыв связей",
             "пластика нитей"]
    fig, axs = plt.subplots(1, 4, figsize=(15, 4.2), sharey=True)
    for ax, ((mode, k), d) in zip(axs, shots.items()):
        E = read_csv(os.path.join(d, "energy_log.csv"), cols)
        t = E[:, 0] * 1e6
        for i, n in enumerate(names):
            ax.plot(t, E[:, i + 1], label=n)
        ax.set_title("%s %dT — %s" % (mode, k, VERD[k]), fontsize=9)
        ax.set_xlabel("t, мкс")
        ax.grid(alpha=0.3)
    axs[0].set_ylabel("энергия, Дж")
    axs[0].legend(fontsize=7)
    fig.suptitle("Баланс энергии выстрелов шахматной ткани (energy_log.csv), E0 = 151,25 Дж", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    fig.savefig(out + ".png", dpi=120)
    fig.savefig(out + ".svg")
    plt.close(fig)
    print("записан", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shot", action="append", required=True, help="flip14=КАТАЛОГ")
    ap.add_argument("--out-dir", default=".")
    ap.add_argument("--skip-sections", action="store_true")
    a = ap.parse_args()
    shots = {}
    for s in a.shot:
        key, d = s.split("=", 1)
        m = re.match(r"(flip|same)(\d+)", key)
        shots[(m.group(1), int(m.group(2)))] = d
    history(shots, os.path.join(a.out_dir, "chess_shots_history"))
    energy(shots, os.path.join(a.out_dir, "chess_shots_energy"))
    if not a.skip_sections:
        for (mode, k), d in shots.items():
            times = [0, 20, 40, 60, 80, 120] if k == 14 else [0, 40, 80, 120, 160, 240]
            shot_page(d, mode, k, times, os.path.join(a.out_dir, "chess_shot_%s_%dT" % (mode, k)))


if __name__ == "__main__":
    main()
