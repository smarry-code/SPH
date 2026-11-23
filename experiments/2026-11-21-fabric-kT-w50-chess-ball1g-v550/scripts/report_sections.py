#!/usr/bin/env python3
"""Сечения шахматной ткани для отчёта (report/report.md): flip и same по сгенерированным сценам 4T.

Ткань итоговой серии: кусочки 7 x 7 (ядро 5 x 5), сдвиг раскройки 2 у нечётных слоёв, стяжки в слоях и между
слоями (--chess-shift=2 --chess-through, стяжки из материала нити). Сечение плоскостью y = 0 (основа j = 21) и
y = 1,18 мм (j = 22); цвет -- слой (лицевой подслой насыщенный, тыльный -- светлый), утки -- круги,
стяжки в слое -- красные, между слоями -- чёрные. Шар D = 6,253 мм показан над тканью для масштаба.

Вызов: report_sections.py --scene flip=КАТАЛОГ --scene same=КАТАЛОГ --out ИМЯ  (пишет ИМЯ.svg и ИМЯ.png)
"""
import argparse

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from chess_fib_view import read_scene, coord, tube, D_

LAYCOL = ["#8e44ad", "#2e86c1", "#d35400", "#16a085"]
TITLE = {"flip": "flip — у следующего слоя доска инвертирована", "same": "same — у всех слоёв одна доска"}
XL = (-12.0, 12.0)


def light(c, f=0.45):
    c = np.array(matplotlib.colors.to_rgb(c))
    return tuple(c + (1 - c) * f)


def draw(ax, X, yarns, bonds, j):
    yj = coord(j)
    sub_of = np.full(len(X), -1)
    for y in yarns:
        sub_of[y["a"]:y["b"] + 1] = y["sub"]
    for y in yarns:
        seg = X[y["a"]:y["b"] + 1]
        k, back = divmod(y["sub"], 2)
        col = LAYCOL[k % len(LAYCOL)]
        col = light(col) if back else col
        if y["dir"] == "x" and y["idx"] == j:
            m = (seg[:, 0] * 1e3 > XL[0] - 2) & (seg[:, 0] * 1e3 < XL[1] + 2)
            if m.sum() >= 2:
                ax.fill(*tube(seg[m, 0] * 1e3, seg[m, 2] * 1e3, D_ / 2 * 1e3), fc=col, ec="k", lw=0.3, zorder=2)
        elif y["dir"] == "y":
            i = np.argmin(np.abs(seg[:, 1] - yj))
            if abs(seg[i, 1] - yj) < 1e-7 and XL[0] - 1 < seg[i, 0] * 1e3 < XL[1] + 1:
                ax.add_patch(Circle((seg[i, 0] * 1e3, seg[i, 2] * 1e3), D_ / 2 * 1e3, fc=col, ec="k", lw=0.3,
                                    zorder=4))
    n_in = n_th = 0
    for a, b in bonds:
        if abs(X[a, 1] - yj) < 1e-7 and XL[0] < X[a, 0] * 1e3 < XL[1]:
            sa, sb = sorted((sub_of[a], sub_of[b]))
            through = sa % 2 == 1  # тыльный подслой слоя k -> лицевой слоя k + 1
            n_th += through
            n_in += not through
            ax.plot([X[a, 0] * 1e3, X[b, 0] * 1e3], [X[a, 2] * 1e3, X[b, 2] * 1e3],
                    color="k" if through else "#e74c3c", lw=1.6, zorder=5)
    zt = X[:, 2].max() * 1e3
    ax.add_patch(Circle((0.0, zt + 0.5 + 6.253 / 2), 6.253 / 2, fc="#bdc3c7", ec="k", lw=0.6, zorder=1))
    ax.set_xlim(*XL)
    ax.set_ylim(X[:, 2].min() * 1e3 - 0.6, zt + 3.4)
    ax.set_aspect("equal")
    ax.set_xlabel("x, мм")
    ax.set_ylabel("z, мм")
    return n_in, n_th


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scene", action="append", required=True, help="режим=каталог сцены")
    ap.add_argument("--out", default="chess_report_sections")
    ap.add_argument("--rows", default="21,22", help="номера основ сечения")
    a = ap.parse_args()
    js = [int(s) for s in a.rows.split(",")]
    sc = [s.split("=", 1) for s in a.scene]
    fig, axs = plt.subplots(len(js), len(sc), figsize=(6.6 * len(sc), 3.5 * len(js) + 0.9), squeeze=False)
    for c, (mode, d) in enumerate(sc):
        X, yarns, bonds = read_scene(d)
        for r, j in enumerate(js):
            n_in, n_th = draw(axs[r][c], X, yarns, bonds, j)
            axs[r][c].set_title("%s\nсечение y = %.2f мм (основа j = %d)" % (TITLE[mode], coord(j) * 1e3, j),
                                fontsize=9)
            if r < len(js) - 1:
                axs[r][c].set_xlabel("")
            print(mode, j, "стяжек в сечении: в слоях", n_in, "между слоями", n_th)
    h = [Patch(fc=LAYCOL[k], ec="k", label="слой %d, лицевой подслой" % (k + 1)) for k in range(4)]
    h += [Patch(fc=light(LAYCOL[0]), ec="k", label="тыльный подслой (светлее)"),
          Line2D([], [], color="#e74c3c", lw=1.6, label="стяжка в слое"),
          Line2D([], [], color="k", lw=1.6, label="стяжка между слоями"),
          Patch(fc="#bdc3c7", ec="k", label="шар D = 6,253 мм")]
    fig.legend(handles=h, loc="lower center", ncol=4, fontsize=8, frameon=False)
    fig.suptitle("Шахматная ткань 4T: кусочки 7 × 7 (ядро 5 × 5), сдвиг раскройки 2 у чётных по счёту слоёв, "
                 "стяжки из материала нити", fontsize=10)
    fig.tight_layout(rect=(0, 0.09, 1, 0.95))
    fig.savefig(a.out + ".svg")
    fig.savefig(a.out + ".png", dpi=130)
    print("записаны", a.out + ".svg", a.out + ".png")


if __name__ == "__main__":
    main()
