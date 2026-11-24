#!/usr/bin/env bash
# Стандартный набор визуализаций по выстрелам серии run_mu027.sh (~/fabric_kT/vizenv на 8t):
# vz_anim (скорость шара), энергии (plot_energy_all: 5 рисунков), anim2 (две стороны ткани, GIF + кадры), сводка пары.
set -u
W=${1:-$HOME/guo_mu027_proj}; MU=${2:-0.27}
PY=$HOME/fabric_kT/vizenv/bin/python; S=$W/viz_scripts
export PYTHONUTF8=1 PYTHONIOENCODING=utf-8 OMP_NUM_THREADS=1
PU=${LAW_TXT:-"закон 3 с проекцией (K = 8), без выталкивания, шаг ×0,5"}; TAG=${LAW_TAG:-law3proj}; SHORT=${LAW_SHORT:-"закон 3 с проекцией"}
for spec in "1T 73 79" "2T 144 150"; do
  set -- $spec; CFG=$1; VLO=$2; VHI=$3; D=$W/${CFG}_mu$MU; O=$W/viz_${CFG}_mu$MU; mkdir -p "$O"
  sumargs=(); verd=""
  for V in $VLO $VHI; do
    R=$(ls -d $D/mu${MU}_v$V/${CFG}_base_v$V.0_r0 2>/dev/null | head -1); [ -n "$R" ] || { echo "нет выстрела $CFG v$V"; continue; }
    name=${TAG}_mu${MU}_${CFG}_v$V
    full="$CFG base, $PU, повреждённость (разрыв при 4 %), E = 80 ГПа, μ = $MU, V0 = $V м/с"
    sumargs+=("$V=$D/mu${MU}_v$V")
    oc=$(grep -o 'outcome=[a-z_]*' "$R/shot.txt" 2>/dev/null | head -1 | cut -d= -f2)
    case $oc in not_perforated) v=НП;; perforated) v=П;; *) v="${oc:-?}";; esac; verd="${verd:+$verd, }$V $v"
    echo "== $name ($oc)"
    nice $PY $S/anim_vz.py "$R" "$O/vz_anim_$name.gif" --law "$PU, повреждённость 4 %, E = 80 ГПа" 2>&1 | tail -1
    [ "${MAIN_ONLY:-0}" = 1 ] || nice $PY $S/plot_energy_all.py "$R/energy_log.csv" "$O" --title "$full" 2>&1 | tail -1
    for f in "$O"/energy_*.png; do case $f in *_v[0-9]*.png) ;; *) mv "$f" "${f%.png}_${CFG}_v$V.png";; esac; done
    nice $PY $S/ball_defl.py "$name=$R" 2>&1 | tail -3
    nice $PY $S/anim_2side.py --run-dir "$R" --out "$O/anim2_$name.gif" --max-frames 40 --title "$full" 2>&1 | tail -2
  done
  if [ "$CFG" = 2T ]; then bx="150,500"; else bx="350,500"; fi
  SUMMARY_CFG=$CFG SUMMARY_BREAK_XLIM=$bx SUMMARY_TITLE="$CFG, $SHORT, μ = ${MU/./,}: $verd" SUMMARY_TMAX=1500 \
    nice $PY $S/summary_dt05.py "$O/summary_${CFG}_${TAG}_mu${MU}_v${VLO}_${VHI}.png" "${sumargs[@]}" 2>&1 | tail -3
  [ "${MAIN_ONLY:-0}" = 1 ] && rm -f "$O"/*_frame*.png  # владелец: только основные (сводка, анимации)
  ls -la "$O"
done
