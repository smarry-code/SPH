#!/usr/bin/env bash
# Задача автозапуска guo_mu027_proj (claude-compute-8t, по разрешению владельца 2026-11-24):
# Guo 2019, закон 3 на нить-нить и нить-шар В РЕЖИМЕ ПРОЕКЦИИ (--ff/fs-contact-predictor=1, K = 8), без выталкивания,
# mu = 0,27. Сначала 1T base, пара V0 = 73 / 79, затем 2T base, пара 144 / 150; по 2 выстрела × 4 потока.
# Нить twaron_s25_dmg0.00415.fib, E = 80 ГПа, eps_break = 0,05, dt-scale 0,5, вердикт по шару,
# t_max 1,5 мс (+ продолжение до 3 мс), кадры раз в 100 мкс. В конце -- стандартные визуализации (run_viz.sh).
# Старт -- только после окончания чужой задачи ceramics_pres (владелец: «отследи его завершение»);
# дальше выстрелы ставит драйвер по ~/proj_runs/threads_free.sh (FREE >= 4).
set -u
W=${1:-$HOME/guo_mu027_proj}; MU=${2:-0.27}
# CONTACT_EXTRA -- ключи режима контакта (по умолчанию проекция); BIN -- сборка (по умолчанию W/src)
CONTACT_EXTRA=${CONTACT_EXTRA:---ff-contact-predictor=1 --fs-contact-predictor=1}
BIN=${BIN:-$W/src/build-elog/guo2019_shot}
cd "$W" || exit 1
log() { echo "$(date '+%F %T') $*" >> "$W/sweep.log"; }
if [ ! -e "$W/.waited" ]; then
  log "жду окончания ceramics_pres"
  while pgrep -f "guarded_run.sh ceramics_pres" > /dev/null; do sleep 300; done
  touch "$W/.waited"; log "ceramics_pres завершена"
fi
pair() {  # CFG VLO VHI
  local CFG=$1 VLO=$2 VHI=$3 D="$W/${1}_mu$MU"; mkdir -p "$D"
  log "$CFG, mu = $MU: пара $VLO / $VHI ($D)"
  env -u OMP_NUM_THREADS python3 "$W/window_bisect.py" --work="$D" --bin="$BIN" \
    --fib="$W/twaron_s25_dmg0.00415.fib" --fiber-E=8e10 --eps-break=0.05 --config="$CFG" --level=base \
    --contact=3 --mu="$MU" --verdict-ball --vmin="$VLO" --v-first="$VHI" --vmax="$VHI" --tol=100 --max-rounds=1 \
    --extra="--dt-scale=0.5 $CONTACT_EXTRA" --threads=4 --threads-single=4 \
    --t-max=1.5e-3 --t-max-long=3e-3 --save-t=1e-4 --energy-log=100 --checkpoint-every=20000 \
    --min-uptime=600 --slot-poll=300 --slot-verify-s=120 \
    >> "$D/driver.out" 2>&1
  local rc=$?
  log "$CFG: rc=$rc; $(grep -h 'mu = ' "$D/window.md" 2>/dev/null | tail -1)"
  return $rc
}
pair 1T 73 79;   r1=$?
pair 2T 144 150; r2=$?
bash "$(dirname "$0")/run_viz.sh" "$W" "$MU" >> "$W/viz.log" 2>&1; log "визуализации: rc=$?"
log "серия завершена, rc 1T=$r1 2T=$r2"
[ $r1 -eq 0 ] && [ $r2 -eq 0 ]
