#!/usr/bin/env bash
# Задача автозапуска guo_mu027_push (claude-compute-8t, слово владельца 2026-11-24, «вариант 3»):
# то же, что run_mu027.sh (1T 73/79 -> 2T 144/150, mu = 0,27, та же сборка), но контакт -- закон 3
# С ВЫТАЛКИВАНИЕМ (--impulse-push-tau=5e-7, глубина 0,1, γ = 1, как в серии 2026-11-08) вместо проекции.
# Цель -- отделить вклад проекции в расхождение со статьёй.
set -u
W=${1:-$HOME/guo_mu027_push}; MU=${2:-0.27}
export CONTACT_EXTRA="--impulse-push-tau=5e-7"
export BIN=$HOME/guo_mu027_proj/src/build-elog/guo2019_shot
export MAIN_ONLY=1 LAW_TAG=law3push LAW_SHORT="закон 3 + выталкивание τ = 0,5 мкс" \
       LAW_TXT="закон 3 + выталкивание τ = 0,5 мкс, шаг ×0,5"
touch "$W/.waited"
exec bash "$W/run_mu027.sh" "$W" "$MU"
