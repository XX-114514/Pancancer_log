#!/usr/bin/env bash
# Pause the variant fits (SIGSTOP) until the main refit batch has finished, then resume them (SIGCONT). No work is lost.
pat="fit_one.R .*/outputs/variant[s]/"
pkill -STOP -u "$USER" -f "$pat"
echo paused $(pgrep -u "$USER" -f "$pat" | wc -l) $(date)
while ! grep -q FITS_DONE "$1/logs/run_fits.log"; do sleep 30; done
pkill -CONT -u "$USER" -f "$pat"; echo resumed $(date)
