#!/usr/bin/env bash
# In the Sage Python environment: bash check_zimmermann_parallel.sh GHWS_CHECKOUT [small|half-k|sweep-s|full-bz]
set -euo pipefail
upstream=$(realpath "${1:?pass the path to the GHWs checkout}")
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../../.." && pwd)
case ${2:-small} in
    small) check=check_zimmermann_small.py ;;
    half-k) check=check_zimmermann_half_k.py ;;
    sweep-s) check=check_zimmermann_sweep_s.py ;;
    full-bz) check=compare_full_bz_shortened_gray.py ;;
    large-bz) check=compare_full_bz_large_bounded.py ;;
    *) echo 'Expected small, half-k, sweep-s, full-bz or large-bz' >&2; exit 2 ;;
esac
export PYTHONPATH="$root:$upstream${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

# Pick one allowed logical CPU per (socket, core), not two SMT siblings.
cpus=$(python - <<'PY'
import os
from pathlib import Path

seen = set()
cpus = []
for cpu in sorted(os.sched_getaffinity(0)):
    topology = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
    core = tuple((topology / field).read_text().strip()
                 for field in ('physical_package_id', 'core_id'))
    if core not in seen:
        cpus.append(cpu)
        seen.add(core)
if len(cpus) < 4:
    raise SystemExit('Need four distinct available cores for this launcher')
print(*cpus[:4])
PY
)
read -ra cores <<< "$cpus"
fields=(3 4 5 7)
pids=()
for i in "${!fields[@]}"; do
    taskset -c "${cores[i]}" python "$root/min_cw_gbd_q/tests/integration/$check" "${fields[i]}" &
    pids+=("$!")
done
status=0
for pid in "${pids[@]}"; do
    wait "$pid" || status=1
done
exit "$status"
