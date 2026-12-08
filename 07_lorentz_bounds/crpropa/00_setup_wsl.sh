#!/usr/bin/env bash
# Step 0 (run inside WSL Ubuntu):  bash 00_setup_wsl.sh 2>&1 | tee logs/00_setup.log
# Checks the machine, installs Miniforge (conda-forge default channel, no Anaconda ToS prompt; if no conda) and a conda env 'crp' with CRPropa from conda-forge.
set -u
cd "$(dirname "$0")"
mkdir -p logs
echo "=== $(date -Is) system"
echo "cores: $(nproc)"; free -g | head -2; df -h "$HOME" | tail -1
uname -a; (lsb_release -d 2>/dev/null || cat /etc/os-release | head -2)

echo "=== network"
for u in https://conda.anaconda.org/conda-forge/ https://conda.anaconda.org/crpropa/ https://github.com/ https://crpropa.desy.de/; do
  code=$(curl -s -o /dev/null -w '%{http_code}' --max-time 20 "$u"); echo "$u -> $code"
done

CONDA_DIR="${CONDA_DIR:-$HOME/miniforge3}"
if command -v conda >/dev/null 2>&1; then CONDA_DIR="$(conda info --base)"; fi
if [ ! -x "$CONDA_DIR/bin/conda" ]; then
  echo "=== installing Miniforge to $CONDA_DIR"
  curl -sSL -o /tmp/miniforge.sh https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh || exit 1
  bash /tmp/miniforge.sh -b -p "$CONDA_DIR" || exit 1
fi
# shellcheck disable=SC1091
source "$CONDA_DIR/etc/profile.d/conda.sh" || exit 1

if ! conda env list | grep -qE '^crp\s'; then
  echo "=== creating env crp (CRPropa from the crpropa channel, dependencies from conda-forge)"
  conda create -y -n crp -c conda-forge python=3.11 || exit 1
  conda install -y -n crp -c conda-forge crpropa::crpropa=3.3.1 numpy scipy matplotlib pandas || exit 1
fi
set +u; conda activate crp; set -u   # crpropa activate.d script reads unset CRPROPA_DATA_PATH
python - <<'EOF' | tee logs/versions.json
import json, os, platform, crpropa, numpy, scipy
info = {"python": platform.python_version(), "numpy": numpy.__version__, "scipy": scipy.__version__}
for k in ("__version__", "g_GIT_DESC"):
    v = getattr(crpropa, k, None)
    if v is not None: info["crpropa_" + k] = str(v)
try: info["crpropa_data_path"] = crpropa.getDataPath("")
except Exception as e: info["crpropa_data_path"] = repr(e)
print(json.dumps(info, indent=1))
EOF
python tests/test_liv_physics.py && python tests/test_reweighting.py && echo "=== setup OK"
