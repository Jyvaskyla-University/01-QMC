#!/usr/bin/env bash
# Regenerate conda-linux-64.lock (exact package URLs + md5) from environment.yml.  Needs only micromamba and network.
#   MICROMAMBA=/path/to/micromamba bash scripts/make_lock.sh
# The solve is done as if the machine had glibc 2.17 so the lock is valid for CentOS 7 and for newer systems.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MM="${MICROMAMBA:-micromamba}"
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$(mktemp -d)}"; mkdir -p "$MAMBA_ROOT_PREFIX"
CONDA_OVERRIDE_GLIBC=2.17 "$MM" create -n lock -f "$HERE/environment.yml" --dry-run --json -y > "$MAMBA_ROOT_PREFIX/solve.json"
python3 - "$MAMBA_ROOT_PREFIX/solve.json" "$HERE/conda-linux-64.lock" <<'PY'
import json, sys
links = json.load(open(sys.argv[1]))["actions"]["LINK"]
with open(sys.argv[2], "w") as f:
    f.write("# Exact conda-forge package set for environment.yml (glibc-2.17 sysroot; valid on CentOS 7 and newer).\n")
    f.write("# Regenerate with scripts/make_lock.sh.  Install: micromamba create -p PREFIX -f conda-linux-64.lock\n")
    f.write("# platform: linux-64\n@EXPLICIT\n")
    for l in links:
        f.write("%s#%s\n" % (l["url"], l["md5"]))
print("wrote %s (%d packages)" % (sys.argv[2], len(links)))
PY
