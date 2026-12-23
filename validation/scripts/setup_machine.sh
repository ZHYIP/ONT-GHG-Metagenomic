#!/usr/bin/env bash
# Prepare a fresh Linux x86_64 machine for the scripts in validation/: tools, gene databases, KOfam truth profiles.
#
# usage: setup_machine.sh <dir> [cpus]        then: source <dir>/activate.sh
# Needs curl, git, gzip, python3, java 17 or later (for Nextflow), about 8 GB of disk, and github.com, conda.anaconda.org,
# pypi.org and www.genome.jp. A step is skipped when its output exists, so a stopped run can be started again.
#
# Versions and md5s are those behind the results of docs/validation_status.md since 2026-12-22. A file with another md5 stops
# the script, because results made with it could not be compared. KOfam is the release of 2026-11-30; its profiles are
# downloaded, not kept in this repository.
set -euo pipefail
D="$(mkdir -p "${1:?usage: setup_machine.sh <dir> [cpus]}" && cd "$1" && pwd)"; CPUS="${2:-4}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
mkdir -p "$D"/{bin,db,src,log} "$D/kofam/profiles"
KOS=(K00368 K00376 K00399 K04561 K10944 K15864 K28504)      # nirK nosZ mcrA norB pmoA nirS amoA
check() { local m; m=$(md5sum "$1" | cut -d' ' -f1); [[ "$m" == "$2" ]] || { echo "$1 has md5 $m, expected $2" >&2; return 1; }; }

tools() {
  local mm="$D/bin/micromamba" gh=https://github.com
  [[ -x "$mm" ]] || { curl -fsSL --retry 5 -o "$mm.tmp" $gh/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64
    chmod +x "$mm.tmp"; mv "$mm.tmp" "$mm"; }
  [[ -x "$D/bin/nextflow" ]] || { curl -fsSL --retry 5 -o "$D/bin/nf.tmp" $gh/nextflow-io/nextflow/releases/download/v25.10.0/nextflow-25.10.0-dist
    chmod +x "$D/bin/nf.tmp"; mv "$D/bin/nf.tmp" "$D/bin/nextflow"; }
  export MAMBA_ROOT_PREFIX="$D/mamba"
  local c=(-c conda-forge -c bioconda)
  [[ -e "$D/env/ready" ]] || { "$mm" create -y -q -p "$D/env" -f "$ROOT/tests/environment.yml"
    "$D/env/bin/python3" -m pip install -q pyrodigal==3.7.1; touch "$D/env/ready"; }
  [[ -e "$D/rasusa/ready" ]] || { "$mm" create -y -q -p "$D/rasusa" "${c[@]}" rasusa=5.1.1; touch "$D/rasusa/ready"; }
  [[ -e "$D/sim/ready" ]] || { "$mm" create -y -q -p "$D/sim" "${c[@]}" python=3.11 badread=0.6.0; touch "$D/sim/ready"; }
}

databases() {      # NCyc_100 and MCycDB_2021 as their authors publish them, joined for the pipeline
  local r
  for r in ncyc mcycdb; do
    [[ -d "$D/src/$r/.git" ]] || GIT_LFS_SKIP_SMUDGE=1 git clone -q --depth 1 "https://github.com/qichao1984/$r" "$D/src/$r"
  done
  cd "$D/db"
  [[ -s ncyc.faa ]] || { gzip -dc ../src/ncyc/data/NCyc_100.faa.gz > ncyc.tmp; mv ncyc.tmp ncyc.faa; }
  # MCycDB comes as a split zip that unzip refuses even after `zip -s 0`: inflate its single member and check its CRC
  [[ -s mcyc.faa ]] || { python3 -I - ../src/mcycdb/MCycDB_2021.z0? ../src/mcycdb/MCycDB_2021.zip mcyc.tmp <<'PY'
import struct, sys, zlib
data = b"".join(open(p, "rb").read() for p in sys.argv[1:-1])
cd = data.rfind(b"PK\x01\x02"); crc, csize, usize = struct.unpack("<III", data[cd + 16:cd + 28])
h = data.find(b"PK\x03\x04"); n, e = struct.unpack("<HH", data[h + 26:h + 30]); start = h + 30 + n + e
out = zlib.decompressobj(-15).decompress(data[start:start + csize])
if len(out) != usize or zlib.crc32(out) != crc: sys.exit("MCycDB_2021: the split zip is damaged")
open(sys.argv[-1], "wb").write(out)
PY
    mv mcyc.tmp mcyc.faa; }
  check ncyc.faa d263856885163e8a8580d79417be3fb7; check mcyc.faa f619f42ef20ab69ab4c012e0d40de599
  cp ../src/ncyc/data/id2gene.map ncyc.map; cp ../src/mcycdb/id2gene.map mcyc.map
  cat ncyc.map mcyc.map > id2gene.map; check id2gene.map bc21b34bf064c2455bd58b1d1b9271df
  [[ -s ghg_markers.dmnd ]] || { cat ncyc.faa mcyc.faa > both.faa
    "$D/env/bin/diamond" makedb --in both.faa --db new --threads "$CPUS" --quiet; rm both.faa; mv new.dmnd ghg_markers.dmnd; }
  check ghg_markers.dmnd c895ecfeb3821eeb6490fd24287fa0e3
}

kofam() {          # the seven truth profiles and their thresholds; the archive (1.6 GB) is deleted again
  local url=https://www.genome.jp/ftp/db/kofam; cd "$D/kofam"
  [[ -s ko_list ]] || { curl -fsS --retry 5 "$url/ko_list.gz" | gzip -dc > all.tmp
    { head -1 all.tmp; grep -E "^($(IFS='|'; echo "${KOS[*]}"))[[:space:]]" all.tmp | sort; } > ko_list; rm all.tmp; }
  [[ "$(find profiles -name '*.hmm' | wc -l)" == ${#KOS[@]} ]] || python3 -I - "$url/profiles.tar.gz" "${KOS[@]}" <<'PY'
import os, re, subprocess, sys, tarfile, time
from concurrent.futures import ThreadPoolExecutor
url, want = sys.argv[1], {k + ".hmm" for k in sys.argv[2:]}
head = subprocess.run(["curl", "-fsSI", "--retry", "5", url], capture_output=True, text=True, check=True).stdout
size, C = int(re.search(r"(?im)^content-length: *(\d+)", head)[1]), 32 << 20
fd = os.open("profiles.tar.gz", os.O_RDWR | os.O_CREAT | os.O_TRUNC)
def part(a):
    b = min(a + C, size) - 1
    for _ in range(12):
        r = subprocess.run(["curl", "-fsS", "--max-time", "300", "-r", f"{a}-{b}", url], capture_output=True)
        if len(r.stdout) == b - a + 1: return os.pwrite(fd, r.stdout, a)
        time.sleep(5)
    raise SystemExit(f"KOfam download failed at byte {a}")
with ThreadPoolExecutor(4) as ex: list(ex.map(part, range(0, size, C)))
with tarfile.open("profiles.tar.gz") as t:
    for m in t:
        b = os.path.basename(m.name)
        if m.isfile() and b in want:
            open(f"profiles/{b}", "wb").write(t.extractfile(m).read()); want.discard(b)
            if not want: break
os.unlink("profiles.tar.gz")
if want: raise SystemExit(f"not in this KOfam release: {sorted(want)}")
PY
  md5sum -c --quiet - <<'MD5' || { echo "KOfam has changed since the release of 2026-11-30: the truth would not be the same" >&2; return 1; }
07bc9807da2f749454f0036027d2fccf  profiles/K00368.hmm
f9e870450bf377321b0c7ec139e57830  profiles/K00376.hmm
798f9f94389c5298ac26804b85be6f74  profiles/K00399.hmm
8eab3bfa2c63cbf34d05f5312316d81f  profiles/K04561.hmm
a2f1e1606845c5ae53d2d09d9fbb0a69  profiles/K10944.hmm
6f250410369d76a66be0c28f45185e03  profiles/K15864.hmm
7bccb3a0b92518f8f14d2c8a628e01b0  profiles/K28504.hmm
13c6359bbb5744b574584033b5db4240  ko_list
MD5
}

# Tools first (makedb needs DIAMOND), KOfam next to them. Each part runs as a background job, so that `set -e` holds inside it.
trap 'kill $(jobs -p) 2> /dev/null || true' EXIT
finish() { wait "$2" || { tail -5 "$D/log/$1.log" >&2; echo "$1 failed, see $D/log/$1.log" >&2; exit 1; }; echo "$1 ready"; }
kofam > "$D/log/kofam.log" 2>&1 & K=$!
tools > "$D/log/tools.log" 2>&1 & finish tools $!
databases > "$D/log/databases.log" 2>&1 & finish databases $!
finish kofam $K

cat > "$D/activate.sh" <<EOF
export PATH=$D/env/bin:$D/bin:$D/rasusa/bin:$D/sim/bin:\$PATH NXF_HOME=$D/nxf NXF_OFFLINE=true
export GHG_DMND=$D/db/ghg_markers.dmnd GHG_ID2GENE=$D/db/id2gene.map
export KOFAM_PROFILES=$D/kofam/profiles KOFAM_KO_LIST=$D/kofam/ko_list PYRODIGAL_PY=$D/env/bin/python3
export NCYC_FAA=$D/db/ncyc.faa MCYC_FAA=$D/db/mcyc.faa NCYC_MAP=$D/db/ncyc.map MCYC_MAP=$D/db/mcyc.map
EOF
echo "ready: source $D/activate.sh"
