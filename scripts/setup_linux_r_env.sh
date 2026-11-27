#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
env_root="${repo_root}/.r-local"
prefix="${env_root}/ubuntu-r"
deb_dir="${env_root}/debs"
pkg_file="${env_root}/apt-packages.txt"
bin_dir="${env_root}/bin"

mkdir -p "${prefix}" "${deb_dir}" "${bin_dir}"

base_packages=(
  build-essential
  gfortran
  git
  cmake
  pkg-config
  ca-certificates
  libcurl4-openssl-dev
  libssl-dev
  libxml2-dev
  libgit2-dev
  libfontconfig1-dev
  libfreetype6-dev
  libfribidi-dev
  libharfbuzz-dev
  libjpeg-dev
  libpng-dev
  libtiff-dev
  r-base-core
  r-base-dev
  r-recommended
  r-cran-biocmanager
  r-cran-data.table
  r-cran-yaml
  r-cran-jsonlite
  r-cran-readr
  r-cran-readxl
  r-cran-shiny
  r-cran-dt
  r-cran-ggplot2
  r-cran-ggrepel
  r-cran-here
  r-cran-igraph
  r-cran-minpack.lm
  r-cran-plotly
  r-cran-tidyverse
  r-cran-seqinr
  r-cran-remotes
  r-cran-devtools
  r-cran-foreach
  r-cran-abind
  r-cran-ape
  r-cran-bh
  r-cran-dosnow
  r-cran-expm
  r-cran-filelock
  r-cran-fitdistrplus
  r-cran-formatr
  r-cran-futile.logger
  r-cran-gmp
  r-cran-lambda.r
  r-cran-phytools
  r-cran-pracma
  r-cran-rjson
  r-cran-rmpfr
  r-cran-reshape
  r-cran-reshape2
  r-cran-restfulr
  r-cran-snow
  r-cran-statmod
  r-cran-viridis
  r-cran-xml
  r-cran-glmnet
  r-cran-ranger
  r-cran-kernlab
  r-bioc-biostrings
  r-bioc-annotationdbi
  r-bioc-go.db
  r-bioc-gosemsim
  r-bioc-annotationfilter
  r-bioc-biocfilecache
  r-bioc-biocio
  r-bioc-biocparallel
  r-bioc-biomart
  r-bioc-delayedarray
  r-bioc-ensembldb
  r-bioc-genomicalignments
  r-bioc-genomicfeatures
  r-bioc-limma
  r-bioc-preprocesscore
  r-bioc-qvalue
  r-bioc-rhtslib
  r-bioc-rsamtools
  r-bioc-rtracklayer
  r-bioc-summarizedexperiment
)

apt-cache depends \
  --recurse \
  --no-recommends \
  --no-suggests \
  --no-conflicts \
  --no-breaks \
  --no-replaces \
  --no-enhances \
  "${base_packages[@]}" \
  2>/dev/null |
  awk '/^[[:alnum:]][[:alnum:].+-]+$/ {print}' |
  sort -u > "${pkg_file}"

echo "Downloading $(wc -l < "${pkg_file}") Ubuntu packages into ${deb_dir}"
(
  cd "${deb_dir}"
  xargs -a "${pkg_file}" -r apt-get download
)

echo "Extracting packages into ${prefix}"
find "${deb_dir}" -maxdepth 1 -name '*.deb' -print0 |
  sort -z |
  xargs -0 -I{} dpkg-deb -x "{}" "${prefix}"

echo "Localizing Debian R configuration files"
r_home="${prefix}/usr/lib/R"
for name in Makeconf Renviron.site Rprofile.site ldpaths repositories; do
  if [[ -f "${prefix}/etc/R/${name}" ]]; then
    rm -f "${r_home}/etc/${name}"
    cp "${prefix}/etc/R/${name}" "${r_home}/etc/${name}"
  fi
done
if [[ -f "${r_home}/etc/Renviron.ucf" ]]; then
  rm -f "${r_home}/etc/Renviron"
  cp "${r_home}/etc/Renviron.ucf" "${r_home}/etc/Renviron"
fi

cat > "${r_home}/etc/ldpaths" <<'EOF'
local_prefix="$(cd "${R_HOME}/../../.." && pwd)"
local_lib="${local_prefix}/usr/lib"
local_arch_lib="${local_lib}/x86_64-linux-gnu"
local_blas="${local_arch_lib}/blas"
local_lapack="${local_arch_lib}/lapack"
: ${JAVA_HOME=${local_prefix}/usr/lib/jvm/default-java}
: ${R_JAVA_LD_LIBRARY_PATH=${JAVA_HOME}/lib/server}
R_LD_LIBRARY_PATH="${R_HOME}/lib:${local_blas}:${local_lapack}:${local_arch_lib}:${local_lib}:${local_prefix}/usr/lib64"
if test -n "${R_JAVA_LD_LIBRARY_PATH}"; then
  R_LD_LIBRARY_PATH="${R_LD_LIBRARY_PATH}:${R_JAVA_LD_LIBRARY_PATH}"
fi
if test -z "${LD_LIBRARY_PATH}"; then
  LD_LIBRARY_PATH="${R_LD_LIBRARY_PATH}"
else
  LD_LIBRARY_PATH="${R_LD_LIBRARY_PATH}:${LD_LIBRARY_PATH}"
fi
export LD_LIBRARY_PATH
EOF

cat > "${env_root}/activate" <<'EOF'
#!/usr/bin/env bash
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
export R_LOCAL_ROOT="${repo_root}/.r-local"
export R_HOME="${R_LOCAL_ROOT}/ubuntu-r/usr/lib/R"
export R_LIBS_USER="${R_LOCAL_ROOT}/R/library"
export R_SHARE_DIR="${R_LOCAL_ROOT}/ubuntu-r/usr/share/R/share"
export R_INCLUDE_DIR="${R_LOCAL_ROOT}/ubuntu-r/usr/share/R/include"
export R_DOC_DIR="${R_LOCAL_ROOT}/ubuntu-r/usr/share/R/doc"
export PATH="${R_LOCAL_ROOT}/bin:${R_LOCAL_ROOT}/ubuntu-r/usr/bin:${PATH}"
export LD_LIBRARY_PATH="${R_HOME}/lib:${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu/blas:${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu/lapack:${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu:${R_LOCAL_ROOT}/ubuntu-r/usr/lib:${R_LOCAL_ROOT}/ubuntu-r/usr/lib64:${LD_LIBRARY_PATH:-}"
export LIBRARY_PATH="${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu/blas:${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu/lapack:${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu:${R_LOCAL_ROOT}/ubuntu-r/usr/lib:${LIBRARY_PATH:-}"
export CPATH="${R_LOCAL_ROOT}/ubuntu-r/usr/include:${R_LOCAL_ROOT}/ubuntu-r/usr/include/x86_64-linux-gnu:${CPATH:-}"
export PKG_CONFIG_PATH="${R_LOCAL_ROOT}/ubuntu-r/usr/lib/x86_64-linux-gnu/pkgconfig:${R_LOCAL_ROOT}/ubuntu-r/usr/lib/pkgconfig:${R_LOCAL_ROOT}/ubuntu-r/usr/share/pkgconfig:${PKG_CONFIG_PATH:-}"
mkdir -p "${R_LIBS_USER}"
EOF
chmod +x "${env_root}/activate"

cat > "${bin_dir}/R" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${repo_root}/.r-local/activate"
if [[ "${1:-}" == "RHOME" || "${1:-}" == "--print-home" ]]; then
  echo "${R_HOME}"
  exit 0
fi
exec "${R_HOME}/bin/R" "$@"
EOF
chmod +x "${bin_dir}/R"

cat > "${bin_dir}/Rscript" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${repo_root}/.r-local/activate"

if [[ $# -gt 0 && ( "$1" == "--version" || "$1" == "-v" ) ]]; then
  "${R_HOME}/bin/exec/R" --version | head -1 | sed 's/^R version /Rscript (R) version /'
  exit 0
fi

r_opts=(--no-echo --no-restore)
exprs=()
script=""
script_args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -e)
      if [[ $# -lt 2 ]]; then
        echo "Rscript: option -e requires an argument" >&2
        exit 1
      fi
      exprs+=(-e "$2")
      shift 2
      ;;
    -e*)
      exprs+=(-e "${1#-e}")
      shift
      ;;
    --vanilla|--default-packages=*|--encoding=*|--verbose|--no-environ|--no-site-file|--no-init-file)
      r_opts+=("$1")
      shift
      ;;
    --)
      shift
      script_args+=("$@")
      break
      ;;
    -*)
      r_opts+=("$1")
      shift
      ;;
    *)
      script="$1"
      shift
      script_args+=("$@")
      break
      ;;
  esac
done

if [[ ${#exprs[@]} -gt 0 ]]; then
  exec "${R_HOME}/bin/exec/R" "${r_opts[@]}" "${exprs[@]}" --args "${script_args[@]}"
fi

if [[ -z "${script}" ]]; then
  exec "${R_HOME}/bin/exec/R" "${r_opts[@]}"
fi

exec "${R_HOME}/bin/exec/R" "${r_opts[@]}" --file="${script}" --args "${script_args[@]}"
EOF
chmod +x "${bin_dir}/Rscript"

for wrapper in "${prefix}/usr/bin/R" "${r_home}/bin/R"; do
  cat > "${wrapper}" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
if [[ -z "${R_HOME:-}" ]]; then
  self="$(readlink -f "$0")"
  if [[ "${self}" == */usr/bin/R ]]; then
    prefix="$(cd "$(dirname "${self}")/.." && pwd)"
    export R_HOME="${prefix}/lib/R"
  else
    export R_HOME="$(cd "$(dirname "${self}")/.." && pwd)"
  fi
fi
export R_SHARE_DIR="${R_SHARE_DIR:-$(cd "${R_HOME}/../.." && pwd)/share/R/share}"
export R_INCLUDE_DIR="${R_INCLUDE_DIR:-$(cd "${R_HOME}/../.." && pwd)/share/R/include}"
export R_DOC_DIR="${R_DOC_DIR:-$(cd "${R_HOME}/../.." && pwd)/share/R/doc}"
if [[ "${1:-}" == "RHOME" || "${1:-}" == "--print-home" ]]; then
  echo "${R_HOME}"
  exit 0
fi
if [[ "${1:-}" == "CMD" ]]; then
  shift
  export R_ARCH="${R_ARCH:-}"
  # shellcheck source=/dev/null
  source "${R_HOME}/etc${R_ARCH}/ldpaths"
  exec sh "${R_HOME}/bin/Rcmd" "$@"
fi
export R_ARCH="${R_ARCH:-}"
# shellcheck source=/dev/null
source "${R_HOME}/etc${R_ARCH}/ldpaths"
exec "${R_HOME}/bin/exec${R_ARCH}/R" "$@"
EOF
  chmod +x "${wrapper}"
done

for wrapper in "${prefix}/usr/bin/Rscript" "${r_home}/bin/Rscript"; do
  cat > "${wrapper}" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
if [[ -z "${R_HOME:-}" ]]; then
  self="$(readlink -f "$0")"
  if [[ "${self}" == */usr/bin/Rscript ]]; then
    prefix="$(cd "$(dirname "${self}")/.." && pwd)"
    export R_HOME="${prefix}/lib/R"
  else
    export R_HOME="$(cd "$(dirname "${self}")/.." && pwd)"
  fi
fi
export R_SHARE_DIR="${R_SHARE_DIR:-$(cd "${R_HOME}/../.." && pwd)/share/R/share}"
export R_INCLUDE_DIR="${R_INCLUDE_DIR:-$(cd "${R_HOME}/../.." && pwd)/share/R/include}"
export R_DOC_DIR="${R_DOC_DIR:-$(cd "${R_HOME}/../.." && pwd)/share/R/doc}"
export R_ARCH="${R_ARCH:-}"
# shellcheck source=/dev/null
source "${R_HOME}/etc${R_ARCH}/ldpaths"

if [[ $# -gt 0 && ( "$1" == "--version" || "$1" == "-v" ) ]]; then
  "${R_HOME}/bin/exec${R_ARCH}/R" --version | head -1 | sed 's/^R version /Rscript (R) version /'
  exit 0
fi

r_opts=(--no-echo --no-restore)
exprs=()
script=""
script_args=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    -e)
      if [[ $# -lt 2 ]]; then
        echo "Rscript: option -e requires an argument" >&2
        exit 1
      fi
      exprs+=(-e "$2")
      shift 2
      ;;
    -e*)
      exprs+=(-e "${1#-e}")
      shift
      ;;
    --vanilla|--default-packages=*|--encoding=*|--verbose|--no-environ|--no-site-file|--no-init-file)
      r_opts+=("$1")
      shift
      ;;
    --)
      shift
      script_args+=("$@")
      break
      ;;
    -*)
      r_opts+=("$1")
      shift
      ;;
    *)
      script="$1"
      shift
      script_args+=("$@")
      break
      ;;
  esac
done

if [[ ${#exprs[@]} -gt 0 ]]; then
  exec "${R_HOME}/bin/exec${R_ARCH}/R" "${r_opts[@]}" "${exprs[@]}" --args "${script_args[@]}"
fi

if [[ -z "${script}" ]]; then
  exec "${R_HOME}/bin/exec${R_ARCH}/R" "${r_opts[@]}"
fi

exec "${R_HOME}/bin/exec${R_ARCH}/R" "${r_opts[@]}" --file="${script}" --args "${script_args[@]}"
EOF
  chmod +x "${wrapper}"
done

echo "Local R runtime installed. Activate with:"
echo "  source .r-local/activate"
echo "Then verify with:"
echo "  Rscript --version"
echo "Install/verify R package dependencies with:"
echo "  Rscript scripts/install_linux_r_packages.R"
