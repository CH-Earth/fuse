#!/usr/bin/env bash
# Isolate the model-decision and flux routines from TOML, NetCDF and SUNDIALS.
set -eu
root=$(cd "$(dirname "$0")/../.." && pwd)
s=$root/src
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
cat > paths.f90 <<'F90'
module fuse_fileManager
  character(256) :: SETNGS_PATH='', M_DECISIONS='decisions.txt'
end module
F90
echo "character(*), parameter :: FUSE_VERSION='test'" > fuseversion.inc
"${FC:-gfortran}" -I. -ffree-line-length-none -fcheck=all -ffpe-trap=invalid,zero,overflow \
  "$s"/numrec/nrtype.f90 "$s"/share/multiconst.f90 "$s"/numrec/{nrutil,nr,gammln,gser,gcf,gammp}.f90 \
  "$s"/types/{model_defn_types,multi*_types,work_types}.f90 \
  "$s"/share/{fuse_globaldata,model_defn_data,model_defnames,model_numerix,multiparam_data,multistate_data,multi_flux_data}.f90 \
  paths.f90 "$s"/util/{getpar_str,selectmodl}.f90 \
  "$s"/prelim/{uniquemodl,assign_par,bucketsize,mean_tipow,qbsaturatn,par_derive}.f90 \
  "$s"/physics_orig/q_baseflow.f90 "$s"/physics/{smoothers,q_baseflow_diff}.f90 \
  "$root/test/regression/qbsat_unit.f90" -o qbsat_unit
./qbsat_unit > test.log || { cat test.log; exit 1; }
grep '^PASS:' test.log || { cat test.log; exit 1; }
