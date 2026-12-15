#!/usr/bin/env bash
# Check the isolated mass and radius for the mass calibration example.
set -eu
run=${1:?Usage: bash Scripts/Misc/calibrate_tov.sh OUTPUT_DIRECTORY}
exe="$PWD/Exe/elliptica"
mkdir -p "$run"
cd "$run"
# Keep the inputs and logs of earlier runs intact.
mkdir calibration
cd calibration
for n in 1001 2001 4001; do
    cat > "star$n.par" <<EOF
Project = TOV_Star
grid_set_NS = center
TOV_star_baryonic_mass = 1.5086680
TOV_star_n = $n
NS_EoS_description = K96
NS_EoS_type = polytropic
NS_EoS_unit = geo
NS_EoS_K0 = [96.7]
NS_EoS_Gamma = [2]
EOF
    "$exe" "$PWD/star$n.par" > "star$n.log" 2>&1
    echo "$n points"
    grep "ADM mass" "star$n.log"
    grep "Isotropic Coords" "star$n.log"
done
