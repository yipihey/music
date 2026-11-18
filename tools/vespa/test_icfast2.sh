#!/bin/bash
# Vespa IC-fast 2 MUSIC tests (levelmin 9, levelmax 14, PANPHASIA, dc_fix, density_only):
#   1. the two-transfer-function run (density_tf2_file) writes, for EACH hierarchy, exactly (bit for bit) what a separate run with that transfer_file/sigma_8 writes
#   2. threaded FFTW plans ([execution] fftw_threads, default yes) vs the old serial plans: report the difference (bit-identical on this box)
#   (interior cells only: the nbnd = 4 ghost layers of the generic output are uninitialised memory and differ run to run)
# usage: test_icfast2.sh <MUSIC exe> <workdir> <tf_inside> <tf_outside> <sigma8_inside> <sigma8_outside>
set -e
EXE=$1; W=$2; TFI=$3; TFO=$4; S8I=$5; S8O=$6; mkdir -p $W; cd $W
conf() {  # name tf s8 extra
cat > $1.conf <<EOC
[execution]
NumThreads = 16
fftw_threads = $5
[setup]
density_only = yes
dc_fix       = yes
boxlength    = 16384.0
zstart       = 200.0
levelmin     = 9
levelmin_TF  = 9
levelmax     = 14
padding      = 16
overlap      = 4
ref_center   = 0.8808800578117371,0.16427534818649292,0.022247374057769775
ref_extent   = 0.0005,0.0005,0.0005
align_top    = no
baryons      = no
use_2LPT     = no
use_LLA      = no
$4
[cosmology]
Omega_m      = 0.3099
Omega_L      = 0.6900999999999999
Omega_b      = 0.048891054
H0           = 67.742
sigma_8      = $3
n_s          = 0.96822
nspec        = 0.96822
w_0          = -1.0
w_a          = 0.0
m_nu1        = 0.06
m_nu2        = 0.0
m_nu3        = 0.0
N_ur         = 2.046
YHe          = 0.245421
transfer     = camb_file
transfer_file = $2
Tcmb         = 2.7255
ZeroRadiation = yes
ztarget      = 200.0
[random]
generator    = PANPHASIA
descriptor   = [Panph1,L12,(3668,1732,3177),S1,CH-999,VESPA_P13_L16384]
[output]
format       = generic
filename     = $W/$1.hdf5
filename2    = $W/$1_2.hdf5
[poisson]
accuracy     = 1e-5
EOC
}
conf in $TFI $S8I "" yes; conf out $TFO $S8O "" yes; conf both $TFI $S8I "density_tf2_file = $TFO
density_tf2_sigma8 = $S8O" yes; conf in_serial $TFI $S8I "" no
for c in in out both in_serial; do OMP_NUM_THREADS=16 $EXE $c.conf > $c.stdout 2>&1; done
python3 - $W <<'EOP'
import h5py, numpy as np, sys
W = sys.argv[1]; bad = 0
def cmp(a, b, label, need_identical=True):
    global bad
    fa = h5py.File(f"{W}/{a}", 'r'); fb = h5py.File(f"{W}/{b}", 'r'); n = 0; nid = 0; worst = 0.0
    for k in fb.keys():
        if not k.endswith('_DM_rho'): continue
        x = fa[k][()][4:-4, 4:-4, 4:-4]; y = fb[k][()][4:-4, 4:-4, 4:-4]; n += 1     # interior: the nbnd = 4 ghost layers are not initialised by MUSIC
        if x.tobytes() == y.tobytes(): nid += 1
        else: worst = max(worst, np.abs(x - y).max() / max(np.abs(y).max(), 1e-300))
    ok = (nid == n) if need_identical else True
    bad += (not ok) or n == 0
    print(f"{'PASS' if ok and n > 0 else 'FAIL'} {label}: {nid}/{n} levels bit-identical, worst max-rel {worst:.3e}")
cmp('both.hdf5', 'in.hdf5', 'combined run, hierarchy 1 == separate inside run')
cmp('both_2.hdf5', 'out.hdf5', 'combined run, hierarchy 2 == separate outside run')
cmp('in.hdf5', 'in_serial.hdf5', 'threaded FFTW vs serial FFTW plans (informational)', need_identical=False)
sys.exit(1 if bad else 0)
EOP
