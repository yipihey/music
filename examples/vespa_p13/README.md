# The Vespa P13 initial conditions with MUSIC2

One halo in a 16384 Mpc/h box with PANPHASIA phases, z = 200, levels 9 to 26, dark matter only (total matter), 2LPT.
This is the reference that the GPU port in Vespa.jl (branch `ic-music2gpu`) was compared with.
It needs this branch (`music2-deep-gpuref`): `x_from_delta` and `normalisation = A_s` do not exist elsewhere.

    bash deps/build_fftw_pic.sh
    bash deps/build_music_linux.sh                 # CLASS and PANPHASIA on; downloads CLASS once
    examples/vespa_p13/run.sh build/MUSIC /path/to/new_run_dir
    python3 examples/vespa_p13/check_ics.py /path/to/new_run_dir/ic.hdf5      # needs numpy and h5py; must print PASS

About 20 minutes with 64 threads, 17 GB of memory and 15 GB of disk. Set `THREADS=<n>` to change the thread count.

- `music_l26.conf`: the configuration. `Omega_m = 0.3099` is the total and includes neutrinos.
- `tf_inside_class.txt`: transfer functions at z = 200 from CLASS, with the CLASS velocities. Keep it with the configuration.
- `fingerprint_l26.npz`: rms and 4096 sampled values of each displacement and velocity field of our run.

Files are not bit-identical between runs; the check uses a tolerance of 1e-5 of the rms.
The density array (`rho`) has uninitialised cells at levels 10 to 12. Do not use it.

Keep the descriptor, cosmology, transfer file, `ref_center`, `ref_extent`, `padding` and `levelmin` to get the same initial
conditions. For another halo change only `ref_center` and `ref_extent`: the phases stay those of the same universe.
Level 27 (`levelmax = 27`) takes about 30 minutes and 40 GB of disk. For levels 28 and 29 use the GPU port.

`class/` holds the CLASS tables (background and transfer functions at 85 redshifts, `run_p13.ini`) that Vespa.jl needs to prepare a zoom of this universe.
`class/unpack.sh <dir>` unpacks and verifies them. MUSIC itself does not read them.
`class/make_tables.sh build/_deps/class-src <new dir>` recomputes them with CLASS and compares them with the stored ones (ours: within 2e-5 of each column maximum).
