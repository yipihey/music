// This file is part of MUSIC
// A C-ABI bridge exposing MUSIC's IC-generation pipeline as a shared library,
// so it can be driven in-process from the EnzoNG.jl unified multi-code framework
// (Julia `MusicLib` over CodeBridge) the same way Enzo/RAMSES/Arepo are wrapped.
//
// The pipeline itself is unchanged: `music_generate` parses a MUSIC config file
// and runs the exact `music_run_config` driver extracted from main.cc, letting the
// selected output plugin (enzo / grafic2 / arepo / gadget2) write each code's
// native IC files. This header is the stable surface the Julia @xcall sites bind to.

#ifndef MUSIC_CAPI_HH
#define MUSIC_CAPI_HH

#ifdef __cplusplus
extern "C"
{
#endif

  //! Run the full MUSIC IC pipeline on the config file at `conffile`.
  //! The output format/filename are taken from the config's [output] section.
  //! Returns 0 on success, non-zero on failure (see music_last_error()).
  int music_generate(const char *conffile);

  //! As music_generate, but runs with the process working directory set to
  //! `workdir` (restored afterwards). MUSIC writes scratch products (wnoise_*.bin,
  //! input_powerspec.txt, logs) to the CWD, so the chdir must happen in the process
  //! that runs MUSIC — i.e. here, not in a remote client. Returns 3 if the chdir fails.
  int music_generate_in(const char *conffile, const char *workdir);

  //! Returns a human-readable message for the most recent failure on this thread
  //! (empty string if the last call succeeded). The pointer is owned by MUSIC.
  const char *music_last_error(void);

  //! Returns the MUSIC code version string ("major.minor"). Owned by MUSIC.
  const char *music_version(void);

  //! Bytes per real_t the library was compiled with (4=float, 8=double, 16=long
  //! double). Lets the Julia binding assert it matches CODE_PRECISION.
  int music_real_bytes(void);

  //! Comma-separated list of optional features compiled into this library,
  //! e.g. "PANPHASIA,CLASS,HDF5". Lets the Julia binding refuse a spec that
  //! needs a feature the loaded build lacks (instead of a late plugin error).
  const char *music_features(void);

#ifdef __cplusplus
}
#endif

#endif // MUSIC_CAPI_HH
