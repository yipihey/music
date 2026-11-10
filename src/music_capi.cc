// This file is part of MUSIC
// C-ABI bridge implementation — see music_capi.hh. Compiled into the stock MUSIC
// executable (via the src/*.cc glob) and, by deps/build_music_darwin.sh, into the
// shared library libmusic_capi.dylib that Julia's MusicLib loads through CodeBridge.

#include <string>
#include <exception>

#include "general.hh"
#include "logger.hh"
#include "config_file.hh"
#include "music_capi.hh"

#define THE_MUSIC_CAPI_VERSION "2.0b"

// Defined in main.cc — the full IC-generation pipeline on an already-parsed config.
int music_run_config(config_file &cf, const std::string &cfname);

namespace
{
  // per-thread last-error message, so a failed music_generate can be diagnosed
  // from Julia without parsing stdout.
  thread_local std::string g_last_error;
}

extern "C" int music_generate(const char *conffile)
{
  g_last_error.clear();
  if (conffile == nullptr)
  {
    g_last_error = "music_generate: null config-file path";
    return 2;
  }

#if defined(NDEBUG)
  music::logger::set_level(music::log_level::info);
#else
  music::logger::set_level(music::log_level::debug);
#endif

  try
  {
    std::string cfname(conffile);
    config_file cf(cfname);
    return music_run_config(cf, cfname);
  }
  catch (std::exception &e)
  {
    g_last_error = e.what();
    return 1;
  }
  catch (...)
  {
    g_last_error = "music_generate: unknown (non-std::exception) error";
    return 1;
  }
}

extern "C" const char *music_last_error(void)
{
  return g_last_error.c_str();
}

extern "C" const char *music_version(void)
{
  return THE_MUSIC_CAPI_VERSION;
}

extern "C" int music_real_bytes(void)
{
  return (int)sizeof(real_t);
}

extern "C" const char *music_features(void)
{
  static const std::string f = []()
  {
    std::string s;
    auto add = [&s](const char *x) { if (!s.empty()) s += ","; s += x; };
#if defined(HAVE_PANPHASIA)
    add("PANPHASIA");
#endif
#if defined(USE_CLASS)
    add("CLASS");
#endif
#if defined(H5_USE_16_API) || defined(USE_HDF5) || defined(HAVE_HDF5)
    add("HDF5");
#endif
    return s;
  }();
  return f.c_str();
}
