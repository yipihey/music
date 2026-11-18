// This file is part of MUSIC
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2010-2024 by Oliver Hahn
// 
// monofonIC is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
// 
// monofonIC is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
// 
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#ifndef __DENSITIES_HH
#define __DENSITIES_HH

#include <assert.h>

#include "general.hh"
#include "config_file.hh"
#include "random.hh"
#include "transfer_function.hh"
#include "general.hh"
#include <map>
#include <string>
#include <vector>

//! (Vespa IC-fast) white-noise cache: `store` keeps a copy of every level's noise as generated; `replay` loads the stored copy instead of calling the
//! generator, so that a second transfer function is convolved with the IDENTICAL noise (one PANPHASIA evaluation for two density hierarchies)
struct noise_cache
{
	enum mode_t { off, store, replay } mode = off;
	std::map<int, std::vector<real_t>> data;
	std::string dump_dir;      //!< non-empty: every generated level's noise is written to dump_dir/noise_LXX.bin (+ .done)
	bool noise_only = false;   //!< GenerateDensityHierarchy only generates (and dumps) the noise, no convolution
	template <typename G>
	void load(noise_generator &rand, G &grid, int level);
};

void GenerateDensityHierarchy(config_file &cf, const cosmology::calculator* cc, tf_type type,
															refinement_hierarchy &refh, noise_generator &rand, grid_hierarchy &delta, bool smooth, bool shift,
															noise_cache *nc = nullptr);

//! (Vespa IC-fast) wall-clock phase timers, printed as "[time] <name>: <s>" lines and summed at the end ("[time] total <name>")
void music_timer_add(const std::string &name, double dt, bool print = true);
void music_timer_report(void);

//! (Vespa IC-fast 2) the convolution kernel T(k) = sqrt(pnorm) k^(n_s/2) T_tf(k) of `cc` tabulated at n points uniform in log k (header: log kmin, log kmax, n)
void dump_tf_table(const cosmology::calculator *cc, tf_type type, const std::string &fname, double kmin, double kmax, size_t n);

void GenerateDensityUnigrid(config_file &cf, const cosmology::calculator*, tf_type type,
														refinement_hierarchy &refh, noise_generator &rand, grid_hierarchy &delta, bool smooth, bool shift);

void normalize_density(grid_hierarchy &delta);

void coarsen_density(const refinement_hierarchy &rh, GridHierarchy<real_t> &u, bool bfourier_coarsening, bool restrict_finest = true );

#endif
