// This file is part of monofonIC (MUSIC2)
// A software package to generate ICs for cosmological simulations
// Copyright (C) 2020 by Oliver Hahn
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
#pragma once

#include <cmath>

// IC definition options (set from the config: [setup] splice_window = meyer|cinf, [random] nyquist = patch|zero)
namespace ic_options {
inline bool splice_cinf = false;     // C-infinity ramp nu instead of the linear one (Meyer window is then C-infinity in k)
inline bool panphasia_nyquist_zero = false; // PANPHASIA Nyquist-plane modes of the patch set to zero
inline bool restrict_consistent = false;    // [setup] restrict_consistent = yes: f_{L+1} <- f_{L+1} - P (R f_{L+1} - f_L) before the Poisson solves (R = 8-cell mean, P = piecewise-constant injection)
}

// C-infinity smooth step on [0,1]: s(t) = e^{-1/t} / (e^{-1/t} + e^{-1/(1-t)}), s(0)=0, s(1)=1, s(t)+s(1-t)=1 (same identity as the linear nu)
inline double cinf_step( double t )
{
	if( t <= 0.0 ) return 0.0;
	if( t >= 1.0 ) return 1.0;
	const double a = std::exp(-1.0/t), b = std::exp(-1.0/(1.0-t));
	return a/(a+b);
}

inline double Meyer_scaling_function( double k, double kmax )
{
	constexpr double twopithirds{2.0*M_PI/3.0};
	constexpr double fourpithirds{4.0*M_PI/3.0};
	const bool cinf = ic_options::splice_cinf;
	auto nu = [cinf]( double x ){ return cinf ? cinf_step(x) : (x<0.0?0.0:(x<1.0?x:1.0)); };

    k = std::abs(k)/kmax * 2 * M_PI;

	if( k < twopithirds ) return 1.0;
	else if( k< fourpithirds ){
		return std::cos( 0.5*M_PI * nu(3*k/(2*M_PI)-1.0) );
	}
	return 0.0;
}

inline double Shannon_scaling_function( double k, double kmax )
{
	if( std::abs(k) < kmax ) return 1.0;
	return 0.0;
}