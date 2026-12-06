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

#pragma once

#include <cmath>
#include <iostream>

#include <mg_operators.hh>
#include <mg_interp.hh>

#include <mesh.hh>
#include "dump_gpuref.hh"

#define BEGIN_MULTIGRID_NAMESPACE \
	namespace multigrid             \
	{
#define END_MULTIGRID_NAMESPACE }

BEGIN_MULTIGRID_NAMESPACE

//! options for multigrid smoothing operation
namespace opt
{
	enum smtype
	{
		sm_jacobi,
		sm_gauss_seidel,
		sm_sor
	};
}

//! actual implementation of FAS adaptive multigrid solver
template <class S, class I, class O>
class solver
{
public:
	typedef S scheme;
	typedef O mgop;
	typedef I interp;

protected:
	scheme m_scheme;				//!< finite difference scheme
	mgop m_gridop;					//!< grid prolongation and restriction operator
	unsigned m_npresmooth,	//!< number of pre sweeps
			m_npostsmooth;			//!< number of post sweeps
	opt::smtype m_smoother; //!< smoothing method to be applied
	unsigned m_ilevelmin;		//!< index of the top grid level

	const static bool m_bperiodic = true; //!< flag whether top grid is periodic

	std::vector<double> m_residu_ini; //!< vector of initial residuals for each level
	bool m_is_ini;										//!< bool that is true for first iteration

	GridHierarchy<real_t>
			*m_pu,		 //!< pointer to GridHierarchy for solution u
			*m_pf,		 //!< pointer to GridHierarchy for right-hand-side
			*m_pfsave; //!< pointer to saved state of right-hand-side (unused)

	const MeshvarBnd<real_t> *m_pubnd;

	// ---- gradient-change ("psi") stopping rule (replaces the legacy mean|res/u| test unless stop=legacy) ----
	bool m_stop_psi = true;				 //!< [poisson] stop = psi (default) | legacy
	double m_psi_tol = 1e-6;			 //!< [poisson] psi_tol: max over levels of ||grad u_n - grad u_{n-1}|| / ||grad u_n|| (leaf cells)
	unsigned m_grad_order = 6;		 //!< FD gradient order used for the criterion ([poisson] grad_order)
	unsigned m_psi_min_cycles = 2; //!< minimum number of V-cycles
	unsigned m_psi_max_cycles = 15; //!< exceeding this is an error

	//! solve with the psi rule (see solve_psi)
	double solve_psi(GridHierarchy<real_t> &u, bool verbose);

	//! compute residual for a level
	double compute_error(const MeshvarBnd<real_t> &u, const MeshvarBnd<real_t> &unew, int ilevel);

	//! compute residuals for entire grid hierarchy
	double compute_error(const GridHierarchy<real_t> &uh, const GridHierarchy<real_t> &uhnew, bool verbose);

	//! compute residuals for entire grid hierarchy
	double compute_RMS_resid(const GridHierarchy<real_t> &uh, const GridHierarchy<real_t> &fh, bool verbose);

protected:
	//! Jacobi smoothing
	void Jacobi(real_t h, MeshvarBnd<real_t> *u, const MeshvarBnd<real_t> *f);

	//! Gauss-Seidel smoothing
	void GaussSeidel(real_t h, MeshvarBnd<real_t> *u, const MeshvarBnd<real_t> *f);

	//! Successive-Overrelaxation smoothing
	void SOR(real_t h, MeshvarBnd<real_t> *u, const MeshvarBnd<real_t> *f);

	//! main two-grid (V-cycle) for multi-grid iterations
	void twoGrid(unsigned ilevel);

	//! apply boundary conditions
	void setBC(unsigned ilevel);

	//! make top grid periodic boundary conditions
	void make_periodic(MeshvarBnd<real_t> *u);

	// void interp_coarse_fine_cubic( unsigned ilevel, MeshvarBnd<real_t>& coarse, MeshvarBnd<real_t>& fine );

public:
	//! constructor
	solver(GridHierarchy<real_t> &f, opt::smtype smoother, unsigned npresmooth, unsigned npostsmooth);

	//! destructor
	~solver()
	{
	}

	//! select the stopping rule: psi=true -> gradient-change rule with tolerance psi_tol, false -> legacy mean|res/u| < accuracy
	void set_stop(bool psi, double psi_tol, unsigned grad_order)
	{
		m_stop_psi = psi;
		m_psi_tol = psi_tol;
		m_grad_order = grad_order;
	}

	//! solve Poisson's equation
	double solve(GridHierarchy<real_t> &u, double accuracy, double h = -1.0, bool verbose = false);

	//! solve Poisson's equation
	double solve(GridHierarchy<real_t> &u, double accuracy, bool verbose = false)
	{
		return this->solve(u, accuracy, -1.0, verbose);
	}
};

template <class S, class I, class O>
solver<S, I, O>::solver(GridHierarchy<real_t> &f, opt::smtype smoother, unsigned npresmooth, unsigned npostsmooth)
		: m_scheme(), m_gridop(), m_npresmooth(npresmooth), m_npostsmooth(npostsmooth),
			m_smoother(smoother), m_ilevelmin(f.levelmin()), m_is_ini(true), m_pf(&f)
{
	m_is_ini = true;
}

template <class S, class I, class O>
void solver<S, I, O>::Jacobi(real_t h, MeshvarBnd<real_t> *u, const MeshvarBnd<real_t> *f)
{
	int
			nx = u->size(0),
			ny = u->size(1),
			nz = u->size(2);

	double
			c0 = -1.0 / m_scheme.ccoeff(),
			h2 = h * h;

	MeshvarBnd<real_t> uold(*u);

	double alpha = 0.95, ialpha = 1.0 - alpha;

#pragma omp parallel for
	for (int ix = 0; ix < nx; ++ix)
		for (int iy = 0; iy < ny; ++iy)
			for (int iz = 0; iz < nz; ++iz)
				(*u)(ix, iy, iz) = ialpha * uold(ix, iy, iz) + alpha * (m_scheme.rhs(uold, ix, iy, iz) + h2 * (*f)(ix, iy, iz)) * c0;
}

template <class S, class I, class O>
void solver<S, I, O>::SOR(real_t h, MeshvarBnd<real_t> *u, const MeshvarBnd<real_t> *f)
{
	int
			nx = u->size(0),
			ny = u->size(1),
			nz = u->size(2);

	double
			c0 = -1.0 / m_scheme.ccoeff(),
			h2 = h * h;

	MeshvarBnd<real_t> uold(*u);

	double
			alpha = 1.2,
			// alpha = 2 / (1 + 4 * atan(1.0) / double(u->size(0)))-1.0, //.. ideal alpha
			ialpha = 1.0 - alpha;

#pragma omp parallel for
	for (int ix = 0; ix < nx; ++ix)
		for (int iy = 0; iy < ny; ++iy)
			for (int iz = 0; iz < nz; ++iz)
				if ((ix + iy + iz) % 2 == 0)
					(*u)(ix, iy, iz) = ialpha * uold(ix, iy, iz) + alpha * (m_scheme.rhs(uold, ix, iy, iz) + h2 * (*f)(ix, iy, iz)) * c0;

#pragma omp parallel for
	for (int ix = 0; ix < nx; ++ix)
		for (int iy = 0; iy < ny; ++iy)
			for (int iz = 0; iz < nz; ++iz)
				if ((ix + iy + iz) % 2 != 0)
					(*u)(ix, iy, iz) = ialpha * uold(ix, iy, iz) + alpha * (m_scheme.rhs(*u, ix, iy, iz) + h2 * (*f)(ix, iy, iz)) * c0;
}

template <class S, class I, class O>
void solver<S, I, O>::GaussSeidel(real_t h, MeshvarBnd<real_t> *u, const MeshvarBnd<real_t> *f)
{
	int
			nx = u->size(0),
			ny = u->size(1),
			nz = u->size(2);

	real_t
			c0 = -1.0 / m_scheme.ccoeff(),
			h2 = h * h;

	for (int color = 0; color < 2; ++color)
		#pragma omp parallel for collapse(3) if(!gpuref::serial_gs())
		for (int ix = 0; ix < nx; ++ix)
			for (int iy = 0; iy < ny; ++iy)
				for (int iz = 0; iz < nz; ++iz)
					if ((ix + iy + iz) % 2 == color)
						(*u)(ix, iy, iz) = (m_scheme.rhs(*u, ix, iy, iz) + h2 * (*f)(ix, iy, iz)) * c0;
}

template <class S, class I, class O>
void solver<S, I, O>::twoGrid(unsigned ilevel)
{
	MeshvarBnd<real_t> *uf, *uc, *ff, *fc;

	double
			h = 1.0 / (double)(1ull << ilevel),
			c0 = -1.0 / m_scheme.ccoeff(),
			h2 = h * h;

	uf = m_pu->get_grid(ilevel);
	ff = m_pf->get_grid(ilevel);

	uc = m_pu->get_grid(ilevel - 1);
	fc = m_pf->get_grid(ilevel - 1);

	int
			nx = uf->size(0),
			ny = uf->size(1),
			nz = uf->size(2);

	if (m_bperiodic && ilevel <= m_ilevelmin)
		make_periodic(uf);
	else if (!m_bperiodic)
		setBC(ilevel);

	//... do smoothing sweeps with specified solver
	for (unsigned i = 0; i < m_npresmooth; ++i)
	{

		if (ilevel > m_ilevelmin)
			interp().interp_coarse_fine(ilevel, *uc, *uf);

		if (m_smoother == opt::sm_gauss_seidel)
			GaussSeidel(h, uf, ff);

		else if (m_smoother == opt::sm_jacobi)
			Jacobi(h, uf, ff);

		else if (m_smoother == opt::sm_sor)
			SOR(h, uf, ff);

		if (m_bperiodic && ilevel <= m_ilevelmin)
			make_periodic(uf);
	}

	m_gridop.restrict(*uf, *uc);

	//... essential!!
	if (m_bperiodic && ilevel <= m_ilevelmin)
		make_periodic(uc);
	else if (ilevel > m_ilevelmin)
		interp().interp_coarse_fine(ilevel, *uc, *uf);

	//....................................................................
	//... we now use hard-coded restriction+operatore app, see below
	/*meshvar_bnd Lu(*uf,false);
	Lu.zero();

	#pragma omp parallel for
	for( int ix=0; ix<nx; ++ix )
		for( int iy=0; iy<ny; ++iy )
			for( int iz=0; iz<nz; ++iz )
				Lu(ix,iy,iz) = m_scheme.apply( (*uf), ix, iy, iz )/h2;

	meshvar_bnd tLu(*uc,false);


	//... restrict Lu
	m_gridop.restrict( Lu, tLu );
	Lu.deallocate();*/
	//....................................................................

	int
			oxp = uf->offset(0),
			oyp = uf->offset(1),
			ozp = uf->offset(2);

	meshvar_bnd tLu(*uc, false);
	#pragma omp parallel for
	for (int ix = 0; ix < nx / 2; ++ix)
	{
		int iix = 2 * ix;
		for (int iy = 0, iiy = 0; iy < ny / 2; ++iy, iiy += 2)

			for (int iz = 0, iiz = 0; iz < nz / 2; ++iz, iiz += 2)
				tLu(ix + oxp, iy + oyp, iz + ozp) = 0.125 * (m_scheme.apply((*uf), iix, iiy, iiz) + m_scheme.apply((*uf), iix, iiy, iiz + 1) + m_scheme.apply((*uf), iix, iiy + 1, iiz) + m_scheme.apply((*uf), iix, iiy + 1, iiz + 1) + m_scheme.apply((*uf), iix + 1, iiy, iiz) + m_scheme.apply((*uf), iix + 1, iiy, iiz + 1) + m_scheme.apply((*uf), iix + 1, iiy + 1, iiz) + m_scheme.apply((*uf), iix + 1, iiy + 1, iiz + 1)) / h2;
	}

	//... restrict source term
	m_gridop.restrict(*ff, *fc);

	int oi, oj, ok;
	oi = ff->offset(0);
	oj = ff->offset(1);
	ok = ff->offset(2);

#pragma omp parallel for collapse(3)
	for (int ix = oi; ix < oi + (int)ff->size(0) / 2; ++ix)
		for (int iy = oj; iy < oj + (int)ff->size(1) / 2; ++iy)
			for (int iz = ok; iz < ok + (int)ff->size(2) / 2; ++iz)
				(*fc)(ix, iy, iz) += ((tLu(ix, iy, iz) - (m_scheme.apply(*uc, ix, iy, iz) / (4.0 * h2))));

	tLu.deallocate();

	meshvar_bnd ucsave(*uc, true);

	//... have we reached the end of the recursion or do we need to go up one level?
	if (ilevel == 1)
		if (m_bperiodic)
			(*uc)(0, 0, 0) = 0.0;
		else
			(*uc)(0, 0, 0) = (m_scheme.rhs((*uc), 0, 0, 0) + 4.0 * h2 * (*fc)(0, 0, 0)) * c0;
	else
		twoGrid(ilevel - 1);

	meshvar_bnd cc(*uc, false);

//... compute correction on coarse grid
#pragma omp parallel for collapse(3)
	for (int ix = 0; ix < (int)cc.size(0); ++ix)
		for (int iy = 0; iy < (int)cc.size(1); ++iy)
			for (int iz = 0; iz < (int)cc.size(2); ++iz)
				cc(ix, iy, iz) = (*uc)(ix, iy, iz) - ucsave(ix, iy, iz);

	ucsave.deallocate();

	if (m_bperiodic && ilevel <= m_ilevelmin)
		make_periodic(&cc);

	m_gridop.prolong_add(cc, *uf);

	//... interpolate and apply coarse-fine boundary conditions on fine level
	if (m_bperiodic && ilevel <= m_ilevelmin)
		make_periodic(uf);
	else if (!m_bperiodic)
		setBC(ilevel);

	//... do smoothing sweeps with specified solver
	for (unsigned i = 0; i < m_npostsmooth; ++i)
	{

		if (ilevel > m_ilevelmin)
			interp().interp_coarse_fine(ilevel, *uc, *uf);

		if (m_smoother == opt::sm_gauss_seidel)
			GaussSeidel(h, uf, ff);

		else if (m_smoother == opt::sm_jacobi)
			Jacobi(h, uf, ff);

		else if (m_smoother == opt::sm_sor)
			SOR(h, uf, ff);

		if (m_bperiodic && ilevel <= m_ilevelmin)
			make_periodic(uf);
	}
}

template <class S, class I, class O>
double solver<S, I, O>::compute_error(const MeshvarBnd<real_t> &u, const MeshvarBnd<real_t> &f, int ilevel)
{
	int
			nx = u.size(0),
			ny = u.size(1),
			nz = u.size(2);

	double err = 0.0; //, err2 = 0.0;
	size_t count = 0;

	double h = 1.0 / (1ul << ilevel), h2 = h * h;

#pragma omp parallel for reduction(+ : err, count) collapse(3)
	for (int ix = 0; ix < nx; ++ix)
		for (int iy = 0; iy < ny; ++iy)
			for (int iz = 0; iz < nz; ++iz)
				if (true) // fabs(unew(ix,iy,iz)) > 0.0 )//&& u(ix,iy,iz) != unew(ix,iy,iz) )
				{
					// err += fabs(1.0 - (double)u(ix,iy,iz)/(double)unew(ix,iy,iz));
					/*err += fabs(((double)m_scheme.apply( u, ix, iy, iz )/h2 + (double)(f(ix,iy,iz)) ));
						err2 += fabs((double)f(ix,iy,iz));*/

					err += fabs((double)m_scheme.apply(u, ix, iy, iz) / h2 / (double)(f(ix, iy, iz)) + 1.0);
					++count;
				}

	if (count != 0)
		err /= count;

	return err;
}

template <class S, class I, class O>
double solver<S, I, O>::compute_error(const GridHierarchy<real_t> &uh, const GridHierarchy<real_t> &fh, bool verbose)
{
	double maxerr = 0.0;

	for (unsigned ilevel = uh.levelmin(); ilevel <= uh.levelmax(); ++ilevel)
	{
		int
				nx = uh.get_grid(ilevel)->size(0),
				ny = uh.get_grid(ilevel)->size(1),
				nz = uh.get_grid(ilevel)->size(2);

		double err = 0.0, mean_res = 0.0;
		size_t count = 0;

		double h = 1.0 / (1ul << ilevel), h2 = h * h;

		#pragma omp parallel for reduction(+ : err, count, mean_res) collapse(3)
		for (int ix = 0; ix < nx; ++ix)
			for (int iy = 0; iy < ny; ++iy)
				for (int iz = 0; iz < nz; ++iz)
				{
					double res = (double)m_scheme.apply(*uh.get_grid(ilevel), ix, iy, iz) + h2 * (double)((*fh.get_grid(ilevel))(ix, iy, iz));
					double val = (*uh.get_grid(ilevel))(ix, iy, iz);

					if (fabs(val) > 0.0)
					{
						err += fabs(res / val);
						mean_res += fabs(res);
						++count;
					}
				}

		if (count != 0)
		{
			err /= count;
			mean_res /= count;
		}
		if (verbose)
			std::cout << "      Level " << std::setw(6) << ilevel << ",   Error = " << err << std::endl;

		music::dlog.Print("[mg]      level %3d,  residual %g,  rel. error %g", ilevel, mean_res, err);

		maxerr = std::max(maxerr, err);
		gpuref::logf("M   level %d mean|res| %.17g rel_err %.17g\n", (int)ilevel, mean_res, err);
	}
	gpuref::logf("M cycle_err %.17g\n", maxerr);
	return maxerr;
}

template <class S, class I, class O>
double solver<S, I, O>::compute_RMS_resid(const GridHierarchy<real_t> &uh, const GridHierarchy<real_t> &fh, bool verbose)
{
	if (m_is_ini)
		m_residu_ini.assign(uh.levelmax() + 1, 0.0);

	double maxerr = 0.0;

	for (unsigned ilevel = uh.levelmin(); ilevel <= uh.levelmax(); ++ilevel)
	{
		int
				nx = uh.get_grid(ilevel)->size(0),
				ny = uh.get_grid(ilevel)->size(1),
				nz = uh.get_grid(ilevel)->size(2);

		double h = 1.0 / (double)(1ull << ilevel), h2 = h * h;
		double sum = 0.0, sumd2 = 0.0;
		size_t count = 0;

		#pragma omp parallel for reduction(+ : sum, sumd2, count)
		for (int ix = 0; ix < nx; ++ix)
			for (int iy = 0; iy < ny; ++iy)
				for (int iz = 0; iz < nz; ++iz)
				{
					double d = (double)(*fh.get_grid(ilevel))(ix, iy, iz);
					sumd2 += d * d;

					double r = ((double)m_scheme.apply(*uh.get_grid(ilevel), ix, iy, iz) / h2 + (double)(*fh.get_grid(ilevel))(ix, iy, iz));
					sum += r * r;

					++count;
				}

		if (m_is_ini)
			m_residu_ini[ilevel] = sqrt(sum) / count;

		double err_abs = sqrt(sum / count);
		double err_rel = err_abs / sqrt(sumd2 / count);

		if (verbose && !m_is_ini)
			std::cout << "      Level " << std::setw(6) << ilevel << ",   Error = " << err_rel << std::endl;

		music::dlog.Print("[mg]      level %3d,  rms residual %g,  rel. error %g", ilevel, err_abs, err_rel);

		if (err_rel > maxerr)
			maxerr = err_rel;
	}

	if (m_is_ini)
		m_is_ini = false;

	return maxerr;
}

// Stopping rule "psi": after each V-cycle n, per level L over LEAF cells (not refined), the change of the FD gradient
//   dpsi_L = ||grad u_n - grad u_{n-1}||_2 / ||grad u_n||_2   (3 components together, double accumulation, fixed-order sums)
// and the composite residual res_n = ||L u_n / h2 + f||_2 / ||f||_2 over all leaf cells.  The RHS f on leaf cells is never touched by the
// FAS corrections (they only update covered cells of the coarse levels), so the current f equals the original f there.
// Stop when n >= 2 and max_L dpsi_L < psi_tol.  res_n must decrease: res_n >= res_{n-1} twice in a row aborts (stagnation);
// more than 15 cycles aborts.  u_0 = 0, so dpsi(1) = 1.
template <class S, class I, class O>
double solver<S, I, O>::solve_psi(GridHierarchy<real_t> &uh, bool verbose)
{
	m_pu = &uh;
	const unsigned lmin = uh.levelmin(), lmax = uh.levelmax();
	GridHierarchy<real_t> uprev(uh); // u_0 = 0 (main.cc zeroes u before the solve); copy incl. ghosts
	uprev.zero();

	const unsigned go = m_grad_order;
	auto grad = [go](const MeshvarBnd<real_t> &a, int ix, int iy, int iz, int dir) -> double {
		auto at = [&](int m) -> double {
			return (double)(dir == 0 ? a(ix + m, iy, iz) : (dir == 1 ? a(ix, iy + m, iz) : a(ix, iy, iz + m)));
		};
		if (go == 2)
			return 0.5 * (at(1) - at(-1));
		if (go == 4)
			return (-at(2) + 8.0 * at(1) - 8.0 * at(-1) + at(-2)) / 12.0;
		return (-at(-3) + 9.0 * at(-2) - 45.0 * at(-1) + 45.0 * at(1) - 9.0 * at(2) + at(3)) / 60.0;
	};

	double res_prev = 1e300, maxdpsi_prev = 0.0, maxdpsi = 1e300, res = 0.0;
	unsigned niter = 0, nbad = 0;
	std::vector<double> dpsi(lmax + 1, 0.0);
	while (true)
	{
		twoGrid(lmax);
		++niter;
		double rsum = 0.0, fsum = 0.0;
		maxdpsi = 0.0;
		for (unsigned il = lmin; il <= lmax; ++il)
		{
			const MeshvarBnd<real_t> &u = *uh.get_grid(il);
			const MeshvarBnd<real_t> &up = *uprev.get_grid(il);
			const MeshvarBnd<real_t> &f = *m_pf->get_grid(il);
			int nx = u.size(0), ny = u.size(1), nz = u.size(2);
			double h = 1.0 / (double)(1ull << il), h2 = h * h;
			std::vector<double> pd(nx, 0.0), pu(nx, 0.0), pr(nx, 0.0), pf(nx, 0.0);
#pragma omp parallel for
			for (int ix = 0; ix < nx; ++ix)
			{
				double sd = 0.0, su = 0.0, sr = 0.0, sf = 0.0;
				for (int iy = 0; iy < ny; ++iy)
					for (int iz = 0; iz < nz; ++iz)
					{
						if (uh.is_refined(il, ix, iy, iz))
							continue;
						for (int dir = 0; dir < 3; ++dir)
						{
							double gn = grad(u, ix, iy, iz, dir), go_ = grad(up, ix, iy, iz, dir);
							sd += (gn - go_) * (gn - go_);
							su += gn * gn;
						}
						double r = (double)m_scheme.apply(u, ix, iy, iz) / h2 + (double)f(ix, iy, iz);
						sr += r * r;
						sf += (double)f(ix, iy, iz) * (double)f(ix, iy, iz);
					}
				pd[ix] = sd; pu[ix] = su; pr[ix] = sr; pf[ix] = sf;
			}
			double Sd = 0.0, Su = 0.0;
			for (int ix = 0; ix < nx; ++ix) // fixed order -> independent of the thread count
			{
				Sd += pd[ix]; Su += pu[ix]; rsum += pr[ix]; fsum += pf[ix];
			}
			dpsi[il] = Su > 0.0 ? sqrt(Sd / Su) : 0.0;
			maxdpsi = std::max(maxdpsi, dpsi[il]);
			gpuref::logf("M psi level %d dpsi %.17g\n", (int)il, dpsi[il]);
		}
		res = fsum > 0.0 ? sqrt(rsum / fsum) : 0.0;
		double rho = niter > 1 && maxdpsi_prev > 0.0 ? maxdpsi / maxdpsi_prev : 0.0;
		gpuref::logf("M psi_cycle %u maxdpsi %.17g res %.17g rho %.17g\n", niter, maxdpsi, res, rho);
		gpuref::logf("M cycle_err %.17g\n", maxdpsi);
		music::ulog.Print("[mg] psi rule cycle %u: max dpsi %g, composite residual %g, rho %g", niter, maxdpsi, res, rho);
		if (verbose)
			std::cout << "   - cycle " << std::setw(2) << niter << ", max dpsi = " << maxdpsi << ", res = " << res << ", rho = " << rho << std::endl;
		if (niter > 1)
		{
			nbad = (res >= res_prev) ? nbad + 1 : 0;
			if (nbad >= 2)
			{
				music::elog.Print("Poisson solver stagnation: composite residual did not decrease for two cycles (res=%g).", res);
				throw std::runtime_error("Poisson solver stagnation (psi rule)");
			}
		}
		res_prev = res;
		maxdpsi_prev = maxdpsi;
		if (niter >= m_psi_min_cycles && maxdpsi < m_psi_tol)
			break;
		if (niter >= m_psi_max_cycles)
		{
			music::elog.Print("Poisson solver did not converge in %u cycles (max dpsi %g).", niter, maxdpsi);
			throw std::runtime_error("Poisson solver: no convergence within the maximum number of cycles (psi rule)");
		}
		for (unsigned il = lmin; il <= lmax; ++il) // uprev = u (incl. ghosts)
			*uprev.get_grid(il) = *uh.get_grid(il);
	}
	if (verbose)
		std::cout << " - Converged in " << niter << " steps (max dpsi " << maxdpsi << ", residual " << res << ")" << std::endl;
	for (int i = m_pf->levelmax(); i > 0; --i)
		m_gridop.restrict(*m_pf->get_grid(i), *m_pf->get_grid(i - 1));
	return maxdpsi;
}

template <class S, class I, class O>
double solver<S, I, O>::solve(GridHierarchy<real_t> &uh, double acc, double h, bool verbose)
{
	if (m_stop_psi)
		return solve_psi(uh, verbose);

	double err, maxerr = 1e30;
	unsigned niter = 0;

	bool fullverbose = false;

	m_pu = &uh;

	// err = compute_RMS_resid( *m_pu, *m_pf, fullverbose );

	//... iterate ...//
	while (true)
	{

		music::ulog.Print("Performing multi-grid V-cycle...");
		twoGrid(uh.levelmax());

		// err = compute_RMS_resid( *m_pu, *m_pf, fullverbose );
		err = compute_error(*m_pu, *m_pf, fullverbose);
		++niter;

		if (fullverbose)
		{
			music::ulog.Print("  multigrid iteration %3d, maximum RMS residual = %g", niter, err);
			std::cout << "   - Step No. " << std::setw(3) << niter << ", Max Err = " << err << std::endl;
			std::cout << "     ---------------------------------------------------\n";
		}

		if (err < maxerr)
			maxerr = err;

		if ((niter > 1) && ((err < acc) || (niter > 20)))
			break;
	}

	if (err > acc)
	{
		std::cout << "Error : no convergence in Poisson solver" << std::endl;
		music::elog.Print("No convergence in Poisson solver, final error: %g.", err);
	}
	else if (verbose)
	{
		std::cout << " - Converged in " << niter << " steps to " << maxerr << std::endl;
		music::ulog.Print("Poisson solver converged to max. error of %g in %d steps.", err, niter);
	}

	//.. make sure that the RHS does not contain the FAS corrections any more
	for (int i = m_pf->levelmax(); i > 0; --i)
		m_gridop.restrict(*m_pf->get_grid(i), *m_pf->get_grid(i - 1));

	return err;
}

// TODO: this only works for 2nd order! (but actually not needed)
template <class S, class I, class O>
void solver<S, I, O>::setBC(unsigned ilevel)
{
	//... set only on level before additional refinement starts
	if (ilevel == m_ilevelmin)
	{
		MeshvarBnd<real_t> *u = m_pu->get_grid(ilevel);
		int
				nx = u->size(0),
				ny = u->size(1),
				nz = u->size(2);

		for (int iy = 0; iy < ny; ++iy)
			for (int iz = 0; iz < nz; ++iz)
			{
				(*u)(-1, iy, iz) = 2.0 * (*m_pubnd)(-1, iy, iz) - (*u)(0, iy, iz);
				(*u)(nx, iy, iz) = 2.0 * (*m_pubnd)(nx, iy, iz) - (*u)(nx - 1, iy, iz);
				;
			}

		for (int ix = 0; ix < nx; ++ix)
			for (int iz = 0; iz < nz; ++iz)
			{
				(*u)(ix, -1, iz) = 2.0 * (*m_pubnd)(ix, -1, iz) - (*u)(ix, 0, iz);
				(*u)(ix, ny, iz) = 2.0 * (*m_pubnd)(ix, ny, iz) - (*u)(ix, ny - 1, iz);
			}

		for (int ix = 0; ix < nx; ++ix)
			for (int iy = 0; iy < ny; ++iy)
			{
				(*u)(ix, iy, -1) = 2.0 * (*m_pubnd)(ix, iy, -1) - (*u)(ix, iy, 0);
				(*u)(ix, iy, nz) = 2.0 * (*m_pubnd)(ix, iy, nz) - (*u)(ix, iy, nz - 1);
			}
	}
}

//... enforce periodic boundary conditions
template <class S, class I, class O>
void solver<S, I, O>::make_periodic(MeshvarBnd<real_t> *u)
{

	int
			nx = u->size(0),
			ny = u->size(1),
			nz = u->size(2);
	int nb = u->m_nbnd;

	// if( u->offset(0) == 0 )
	for (int iy = -nb; iy < ny + nb; ++iy)
		for (int iz = -nb; iz < nz + nb; ++iz)
		{
			int iiy((iy + ny) % ny), iiz((iz + nz) % nz);

			for (int i = -nb; i < 0; ++i)
			{
				(*u)(i, iy, iz) = (*u)(nx + i, iiy, iiz);
				(*u)(nx - 1 - i, iy, iz) = (*u)(-1 - i, iiy, iiz);
			}
		}

	// if( u->offset(1) == 0 )
	for (int ix = -nb; ix < nx + nb; ++ix)
		for (int iz = -nb; iz < nz + nb; ++iz)
		{
			int iix((ix + nx) % nx), iiz((iz + nz) % nz);

			for (int i = -nb; i < 0; ++i)
			{
				(*u)(ix, i, iz) = (*u)(iix, ny + i, iiz);
				(*u)(ix, ny - 1 - i, iz) = (*u)(iix, -1 - i, iiz);
			}
		}

	// if( u->offset(2) == 0 )
	for (int ix = -nb; ix < nx + nb; ++ix)
		for (int iy = -nb; iy < ny + nb; ++iy)
		{
			int iix((ix + nx) % nx), iiy((iy + ny) % ny);

			for (int i = -nb; i < 0; ++i)
			{
				(*u)(ix, iy, i) = (*u)(iix, iiy, nz + i);
				(*u)(ix, iy, nz - 1 - i) = (*u)(iix, iiy, -1 - i);
			}
		}
}

END_MULTIGRID_NAMESPACE
