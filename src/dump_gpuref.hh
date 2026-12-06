// GPU-port reference harness (branch music2-deep-gpuref): raw Float64 dumps of intermediate MUSIC2 arrays.
// Enabled by env MUSIC_DUMP_DIR=<dir>.  Files: <dir>/<tag>_L<ll>.f64 = interior cells, C order [x][y][z], native double;
// with ghosts (tag_gh) the full (n+2*nbnd)^3 block.  <dir>/meta.txt lines: "D tag level nx ny nz nbnd offx offy offz absx absy absz ghosts"
// (offsets relative to the parent level / absolute, hierarchy dumps only; padded-grid dumps: offsets = grid offsets, abs = -1).
#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstdarg>
#include <string>
#include <mutex>
#include <vector>
#include <mesh.hh>
#include <density_grid.hh>

namespace gpuref
{
inline const char *dir()
{
	static const char *d = std::getenv("MUSIC_DUMP_DIR");
	return d;
}
inline bool on() { return dir() != nullptr; }
// pass prefix (baryon runs): every dumped tag is prefixed by pfx() ("cv_" CDM velocities, "bv_" baryon velocities, "cd_" CDM displacements, "bd_" baryon density); empty for the dm-only pipeline
inline std::string &pfx()
{
	static std::string p;
	return p;
}
// The 19-point (6th order) MG stencil reaches +-2 and +-3 cells along an axis, but red-black colouring (ix+iy+iz)%2 only decouples +-1: cells two apart have the SAME
// colour, so the threaded Gauss-Seidel sweep races (reads of cells updated concurrently) and the solution varies run to run (~1e-6 rel).  MUSIC_SERIAL_GS=1 runs the
// sweep serially (lexicographic order within each colour): the deterministic, well-defined reference.
inline bool serial_gs()
{
	static const bool s = std::getenv("MUSIC_SERIAL_GS") != nullptr;
	return s;
}

// MUSIC_DUMP_TAGS="x_0,x_1,u1@27,f@27": comma list of tags; "tag" = all levels, "tag@L" = level L only. Unset = dump everything.
inline bool want(const std::string &tag_, int level)
{
	const std::string tag = pfx() + tag_;
	static const char *e = std::getenv("MUSIC_DUMP_TAGS");
	if (!e)
		return true;
	static const std::string list = std::string(",") + e + ",";
	if (list.find("," + tag + ",") != std::string::npos)
		return true;
	return list.find("," + tag + "@" + std::to_string(level) + ",") != std::string::npos;
}

inline void logf(const char *fmt, ...)
{
	if (!on())
		return;
	static std::mutex mtx;
	std::lock_guard<std::mutex> lk(mtx);
	std::string p = std::string(dir()) + "/log.txt";
	FILE *f = std::fopen(p.c_str(), "a");
	va_list ap;
	va_start(ap, fmt);
	std::vfprintf(f, fmt, ap);
	va_end(ap);
	std::fclose(f);
}

inline void write_raw(const char *tag, int level, const std::vector<double> &buf)
{
	char name[512];
	std::snprintf(name, sizeof name, "%s/%s%s_L%02d.f64", dir(), pfx().c_str(), tag, level);
	FILE *f = std::fopen(name, "wb");
	std::fwrite(buf.data(), sizeof(double), buf.size(), f);
	std::fclose(f);
}

template <typename T>
void dump_hierarchy(const GridHierarchy<T> &h, const char *tag, bool ghosts = false, int lmin_dump = -1)
{
	if (!on())
		return;
	for (int L = (lmin_dump >= 0 ? lmin_dump : (int)h.levelmin()); L <= (int)h.levelmax(); ++L)
	{
		if (!want(std::string(tag) + (ghosts ? "_gh" : ""), L))
			continue;
		const MeshvarBnd<T> *g = h.get_grid(L);
		int nb = (int)h.m_nbnd;
		int g0 = ghosts ? -nb : 0;
		int nx = (int)g->size(0), ny = (int)g->size(1), nz = (int)g->size(2);
		int ex = ghosts ? nx + nb : nx, ey = ghosts ? ny + nb : ny, ez = ghosts ? nz + nb : nz;
		std::vector<double> buf;
		buf.reserve((size_t)(ex - g0) * (ey - g0) * (ez - g0));
		for (int i = g0; i < ex; ++i)
			for (int j = g0; j < ey; ++j)
				for (int k = g0; k < ez; ++k)
					buf.push_back((double)(*g)(i, j, k));
		std::string t = std::string(tag) + (ghosts ? "_gh" : "");
		write_raw(t.c_str(), L, buf);
		logf("D %s%s %d %d %d %d %d %d %d %d %ld %ld %ld %d\n", pfx().c_str(), t.c_str(), L, nx, ny, nz, nb, (int)g->offset(0), (int)g->offset(1), (int)g->offset(2),
				 (long)h.offset_abs(L, 0), (long)h.offset_abs(L, 1), (long)h.offset_abs(L, 2), ghosts ? 1 : 0);
	}
}

// DensityGrid (r2c padded layout): dump nx*ny*nz (drop the nzp-nz padding)
template <typename G>
void dump_density(const G &g, const char *tag, int level)
{
	if (!on() || !want(tag, level))
		return;
	std::vector<double> buf;
	buf.reserve(g.nx_ * g.ny_ * g.nz_);
	for (size_t i = 0; i < g.nx_; ++i)
		for (size_t j = 0; j < g.ny_; ++j)
			for (size_t k = 0; k < g.nz_; ++k)
				buf.push_back((double)g.data_[(i * g.ny_ + j) * g.nzp_ + k]);
	write_raw(tag, level, buf);
	logf("D %s%s %d %d %d %d 0 %d %d %d -1 -1 -1 0\n", pfx().c_str(), tag, level, (int)g.nx_, (int)g.ny_, (int)g.nz_, g.ox_, g.oy_, g.oz_);
}
} // namespace gpuref
