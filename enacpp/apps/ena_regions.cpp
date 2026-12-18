// ena_regions: the region codes exactly as ena_run sees them, and which cells the line-of-sight
// integration uses, as a Tecplot file per snapshot.
//
//   ena_regions run.toml [--snapshots all|A-B|A,B,...] [--out regions.dat] [--all-radii]
//
// For each snapshot, the boundaries file named by the run configuration is read with the same reader
// as ena_run (read_boundaries_ascii: the region column truncated to an integer, the Moscow remapping
// and the multi-ion relabelling applied where the configuration asks for them; or the HDF5 snapshot).
// Each line of sight is then followed as the flux integration follows it (src/flux.cpp):
//   - from r_lower up to the first exit from the heliosheath (regions 3/6), heliosheath_exit():
//     leaving means entering region 1, 2 or 5 after the heliosheath; a supersonic (region 4) pocket
//     inside the heliosheath is skipped, not an exit;
//   - a cell emits ENAs if it is region 3 or 6, lies inside that range, and the cell before it is not
//     region 1 or 2.
// Not modelled here: cells the streamline gap fill left empty (with unfilled_cells = "skip" they emit
// nothing; ena_run lists them), and the survival losses along the path.
//
// Output (Tecplot ASCII, one ordered zone, I = r, J = phi, K = theta plus the last theta row repeated at
// theta = 180 deg to close the grid at the south pole, point format), on the integration window
// r_lower..r_upper (--all-radii: every radius):
//   X, Y, Z (AU, simulation frame), theta, phi (deg), r (AU), region, integrated (1: the line of sight
//   reaches the cell before its exit), emitting (1: the cell produces ENAs), cut off (1: a region-3/6
//   cell beyond the exit, ignored by the integration), exit r (AU: where this line of sight leaves the
//   heliosheath; r_upper + dr if it never leaves).
// With several snapshots the files are OUT_NNN.dat. A summary per snapshot is printed: cells by region,
// emitting cells, cut-off heliosheath cells, lines of sight that re-enter the heliosheath.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "boundaries_rewrite.hpp"
#include "ena/config.hpp"
#include "ena/regions.hpp"
#include "ena/runtime.hpp"
#include "ena/snapshot.hpp"

using namespace ena;

int main(int argc, char** argv) {
  prepare_runtime();
  std::setvbuf(stdout, nullptr, _IOLBF, 0);
  try {
    if (argc < 2) {
      std::fprintf(stderr, "usage: %s run.toml [--snapshots all|A-B|A,B,...] [--out regions.dat] [--all-radii] [--set table.key=value]\n",
                   argv[0]);
      return 2;
    }
    const std::string cfg_path = argv[1];
    std::string out = "regions.dat", snapshots_arg = "0";
    bool all_radii = false;
    std::vector<std::string> overrides;  // --set table.key=value, as for ena_run
    for (int a = 2; a < argc; ++a) {
      const std::string k = argv[a];
      auto next = [&]() -> std::string {
        if (a + 1 >= argc) throw std::runtime_error(k + " needs a value");
        return argv[++a];
      };
      if (k == "--snapshots" || k == "--snapshot") snapshots_arg = next();
      else if (k == "--out") out = next();
      else if (k == "--all-radii") all_radii = true;
      else if (k == "--set") overrides.push_back(next());
      else throw std::runtime_error("unknown argument " + k);
    }
    const auto t_start = std::chrono::steady_clock::now();
    RunConfig cfg = load_config(cfg_path, overrides);
    const Grid& g = cfg.grid;
    const std::vector<std::size_t> indices = ena_topo::parse_snapshots(snapshots_arg, cfg.inputs.snapshots.size());
    const double kDeg = 3.14159265358979323846 / 180.0;
    const int kw0 = std::max(0, g.k_of(cfg.r_lower)), kw1 = std::min(g.nr - 1, g.k_of(cfg.r_upper));
    const int k0 = all_radii ? 0 : kw0, k1 = all_radii ? g.nr - 1 : kw1;
    const int nk = k1 - k0 + 1;
    std::printf("ena_regions: %s, grid %d x %d x %d, integration window r = %g..%g AU, %zu snapshot(s)\n",
                cfg_path.c_str(), g.ntheta, g.nphi, g.nr, g.r(kw0), g.r(kw1), indices.size());

    for (std::size_t si : indices) {
      Snapshot snap;
      ReadOptions ro;
      ro.verbose = false;
      std::string src;
      if (cfg.inputs.format == "hdf5") {
        snap = read_snapshot(cfg, si, ro);
        src = cfg.inputs.snapshots[si].file;
      } else {
        src = cfg.inputs.snapshots[si].boundaries;
        read_boundaries_ascii(cfg, cfg.inputs.path(src), snap, ro);
      }
      const Field3D<std::int16_t>& reg = snap.region;
      // per line of sight: the exit index, as the flux integration uses it
      std::vector<int> kexit(std::size_t(g.ntheta) * g.nphi);
      for (int t = 0; t < g.ntheta; ++t)
        for (int p = 0; p < g.nphi; ++p) kexit[std::size_t(t) * g.nphi + p] = heliosheath_exit(cfg, reg, t, p);
      auto integrated = [&](int t, int p, int k) {
        return k >= kw0 && k <= kexit[std::size_t(t) * g.nphi + p] - 1;
      };
      auto emitting = [&](int t, int p, int k) {
        if (!integrated(t, p, k)) return false;
        const int b = reg(t, p, k);
        if (b != kInnerHS && b != kOpenHS) return false;
        const int prev = reg(t, p, k > 0 ? k - 1 : g.nr - 1);  // as src/flux.cpp (index -1 wraps)
        return prev != kOuterHS && prev != kISM;
      };
      auto cut_off = [&](int t, int p, int k) {
        const int b = reg(t, p, k);
        return (b == kInnerHS || b == kOpenHS) && k >= kexit[std::size_t(t) * g.nphi + p] && k <= kw1;
      };
      // summary over the integration window
      long by_region[8] = {0, 0, 0, 0, 0, 0, 0, 0}, emit = 0, cut = 0, reentry_lines = 0;
      for (int t = 0; t < g.ntheta; ++t)
        for (int p = 0; p < g.nphi; ++p) {
          bool any_cut = false;
          for (int k = kw0; k <= kw1; ++k) {
            const int b = reg(t, p, k);
            ++by_region[(b >= 0 && b <= 6) ? b : 7];
            emit += emitting(t, p, k);
            if (cut_off(t, p, k)) { ++cut; any_cut = true; }
          }
          reentry_lines += any_cut;
        }
      std::printf("snapshot %zu (%s): cells in the window by region: 1: %ld, 2: %ld, 3: %ld, 4: %ld, 5: %ld, 6: %ld, "
                  "other: %ld; emitting %ld; region-3/6 cells cut off beyond the exit %ld (%ld lines of sight)\n",
                  si, src.c_str(), by_region[1], by_region[2], by_region[3], by_region[4], by_region[5], by_region[6],
                  by_region[0] + by_region[7], emit, cut, reentry_lines);

      std::string tec = out;
      if (indices.size() > 1) {
        char tag[16];
        std::snprintf(tag, sizeof tag, "_%03zu", si);
        tec = ena_topo::with_suffix(out, tag);
      }
      const std::string tmp = tec + ".part";
      FILE* fo = std::fopen(tmp.c_str(), "w");
      if (!fo) throw std::runtime_error("cannot write " + tmp);
      std::fprintf(fo, "# ena_regions: the regions of snapshot %zu of %s (%s) as ena_run reads them\n", si,
                   cfg_path.c_str(), src.c_str());
      std::fprintf(fo, "# integrated: the line of sight reaches the cell before it leaves the heliosheath; emitting: "
                       "region 3/6, integrated, previous cell not region 1/2; cut off: region 3/6 beyond the exit\n");
      std::fprintf(fo, "TITLE = \"regions, snapshot %zu\"\n", si);
      std::fprintf(fo, "VARIABLES = \"X AU\" \"Y AU\" \"Z AU\" \"theta\" \"phi\" \"r AU\" \"region\" \"integrated\" "
                       "\"emitting\" \"cut off\" \"exit r AU\"\n");
      std::fprintf(fo, "ZONE T=\"regions\", I=%d, J=%d, K=%d, DATAPACKING=POINT\n", nk, g.nphi, g.ntheta + 1);
      auto row = [&](int t, int p, int k, bool pole) {
        const double thd = pole ? 180.0 : g.theta(t), phd = g.phi(p), r = g.r(k);
        const double th = thd * kDeg, ph = phd * kDeg;
        const int kx = kexit[std::size_t(t) * g.nphi + p];
        std::fprintf(fo, "%.5e %.5e %.5e %g %g %g %d %d %d %d %g\n", r * std::sin(th) * std::cos(ph),
                     r * std::sin(th) * std::sin(ph), r * std::cos(th), thd, phd, r, int(reg(t, p, k)),
                     int(integrated(t, p, k)), int(emitting(t, p, k)), int(cut_off(t, p, k)), g.r(0) + kx * g.dr);
      };
      for (int t = 0; t < g.ntheta; ++t)
        for (int p = 0; p < g.nphi; ++p)
          for (int k = k0; k <= k1; ++k) row(t, p, k, false);
      for (int p = 0; p < g.nphi; ++p)
        for (int k = k0; k <= k1; ++k) row(g.ntheta - 1, p, k, true);
      const bool ok = std::ferror(fo) == 0;
      if (std::fclose(fo) != 0 || !ok) throw std::runtime_error("error writing " + tmp + " (disk full?)");
      if (std::rename(tmp.c_str(), tec.c_str()) != 0) throw std::runtime_error("cannot rename " + tmp);
      std::printf("  wrote %s (radii %g-%g AU)\n", tec.c_str(), g.r(k0), g.r(k1));
    }
    std::printf("done in %.1f s\n",
                std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count());
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 1;
  }
  return 0;
}
