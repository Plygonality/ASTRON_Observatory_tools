// Performance-critical kernels for the ASTRON Public Data Toolbox.
//
// Rules for every kernel in this file:
//   * array shapes are checked before the GIL is released;
//   * sums are accumulated in double precision, whatever the storage type;
//   * results do not depend on the number of threads (each output element is
//     owned by one thread; there are no floating-point reductions across threads);
//   * NaN and Inf inputs count as flagged samples.
#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace py = pybind11;
using cf = std::complex<float>;
using cd = std::complex<double>;
template <class T>
using arr = py::array_t<T, py::array::c_style | py::array::forcecast>;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kC = 299792458.0;

void require(bool ok, const std::string& msg) {
  if (!ok) throw std::invalid_argument(msg);
}

// ---------------------------------------------------------------- flagging
// SumThreshold (Offringa et al. 2010, MNRAS 405, 155) along one line.
// Samples flagged on entry are left out of the sums. The threshold for a window
// of M samples is chi1 / rho^log2(M).
void sum_threshold_line(const float* v, uint8_t* f, std::ptrdiff_t n, std::ptrdiff_t stride, double chi1,
                        double rho, int max_window, std::vector<uint8_t>& out) {
  out.resize(n);
  double chi = chi1;
  for (std::ptrdiff_t m = 1; m <= max_window && m <= n; m *= 2, chi /= rho) {
    for (std::ptrdiff_t i = 0; i < n; ++i) out[i] = f[i * stride];
    double sum = 0;
    std::ptrdiff_t cnt = 0;
    for (std::ptrdiff_t i = 0; i < n; ++i) {
      if (!f[i * stride]) { sum += v[i * stride]; ++cnt; }
      if (i >= m) {
        const std::ptrdiff_t j = i - m;
        if (!f[j * stride]) { sum -= v[j * stride]; --cnt; }
      }
      if (i >= m - 1 && cnt > 0 && std::fabs(sum) > chi * cnt)
        std::fill(out.begin() + (i - m + 1), out.begin() + (i + 1), uint8_t(1));
    }
    for (std::ptrdiff_t i = 0; i < n; ++i) f[i * stride] = out[i];
  }
}

// Scale-invariant rank operator (Offringa et al. 2012, A&A 539, A95), O(n).
// A sample is flagged when some interval containing it is flagged for a fraction >= 1 - eta.
void sir_line(uint8_t* f, std::ptrdiff_t n, std::ptrdiff_t stride, double eta, std::vector<double>& w,
              std::vector<double>& mx) {
  if (eta <= 0 || n == 0) return;
  w.resize(n + 1);
  mx.resize(n + 1);
  w[0] = 0;
  for (std::ptrdiff_t i = 0; i < n; ++i) w[i + 1] = w[i] + (f[i * stride] ? eta : eta - 1.0);
  mx[n] = w[n];
  for (std::ptrdiff_t i = n - 1; i >= 0; --i) mx[i] = std::max(mx[i + 1], w[i]);
  double mn = w[0];
  for (std::ptrdiff_t i = 0; i < n; ++i) {
    mn = std::min(mn, w[i]);
    if (mx[i + 1] - mn >= -1e-12) f[i * stride] = 1;
  }
}

// Gaussian smoothing that ignores flagged samples (normalised convolution), separable.
void masked_smooth(const float* v, const uint8_t* f, std::ptrdiff_t nt, std::ptrdiff_t nc, double st, double sc,
                   std::vector<float>& out) {
  auto kernel = [](double s) {
    const int h = s > 0 ? static_cast<int>(std::ceil(3 * s)) : 0;
    std::vector<double> k(h + 1);
    for (int i = 0; i <= h; ++i) k[i] = s > 0 ? std::exp(-0.5 * i * i / (s * s)) : 1.0;
    return k;
  };
  const auto kt = kernel(st), kc = kernel(sc);
  const std::ptrdiff_t ht = static_cast<std::ptrdiff_t>(kt.size()) - 1, hc = static_cast<std::ptrdiff_t>(kc.size()) - 1;
  std::vector<double> num(nt * nc), den(nt * nc);
  for (std::ptrdiff_t t = 0; t < nt; ++t)
    for (std::ptrdiff_t c = 0; c < nc; ++c) {
      double a = 0, b = 0;
      for (std::ptrdiff_t k = std::max<std::ptrdiff_t>(0, c - hc); k <= std::min(nc - 1, c + hc); ++k)
        if (!f[t * nc + k]) { const double w = kc[std::abs(k - c)]; a += w * v[t * nc + k]; b += w; }
      num[t * nc + c] = a;
      den[t * nc + c] = b;
    }
  out.assign(nt * nc, 0.f);
  std::vector<double> a(nc), b(nc);
  for (std::ptrdiff_t t = 0; t < nt; ++t) {
    std::fill(a.begin(), a.end(), 0.0);
    std::fill(b.begin(), b.end(), 0.0);
    for (std::ptrdiff_t k = std::max<std::ptrdiff_t>(0, t - ht); k <= std::min(nt - 1, t + ht); ++k) {
      const double w = kt[std::abs(k - t)];
      for (std::ptrdiff_t c = 0; c < nc; ++c) { a[c] += w * num[k * nc + c]; b[c] += w * den[k * nc + c]; }
    }
    for (std::ptrdiff_t c = 0; c < nc; ++c) out[t * nc + c] = b[c] > 1e-9 ? static_cast<float>(a[c] / b[c]) : 0.f;
  }
}

// Median and scaled MAD of the unflagged samples.
bool median_mad(const std::vector<float>& r, const uint8_t* f, std::vector<float>& buf, double& med, double& sig) {
  buf.clear();
  for (size_t i = 0; i < r.size(); ++i) if (!f[i]) buf.push_back(r[i]);
  if (buf.size() < 8) return false;
  auto mid = buf.begin() + buf.size() / 2;
  std::nth_element(buf.begin(), mid, buf.end());
  med = *mid;
  for (auto& x : buf) x = std::fabs(x - static_cast<float>(med));
  std::nth_element(buf.begin(), mid, buf.end());
  sig = 1.4826 * *mid;
  return sig > 0;
}

py::array_t<uint8_t> flag_rfi(arr<float> amp, arr<uint8_t> flags, double base, double rho, int max_window,
                              int iterations, double smooth_t, double smooth_c, double eta_t, double eta_c) {
  require(amp.ndim() == 3, "amp must have shape (n_baseline, n_time, n_chan)");
  require(flags.ndim() == 3 && flags.shape(0) == amp.shape(0) && flags.shape(1) == amp.shape(1) &&
              flags.shape(2) == amp.shape(2), "flags must have the same shape as amp");
  require(base > 0 && rho > 1 && max_window >= 1 && iterations >= 1, "invalid SumThreshold parameters");
  require(eta_t >= 0 && eta_t < 1 && eta_c >= 0 && eta_c < 1, "eta must lie in [0, 1)");
  const std::ptrdiff_t nb = amp.shape(0), nt = amp.shape(1), nc = amp.shape(2), n = nt * nc;
  py::array_t<uint8_t> result({nb, nt, nc});
  const float* A = amp.data();
  const uint8_t* F = flags.data();
  uint8_t* R = result.mutable_data();
  {
    py::gil_scoped_release release;
#pragma omp parallel for schedule(dynamic)
    for (std::ptrdiff_t b = 0; b < nb; ++b) {
      const float* v = A + b * n;
      std::vector<uint8_t> orig(n), work(n), tmp;
      std::vector<float> clean(n), bg, resid(n), buf;
      std::vector<double> w, mx;
      for (std::ptrdiff_t i = 0; i < n; ++i) {
        const bool bad = F[b * n + i] || !std::isfinite(v[i]);
        orig[i] = bad;
        clean[i] = bad ? 0.f : v[i];
      }
      work = orig;
      for (int it = 0; it < iterations; ++it) {
        // Early iterations use a higher threshold, so strong RFI is removed before the
        // background is estimated for weak RFI.
        const double factor = std::pow(2.0, iterations - 1 - it);
        // The residual is smoothed once more ("twicing"). A single pass is biased where the kernel is cut off
        // by the edge of the band, and that bias alone would trigger the long windows.
        masked_smooth(clean.data(), work.data(), nt, nc, smooth_t, smooth_c, bg);
        for (std::ptrdiff_t i = 0; i < n; ++i) resid[i] = clean[i] - bg[i];
        masked_smooth(resid.data(), work.data(), nt, nc, smooth_t, smooth_c, bg);
        for (std::ptrdiff_t i = 0; i < n; ++i) resid[i] -= bg[i];
        double med, sig;
        if (!median_mad(resid, work.data(), buf, med, sig)) break;
        for (auto& x : resid) x -= static_cast<float>(med);
        const double chi = base * factor * sig;
        std::vector<uint8_t> ft = orig, fc = orig;
        for (std::ptrdiff_t c = 0; c < nc; ++c)
          sum_threshold_line(resid.data() + c, ft.data() + c, nt, nc, chi, rho, max_window, tmp);
        for (std::ptrdiff_t t = 0; t < nt; ++t)
          sum_threshold_line(resid.data() + t * nc, fc.data() + t * nc, nc, 1, chi, rho, max_window, tmp);
        for (std::ptrdiff_t i = 0; i < n; ++i) work[i] = ft[i] | fc[i];
      }
      for (std::ptrdiff_t c = 0; c < nc; ++c) sir_line(work.data() + c, nt, nc, eta_t, w, mx);
      for (std::ptrdiff_t t = 0; t < nt; ++t) sir_line(work.data() + t * nc, nc, 1, eta_c, w, mx);
      std::copy(work.begin(), work.end(), R + b * n);
    }
  }
  return result;
}

py::array_t<uint8_t> sir_operator(arr<uint8_t> flags, double eta) {
  require(flags.ndim() == 1, "flags must be one-dimensional");
  require(eta >= 0 && eta < 1, "eta must lie in [0, 1)");
  py::array_t<uint8_t> out(flags.shape(0));
  std::copy(flags.data(), flags.data() + flags.size(), out.mutable_data());
  std::vector<double> w, mx;
  sir_line(out.mutable_data(), flags.shape(0), 1, eta, w, mx);
  return out;
}

// -------------------------------------------------------------- prediction
// Direct Fourier prediction of Stokes I for point and Gaussian components:
//   V(u,v,w) = sum_s S_s(nu) G_s(u,v) exp(+2 pi i (u l + v m + w (n-1)) / lambda)
// with uvw in metres as stored in a Measurement Set (antenna2 - antenna1). The positive sign is the convention
// of LOFAR and CASA Measurement Sets; tests/test_wsclean.py checks it against WSClean's own prediction.
// Used as the reference the gridders are tested against, and for small sky models.
py::array_t<cd> dft_predict(arr<double> uvw, arr<double> freq, arr<double> lmn, arr<double> flux, arr<double> shape) {
  require(uvw.ndim() == 2 && uvw.shape(1) == 3, "uvw must have shape (n_row, 3)");
  require(freq.ndim() == 1, "freq must be one-dimensional");
  require(lmn.ndim() == 2 && lmn.shape(1) == 3, "lmn must have shape (n_src, 3) holding l, m, n-1");
  require(flux.ndim() == 2 && flux.shape(0) == lmn.shape(0) && flux.shape(1) == freq.shape(0),
          "flux must have shape (n_src, n_chan)");
  require(shape.ndim() == 2 && shape.shape(0) == lmn.shape(0) && shape.shape(1) == 3,
          "shape must have shape (n_src, 3): major FWHM, minor FWHM, position angle (rad)");
  const std::ptrdiff_t nr = uvw.shape(0), nf = freq.shape(0), ns = lmn.shape(0);
  py::array_t<cd> out({nr, nf});
  const double *U = uvw.data(), *N = freq.data(), *L = lmn.data(), *S = flux.data(), *G = shape.data();
  cd* O = out.mutable_data();
  {
    py::gil_scoped_release release;
    const double gfac = kPi * kPi / (4.0 * std::log(2.0));
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t r = 0; r < nr; ++r) {
      const double u = U[3 * r], v = U[3 * r + 1], w = U[3 * r + 2];
      std::vector<double> re(nf, 0.0), im(nf, 0.0);
      for (std::ptrdiff_t s = 0; s < ns; ++s) {
        const double tau = 2.0 * kPi * (u * L[3 * s] + v * L[3 * s + 1] + w * L[3 * s + 2]) / kC;
        double q = 0;
        if (G[3 * s] > 0) {
          // The position angle runs from north (m) through east (l).
          const double sp = std::sin(G[3 * s + 2]), cp = std::cos(G[3 * s + 2]);
          const double a = (u * sp + v * cp) * G[3 * s], b = (u * cp - v * sp) * G[3 * s + 1];
          q = gfac * (a * a + b * b) / (kC * kC);
        }
        for (std::ptrdiff_t f = 0; f < nf; ++f) {
          const double ph = tau * N[f];
          const double amp = S[s * nf + f] * (q > 0 ? std::exp(-q * N[f] * N[f]) : 1.0);
          re[f] += amp * std::cos(ph);
          im[f] += amp * std::sin(ph);
        }
      }
      for (std::ptrdiff_t f = 0; f < nf; ++f) O[r * nf + f] = cd(re[f], im[f]);
    }
  }
  return out;
}

// ------------------------------------------------------------- gain solver
// Solve the Hermitian positive (semi)definite system H x = b by Cholesky, with a relative ridge.
bool solve_hermitian(std::vector<cd>& H, std::vector<cd>& b, int n) {
  double tr = 0;
  for (int i = 0; i < n; ++i) tr += H[i * n + i].real();
  if (!(tr > 0)) return false;
  const double ridge = 1e-12 * tr / n;
  for (int j = 0; j < n; ++j) {
    double d = H[j * n + j].real() + ridge;
    for (int k = 0; k < j; ++k) d -= std::norm(H[j * n + k]);
    if (!(d > ridge * 1e-3)) return false;
    const double l = std::sqrt(d);
    H[j * n + j] = l;
    for (int i = j + 1; i < n; ++i) {
      cd s = H[i * n + j];
      for (int k = 0; k < j; ++k) s -= H[i * n + k] * std::conj(H[j * n + k]);
      H[i * n + j] = s / l;
    }
  }
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < i; ++k) b[i] -= H[i * n + k] * b[k];
    b[i] /= H[i * n + i].real();
  }
  for (int i = n - 1; i >= 0; --i) {
    for (int k = i + 1; k < n; ++k) b[i] -= std::conj(H[k * n + i]) * b[k];
    b[i] /= H[i * n + i].real();
  }
  return true;
}

// Alternating-direction gain solver for V_pq = sum_d g_pd M_pq,d conj(g_qd).
// With one direction this is StEFCal (Salvini & Wijnholds 2014, A&A 571, A97). With several, each antenna's
// gains for all directions are solved jointly while the other antennas are held fixed.
//
// The data are first reduced to per-baseline sums
//     A_d  = sum w V conj(M_d),     C_d'd = sum w M_d' conj(M_d),
// so the cost of an iteration does not depend on the number of time and frequency samples.
py::tuple solve_gains(arr<cf> vis, arr<cf> model, arr<float> weight, arr<int32_t> ant1, arr<int32_t> ant2,
                      arr<int32_t> row_sol, arr<int32_t> chan_sol, int n_ant, int max_iter, double tol,
                      const std::string& mode, int min_baselines) {
  require(vis.ndim() == 3, "vis must have shape (n_row, n_chan, n_pol)");
  require(model.ndim() == 4, "model must have shape (n_dir, n_row, n_chan, n_pol)");
  const std::ptrdiff_t nr = vis.shape(0), nc = vis.shape(1), np = vis.shape(2), nd = model.shape(0);
  require(model.shape(1) == nr && model.shape(2) == nc && model.shape(3) == np, "model does not match vis");
  require(weight.ndim() == 3 && weight.shape(0) == nr && weight.shape(1) == nc && weight.shape(2) == np,
          "weight does not match vis");
  require(ant1.size() == nr && ant2.size() == nr && row_sol.size() == nr, "per-row arrays do not match vis");
  require(chan_sol.size() == nc, "chan_sol must have one entry per channel");
  require(n_ant >= 2 && nd >= 1 && nd <= 64, "need at least 2 antennas and 1 to 64 directions");
  const int kind = mode == "complex" ? 0 : mode == "phase" ? 1 : mode == "amplitude" ? 2 : -1;
  require(kind >= 0, "mode must be 'complex', 'phase' or 'amplitude'");
  int nts = 0, ncs = 0;
  const int32_t *P1 = ant1.data(), *P2 = ant2.data(), *RS = row_sol.data(), *CS = chan_sol.data();
  for (std::ptrdiff_t r = 0; r < nr; ++r) {
    require(P1[r] >= 0 && P1[r] < n_ant && P2[r] >= 0 && P2[r] < n_ant, "antenna index out of range");
    require(RS[r] >= 0, "row_sol must not be negative");
    nts = std::max(nts, RS[r] + 1);
  }
  for (std::ptrdiff_t c = 0; c < nc; ++c) { require(CS[c] >= 0, "chan_sol must not be negative"); ncs = std::max(ncs, CS[c] + 1); }

  std::vector<std::vector<std::ptrdiff_t>> rows(nts), chans(ncs);
  for (std::ptrdiff_t r = 0; r < nr; ++r) if (P1[r] != P2[r]) rows[RS[r]].push_back(r);
  for (std::ptrdiff_t c = 0; c < nc; ++c) chans[CS[c]].push_back(c);

  const std::vector<std::ptrdiff_t> gs{nts, ncs, n_ant, nd, np}, ss{nts, ncs, np};
  py::array_t<cd> gains(gs);
  py::array_t<double> gerr(gs), chi2(ss);
  py::array_t<int32_t> niter(ss);
  py::array_t<int64_t> nsamp(ss);
  cd* Gp = gains.mutable_data();
  double *Ep = gerr.mutable_data(), *Xp = chi2.mutable_data();
  int32_t* Ip = niter.mutable_data();
  int64_t* Np = nsamp.mutable_data();
  const cf *V = vis.data(), *M = model.data();
  const float* W = weight.data();
  const double nan = std::nan("");
  {
    py::gil_scoped_release release;
    // One loop over all solutions instead of three with collapse(3), which Microsoft's compiler does not have.
    const std::ptrdiff_t nsol = static_cast<std::ptrdiff_t>(nts) * ncs * np;
#pragma omp parallel for schedule(dynamic)
    for (std::ptrdiff_t sol = 0; sol < nsol; ++sol) {
          const std::ptrdiff_t p = sol % np;
          const int cs = static_cast<int>(sol / np % ncs), ts = static_cast<int>(sol / np / ncs);
          const size_t nbl = static_cast<size_t>(n_ant) * n_ant;
          std::vector<cd> A(nbl * nd), C(nbl * nd * nd);
          std::vector<int64_t> cnt(nbl, 0);
          std::vector<double> pow2(nbl, 0.0);
          int64_t used = 0;
          std::vector<cd> m(nd);
          for (auto r : rows[ts]) {
            const size_t bl = static_cast<size_t>(P1[r]) * n_ant + P2[r];
            for (auto c : chans[cs]) {
              const std::ptrdiff_t k = (r * nc + c) * np + p;
              const double w = W[k];
              const cd v(V[k]);
              if (!(w > 0) || !std::isfinite(w) || !std::isfinite(v.real()) || !std::isfinite(v.imag())) continue;
              bool ok = true;
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                m[d] = cd(M[d * nr * nc * np + k]);
                ok = ok && std::isfinite(m[d].real()) && std::isfinite(m[d].imag());
              }
              if (!ok) continue;
              pow2[bl] += w * std::norm(v);
              ++used;
              ++cnt[bl];
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                A[bl * nd + d] += w * v * std::conj(m[d]);
                for (std::ptrdiff_t e = 0; e < nd; ++e) C[(bl * nd + e) * nd + d] += w * m[e] * std::conj(m[d]);
              }
            }
          }
          // Fold both orientations of each baseline together so that (p,q) and (q,p) hold the same information.
          for (int i = 0; i < n_ant; ++i)
            for (int j = i + 1; j < n_ant; ++j) {
              const size_t x = static_cast<size_t>(i) * n_ant + j, y = static_cast<size_t>(j) * n_ant + i;
              cnt[x] = cnt[y] = cnt[x] + cnt[y];
              pow2[x] += pow2[y];
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                const cd a = A[x * nd + d] + std::conj(A[y * nd + d]);
                A[x * nd + d] = a;
                A[y * nd + d] = std::conj(a);
              }
              for (std::ptrdiff_t q = 0; q < nd * nd; ++q) {
                const cd a = C[x * nd * nd + q] + std::conj(C[y * nd * nd + q]);
                C[x * nd * nd + q] = a;
                C[y * nd * nd + q] = std::conj(a);
              }
            }
          std::vector<uint8_t> good(n_ant, 1);
          for (bool changed = true; changed;) {  // antennas without enough usable baselines drop out
            changed = false;
            for (int i = 0; i < n_ant; ++i) {
              if (!good[i]) continue;
              int n = 0;
              for (int j = 0; j < n_ant; ++j) n += good[j] && j != i && cnt[static_cast<size_t>(i) * n_ant + j] > 0;
              if (n < min_baselines) { good[i] = 0; changed = true; }
            }
          }
          std::vector<cd> g(static_cast<size_t>(n_ant) * nd, cd(1, 0)), gn(g), H(nd * nd), b(nd);
          // Start from the amplitude that matches the total model power. A unit start is far off for uncalibrated data.
          double num = 0, den = 0;
          for (size_t x = 0; x < nbl; ++x) {
            for (std::ptrdiff_t d = 0; d < nd; ++d) num += std::abs(A[x * nd + d]);
            for (std::ptrdiff_t d = 0; d < nd; ++d) den += C[(x * nd + d) * nd + d].real();
          }
          const double start = kind == 1 || !(num > 0) || !(den > 0) ? 1.0 : std::sqrt(num / den);
          for (auto& x : g) x = start;
          int it = 0;
          bool converged = false;
          auto normal = [&](int i, const std::vector<cd>& gg) {
            std::fill(H.begin(), H.end(), cd(0));
            std::fill(b.begin(), b.end(), cd(0));
            for (int j = 0; j < n_ant; ++j) {
              const size_t x = static_cast<size_t>(i) * n_ant + j;
              if (j == i || !good[j] || !cnt[x]) continue;
              const cd* gq = &gg[static_cast<size_t>(j) * nd];
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                b[d] += gq[d] * A[x * nd + d];
                for (std::ptrdiff_t e = 0; e < nd; ++e) H[d * nd + e] += std::conj(gq[e]) * gq[d] * C[(x * nd + e) * nd + d];
              }
            }
          };
          for (it = 1; it <= max_iter && used > 0; ++it) {
            double diff = 0, tot = 0;
            for (int i = 0; i < n_ant; ++i) {
              if (!good[i]) continue;
              normal(i, g);
              const bool ok = solve_hermitian(H, b, static_cast<int>(nd));
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                cd x = ok ? b[d] : g[i * nd + d];
                if (kind == 1) { const double a = std::abs(x); x = a > 0 ? x / a : cd(1, 0); }
                if (kind == 2) x = std::abs(x);
                gn[i * nd + d] = x;
              }
            }
            // Averaging every second iterate is what makes the alternating scheme converge.
            const bool avg = it % 2 == 0;
            for (int i = 0; i < n_ant; ++i) {
              if (!good[i]) continue;
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                cd x = avg ? 0.5 * (gn[i * nd + d] + g[i * nd + d]) : gn[i * nd + d];
                if (kind == 1) { const double a = std::abs(x); x = a > 0 ? x / a : cd(1, 0); }
                diff += std::norm(x - g[i * nd + d]);
                tot += std::norm(x);
                g[i * nd + d] = x;
              }
            }
            if (avg && diff <= tol * tol * tot) { converged = true; break; }
          }
          // chi^2 from the reduced sums, and 1-sigma errors from the diagonal of the normal matrix.
          // Baselines to antennas that dropped out are left out of both the chi^2 and the sample count.
          double x2 = 0;
          int64_t fitted = 0;
          for (int i = 0; i < n_ant; ++i)
            for (int j = i + 1; j < n_ant; ++j) {
              const size_t x = static_cast<size_t>(i) * n_ant + j;
              if (!good[i] || !good[j] || !cnt[x]) continue;
              x2 += pow2[x];
              fitted += cnt[x];
              for (std::ptrdiff_t d = 0; d < nd; ++d) {
                const cd gd = g[i * nd + d] * std::conj(g[j * nd + d]);
                x2 -= 2 * (std::conj(gd) * A[x * nd + d]).real();
                for (std::ptrdiff_t e = 0; e < nd; ++e)
                  x2 += (g[i * nd + e] * std::conj(g[j * nd + e]) * std::conj(gd) * C[(x * nd + e) * nd + d]).real();
              }
            }
          for (int i = 0; i < n_ant; ++i) {
            if (good[i] && used > 0) normal(i, g);
            for (std::ptrdiff_t d = 0; d < nd; ++d) {
              const std::ptrdiff_t o = (((static_cast<std::ptrdiff_t>(ts) * ncs + cs) * n_ant + i) * nd + d) * np + p;
              const bool ok = good[i] && used > 0;
              Gp[o] = ok ? g[i * nd + d] : cd(nan, nan);
              Ep[o] = ok && H[d * nd + d].real() > 0 ? 1.0 / std::sqrt(H[d * nd + d].real()) : nan;
            }
          }
          Xp[sol] = fitted > 0 ? std::max(0.0, x2) : nan;
          Ip[sol] = converged ? it : -std::min(it, max_iter);
          Np[sol] = fitted;
        }
  }
  return py::make_tuple(gains, gerr, chi2, niter, nsamp);
}

// --------------------------------------------------------------- averaging
// Weighted average onto (out_row, chan / chan_factor). Flagged and non-finite samples carry no weight.
py::tuple average_vis(arr<cf> vis, arr<float> weight, arr<uint8_t> flag, arr<int64_t> out_row, int64_t n_out, int chan_factor) {
  require(vis.ndim() == 3, "vis must have shape (n_row, n_chan, n_pol)");
  const std::ptrdiff_t nr = vis.shape(0), nc = vis.shape(1), np = vis.shape(2);
  require(weight.size() == vis.size() && flag.size() == vis.size(), "weight and flag must match vis");
  require(out_row.size() == nr && n_out > 0 && chan_factor > 0, "invalid averaging arguments");
  const std::ptrdiff_t no = (nc + chan_factor - 1) / chan_factor;
  std::vector<std::vector<std::ptrdiff_t>> rows(n_out);
  for (std::ptrdiff_t r = 0; r < nr; ++r) {
    const int64_t o = out_row.data()[r];
    require(o >= 0 && o < n_out, "out_row index out of range");
    rows[o].push_back(r);
  }
  py::array_t<cf> ov({static_cast<std::ptrdiff_t>(n_out), no, np});
  py::array_t<float> ow({static_cast<std::ptrdiff_t>(n_out), no, np});
  const cf* V = vis.data();
  const float* W = weight.data();
  const uint8_t* F = flag.data();
  cf* OV = ov.mutable_data();
  float* OW = ow.mutable_data();
  {
    py::gil_scoped_release release;
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t o = 0; o < static_cast<std::ptrdiff_t>(n_out); ++o) {
      std::vector<cd> s(no * np);
      std::vector<double> sw(no * np, 0.0);
      for (auto r : rows[o])
        for (std::ptrdiff_t c = 0; c < nc; ++c)
          for (std::ptrdiff_t p = 0; p < np; ++p) {
            const std::ptrdiff_t k = (r * nc + c) * np + p, q = (c / chan_factor) * np + p;
            const double w = W[k];
            if (F[k] || !(w > 0) || !std::isfinite(V[k].real()) || !std::isfinite(V[k].imag())) continue;
            s[q] += w * cd(V[k]);
            sw[q] += w;
          }
      for (std::ptrdiff_t q = 0; q < no * np; ++q) {
        OV[o * no * np + q] = sw[q] > 0 ? cf(s[q] / sw[q]) : cf(0, 0);
        OW[o * no * np + q] = static_cast<float>(sw[q]);
      }
    }
  }
  return py::make_tuple(ov, ow);
}

// ---------------------------------------------------------------- RM-CLEAN
// Hogbom-style RM-CLEAN (Heald, Braun & Edmonds 2009, A&A 503, 409) for each sight line.
// rmsf is sampled on lags -(n_phi-1) .. (n_phi-1) with the same spacing as the FDF.
py::tuple rm_clean(arr<cd> fdf, arr<cd> rmsf, arr<double> threshold, double gain, int max_iter) {
  require(fdf.ndim() == 2, "fdf must have shape (n_pix, n_phi)");
  const std::ptrdiff_t npix = fdf.shape(0), nphi = fdf.shape(1);
  require(rmsf.ndim() == 1 && rmsf.shape(0) == 2 * nphi - 1, "rmsf must have 2 n_phi - 1 samples");
  require(threshold.size() == npix, "threshold must have one value per pixel");
  require(gain > 0 && gain <= 1 && max_iter >= 0, "invalid gain or max_iter");
  py::array_t<cd> resid({npix, nphi}), comp({npix, nphi});
  py::array_t<int32_t> nit(npix);
  const cd *F = fdf.data(), *B = rmsf.data();
  const double* T = threshold.data();
  cd *R = resid.mutable_data(), *C = comp.mutable_data();
  int32_t* N = nit.mutable_data();
  {
    py::gil_scoped_release release;
#pragma omp parallel for schedule(dynamic, 64)
    for (std::ptrdiff_t i = 0; i < npix; ++i) {
      cd *r = R + i * nphi, *c = C + i * nphi;
      std::copy(F + i * nphi, F + (i + 1) * nphi, r);
      std::fill(c, c + nphi, cd(0));
      int it = 0;
      for (; it < max_iter; ++it) {
        std::ptrdiff_t k = -1;
        double best = T[i] * T[i];
        for (std::ptrdiff_t j = 0; j < nphi; ++j) {
          const double a = std::norm(r[j]);
          if (a > best) { best = a; k = j; }
        }
        if (k < 0) break;  // also taken when every sample is NaN
        const cd x = gain * r[k];
        c[k] += x;
        for (std::ptrdiff_t j = 0; j < nphi; ++j) r[j] -= x * B[j - k + nphi - 1];
      }
      N[i] = it;
    }
  }
  return py::make_tuple(resid, comp, nit);
}

// ----------------------------------------------------------- dedispersion
// Incoherent dedispersion by direct summation: out[d, t] = sum_c data[c, t + delay[d, c]].
// Only the n_time - max(delay) samples that every channel covers are returned.
py::array_t<float> dedisperse(arr<float> data, arr<int64_t> delay) {
  require(data.ndim() == 2 && delay.ndim() == 2 && delay.shape(1) == data.shape(0),
          "data must have shape (n_chan, n_time) and delay (n_dm, n_chan)");
  const std::ptrdiff_t nc = data.shape(0), nt = data.shape(1), ndm = delay.shape(0);
  const int64_t* D = delay.data();
  int64_t mx = 0;
  for (std::ptrdiff_t i = 0; i < delay.size(); ++i) { require(D[i] >= 0, "delays must not be negative"); mx = std::max(mx, D[i]); }
  require(mx < nt, "the largest delay exceeds the length of the data");
  const std::ptrdiff_t no = nt - mx;
  py::array_t<float> out({ndm, no});
  const float* X = data.data();
  float* O = out.mutable_data();
  {
    py::gil_scoped_release release;
#pragma omp parallel for schedule(static)
    for (std::ptrdiff_t d = 0; d < ndm; ++d) {
      std::vector<double> s(no, 0.0);
      for (std::ptrdiff_t c = 0; c < nc; ++c) {
        const float* x = X + c * nt + D[d * nc + c];
        for (std::ptrdiff_t t = 0; t < no; ++t) s[t] += x[t];
      }
      for (std::ptrdiff_t t = 0; t < no; ++t) O[d * no + t] = static_cast<float>(s[t]);
    }
  }
  return out;
}

// ---------------------------------------------------------- Hogbom CLEAN
// Reference deconvolver for quick-look images and tests. Production imaging uses WSClean.
py::tuple hogbom(arr<double> dirty, arr<double> psf, arr<uint8_t> mask, double gain, double threshold, int max_iter) {
  require(dirty.ndim() == 2 && psf.ndim() == 2, "dirty and psf must be two-dimensional");
  const std::ptrdiff_t ny = dirty.shape(0), nx = dirty.shape(1), py_ = psf.shape(0), px = psf.shape(1);
  require(mask.ndim() == 2 && mask.shape(0) == ny && mask.shape(1) == nx, "mask must match dirty");
  require(gain > 0 && gain <= 1, "gain must lie in (0, 1]");
  py::array_t<double> resid({ny, nx}), model({ny, nx});
  double *R = resid.mutable_data(), *Mo = model.mutable_data();
  std::copy(dirty.data(), dirty.data() + ny * nx, R);
  std::fill(Mo, Mo + ny * nx, 0.0);
  const double* P = psf.data();
  const uint8_t* K = mask.data();
  int it = 0;
  {
    py::gil_scoped_release release;
    const std::ptrdiff_t cy = py_ / 2, cx = px / 2;
    std::vector<double> rowmax(ny);
    std::vector<std::ptrdiff_t> rowarg(ny);
    for (; it < max_iter; ++it) {
#pragma omp parallel for schedule(static)
      for (std::ptrdiff_t y = 0; y < ny; ++y) {
        double b = -1;
        std::ptrdiff_t a = -1;
        for (std::ptrdiff_t x = 0; x < nx; ++x)
          if (K[y * nx + x] && std::fabs(R[y * nx + x]) > b) { b = std::fabs(R[y * nx + x]); a = x; }
        rowmax[y] = b;
        rowarg[y] = a;
      }
      const std::ptrdiff_t y0 = std::max_element(rowmax.begin(), rowmax.end()) - rowmax.begin(), x0 = rowarg[y0];
      if (x0 < 0 || rowmax[y0] <= threshold) break;
      const double f = gain * R[y0 * nx + x0];
      Mo[y0 * nx + x0] += f;
      const std::ptrdiff_t ya = std::max<std::ptrdiff_t>(0, y0 - cy), yb = std::min(ny, y0 - cy + py_);
      const std::ptrdiff_t xa = std::max<std::ptrdiff_t>(0, x0 - cx), xb = std::min(nx, x0 - cx + px);
#pragma omp parallel for schedule(static)
      for (std::ptrdiff_t y = ya; y < yb; ++y)
        for (std::ptrdiff_t x = xa; x < xb; ++x) R[y * nx + x] -= f * P[(y - y0 + cy) * px + (x - x0 + cx)];
    }
  }
  return py::make_tuple(model, resid, it);
}

int max_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

void set_threads(int n) {
  require(n >= 1, "the number of threads must be positive");
#ifdef _OPENMP
  omp_set_num_threads(n);
#endif
}

}  // namespace

PYBIND11_MODULE(_kernels, m) {
  m.doc() = "C++ kernels of the ASTRON Public Data Toolbox. Use the Python wrappers; these functions check shapes only.";
  m.def("flag_rfi", &flag_rfi, py::arg("amp"), py::arg("flags"), py::arg("base"), py::arg("rho"), py::arg("max_window"),
        py::arg("iterations"), py::arg("smooth_t"), py::arg("smooth_c"), py::arg("eta_t"), py::arg("eta_c"));
  m.def("sir_operator", &sir_operator, py::arg("flags"), py::arg("eta"));
  m.def("dft_predict", &dft_predict, py::arg("uvw"), py::arg("freq"), py::arg("lmn"), py::arg("flux"), py::arg("shape"));
  m.def("solve_gains", &solve_gains, py::arg("vis"), py::arg("model"), py::arg("weight"), py::arg("ant1"), py::arg("ant2"),
        py::arg("row_sol"), py::arg("chan_sol"), py::arg("n_ant"), py::arg("max_iter"), py::arg("tol"), py::arg("mode"),
        py::arg("min_baselines"));
  m.def("average_vis", &average_vis, py::arg("vis"), py::arg("weight"), py::arg("flag"), py::arg("out_row"), py::arg("n_out"),
        py::arg("chan_factor"));
  m.def("rm_clean", &rm_clean, py::arg("fdf"), py::arg("rmsf"), py::arg("threshold"), py::arg("gain"), py::arg("max_iter"));
  m.def("dedisperse", &dedisperse, py::arg("data"), py::arg("delay"));
  m.def("hogbom", &hogbom, py::arg("dirty"), py::arg("psf"), py::arg("mask"), py::arg("gain"), py::arg("threshold"),
        py::arg("max_iter"));
  m.def("max_threads", &max_threads);
  m.def("set_threads", &set_threads, py::arg("n"));
}
