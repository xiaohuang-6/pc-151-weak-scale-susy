// Independent zero-dependency ISO C++17 numerical cross-check for PC-151.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror scripts/crosscheck.cpp -o crosscheck_bin
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr long double PI = 3.141592653589793238462643383279502884L;

// 16-point Gauss-Legendre rule on [-1, 1]
constexpr int GL_N = 16;
std::pair<std::array<long double, GL_N>, std::array<long double, GL_N>> gauss_legendre_16() {
    std::array<long double, GL_N> x{}, w{};
    constexpr int m = (GL_N + 1) / 2;
    for (int i = 0; i < m; ++i) {
        long double z = std::cos(PI * (i + 0.75L) / (GL_N + 0.5L));
        long double pp = 0.0L;
        for (int iter = 0; iter < 100; ++iter) {
            long double p1 = 1.0L, p2 = 0.0L;
            for (int j = 1; j <= GL_N; ++j) {
                long double p3 = p2;
                p2 = p1;
                p1 = ((2.0L * j - 1.0L) * z * p2 - (j - 1.0L) * p3) / j;
            }
            pp = GL_N * (z * p1 - p2) / (z * z - 1.0L);
            long double z1 = z;
            z = z1 - p1 / pp;
            if (std::fabsl(z - z1) < 1e-19L) break;
        }
        x[i] = -z;
        x[GL_N - 1 - i] = z;
        long double wi = 2.0L / ((1.0L - z * z) * pp * pp);
        w[i] = wi;
        w[GL_N - 1 - i] = wi;
    }
    return {x, w};
}

template <typename F>
long double gl_integrate(F fn, long double a, long double b, int panels) {
    static const auto gl = gauss_legendre_16();
    long double sum = 0.0L;
    long double h = (b - a) / panels;
    for (int p = 0; p < panels; ++p) {
        long double x0 = a + p * h;
        long double mid = x0 + 0.5L * h;
        long double half = 0.5L * h;
        long double ps = 0.0L;
        for (int i = 0; i < GL_N; ++i) {
            ps += gl.second[i] * fn(mid + half * gl.first[i]);
        }
        sum += half * ps;
    }
    return sum;
}

// 4x4 real symmetric Jacobi eigendecomposition (returns |eigenvalues| sorted ascending)
std::array<long double, 4> sym4_abs_eigs(std::array<std::array<long double, 4>, 4> A) {
    for (int sweep = 0; sweep < 100; ++sweep) {
        long double max_off = 0.0L;
        int p = 0, q = 1;
        for (int i = 0; i < 4; ++i) {
            for (int j = i + 1; j < 4; ++j) {
                long double v = std::fabsl(A[i][j]);
                if (v > max_off) {
                    max_off = v;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-18L) break;
        long double diff = A[q][q] - A[p][p];
        long double t;
        if (std::fabsl(A[p][q]) < std::fabsl(diff) * 1e-22L) {
            t = A[p][q] / diff;
        } else {
            long double phi = diff / (2.0L * A[p][q]);
            t = 1.0L / (std::fabsl(phi) + std::sqrt(phi * phi + 1.0L));
            if (phi < 0.0L) t = -t;
        }
        long double c = 1.0L / std::sqrt(1.0L + t * t);
        long double s = t * c;
        long double app = A[p][p], aqq = A[q][q], apq = A[p][q];
        A[p][p] = app - t * apq;
        A[q][q] = aqq + t * apq;
        A[p][q] = A[q][p] = 0.0L;
        for (int k = 0; k < 4; ++k) {
            if (k != p && k != q) {
                long double akp = A[k][p], akq = A[k][q];
                A[k][p] = A[p][k] = c * akp - s * akq;
                A[k][q] = A[q][k] = s * akp + c * akq;
            }
        }
    }
    std::array<long double, 4> e{std::fabsl(A[0][0]), std::fabsl(A[1][1]), std::fabsl(A[2][2]), std::fabsl(A[3][3])};
    std::sort(e.begin(), e.end());
    return e;
}

std::array<long double, 2> chargino_masses(long double M2, long double mu, long double tanb, long double mW) {
    long double cb = 1.0L / std::sqrt(1.0L + tanb * tanb);
    long double sb = tanb * cb;
    long double rt2 = std::sqrt(2.0L);
    long double x00 = M2, x01 = rt2 * sb * mW, x10 = rt2 * cb * mW, x11 = mu;
    long double tr = x00 * x00 + x01 * x01 + x10 * x10 + x11 * x11;
    long double det = x00 * x11 - x01 * x10;
    long double disc = std::sqrt(std::max(0.0L, tr * tr - 4.0L * det * det));
    return {std::sqrt(0.5L * (tr - disc)), std::sqrt(0.5L * (tr + disc))};
}

// Radiative splitting loop function f(r) = int_0^1 (1+x) ln(1 + (1-x) r^2 / x^2) dx
// Split at graded subintervals near x = 0 boundary layer for 16-digit accuracy!
long double f_tw_loop(long double r) {
    if (r == 0.0L) return 0.0L;
    long double r2 = r * r;
    auto fn = [r2](long double x) -> long double {
        return (1.0L + x) * std::log1pl((1.0L - x) * r2 / (x * x));
    };
    // Change of variables x = t^4 to completely smooth the log singularity at x = 0!
    auto fn_t = [&fn](long double t) -> long double {
        long double t3 = t * t * t;
        return 4.0L * t3 * fn(t3 * t);
    };
    // Also place panel breakpoint near t ~ r^(1/4) where ln(1 + r^2/x^2) bends
    long double tb = std::min(0.5L, std::max(0.05L, std::pow(r, 0.25L)));
    return gl_integrate(fn_t, 0.0L, tb, 16) + gl_integrate(fn_t, tb, 1.0L, 16);
}

long double g_3body_num(long double r) {
    if (r == 0.0L) return 1.0L;
    if (r >= 1.0L) return 0.0L;
    // y = r + (1 - r) * t^2 to smooth sqrt(y^2 - r^2) at y = r
    auto fn = [r](long double t) -> long double {
        long double span = 1.0L - r;
        long double y = r + span * t * t;
        return 30.0L * y * std::sqrt(y * y - r * r) * (1.0L - y) * (1.0L - y) * 2.0L * span * t;
    };
    return gl_integrate(fn, 0.0L, 1.0L, 16);
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <out_json>\n";
        return 1;
    }
    std::ofstream out(argv[1]);
    if (!out) {
        std::cerr << "Failed to open output: " << argv[1] << "\n";
        return 1;
    }
    out << std::setprecision(15);

    const long double mZ = 91.1879L;
    const long double mW = 80.3625L;
    const long double aem_inv = 127.930L;
    const long double s2w_ms = 0.23122L;
    const long double as_mZ = 0.1180L;
    const long double a1_inv = 0.6L * (1.0L - s2w_ms) * aem_inv;
    const long double a2_inv = s2w_ms * aem_inv;
    const long double a3_inv = 1.0L / as_mZ;

    // T1: 1-loop unification (MSSM & SM)
    const long double bSM[3] = {4.1L, -19.0L / 6.0L, -7.0L};
    const long double bMS[3] = {33.0L / 5.0L, 1.0L, -3.0L};
    long double B_exp = (a2_inv - a3_inv) / (a1_inv - a2_inv);
    long double t_gut_ms = 2.0L * PI * (a1_inv - a2_inv) / (bMS[0] - bMS[1]);
    long double log10_mgut_ms = std::log10(mZ) + t_gut_ms / std::log(10.0L);
    long double agut_inv_ms = a1_inv - bMS[0] / (2.0L * PI) * t_gut_ms;
    long double as_pred_ms = 1.0L / (agut_inv_ms + bMS[2] / (2.0L * PI) * t_gut_ms);

    long double t_gut_sm = 2.0L * PI * (a1_inv - a2_inv) / (bSM[0] - bSM[1]);
    long double log10_mgut_sm = std::log10(mZ) + t_gut_sm / std::log(10.0L);

    out << "{\n";
    out << "  \"engine\": \"ISO C++17 long double (zero external dependencies)\",\n";
    out << "  \"t1_unification\": {\n";
    out << "    \"B_exp\": " << B_exp << ",\n";
    out << "    \"MSSM_log10_M_GUT_GeV\": " << log10_mgut_ms << ",\n";
    out << "    \"MSSM_alpha_GUT_inv\": " << agut_inv_ms << ",\n";
    out << "    \"MSSM_alpha_s_pred\": " << as_pred_ms << ",\n";
    out << "    \"SM_log10_M_GUT_GeV\": " << log10_mgut_sm << "\n";
    out << "  },\n";

    // T2: Neutralino 4x4 Jacobi & Chargino 2x2 checks (pure higgsino + pure wino)
    const long double cW_os = mW / mZ;
    const long double sW_os = std::sqrt(1.0L - cW_os * cW_os);
    out << "  \"t2_higgsino_checks\": [\n";
    const std::vector<long double> M_vals = {500.0L, 1000.0L, 2000.0L, 5000.0L, 10000.0L, 50000.0L};
    const std::vector<long double> tb_vals = {2.0L, 10.0L, 40.0L};
    bool first = true;
    for (long double Mv : M_vals) {
        for (long double tb : tb_vals) {
            long double mu = 200.0L;
            long double cb = 1.0L / std::sqrt(1.0L + tb * tb);
            long double sb = tb * cb;
            std::array<std::array<long double, 4>, 4> MN{{
                {Mv, 0.0L, -cb * sW_os * mZ, sb * sW_os * mZ},
                {0.0L, Mv, cb * cW_os * mZ, -sb * cW_os * mZ},
                {-cb * sW_os * mZ, cb * cW_os * mZ, 0.0L, -mu},
                {sb * sW_os * mZ, -sb * cW_os * mZ, -mu, 0.0L},
            }};
            auto ne = sym4_abs_eigs(MN);
            auto ce = chargino_masses(Mv, mu, tb, mW);
            if (!first) out << ",\n";
            first = false;
            out << "    {\"M1_eq_M2_GeV\": " << Mv << ", \"tanb\": " << tb
                << ", \"m_chi1_0_GeV\": " << ne[0]
                << ", \"m_chi2_0_GeV\": " << ne[1]
                << ", \"m_chi1_pm_GeV\": " << ce[0]
                << ", \"dm0_tree_GeV\": " << (ne[1] - ne[0])
                << ", \"dmc_tree_GeV\": " << (ce[0] - ne[0]) << "}";
        }
    }
    out << "\n  ],\n";

    // T2: 1-loop stop-mixing M_S at m_h = 125.20 GeV
    const long double mh_obs = 125.20L, mt_pole = 172.57L, v_ew = 246.22L;
    const long double pref = 3.0L * std::pow(mt_pole, 4) / (2.0L * PI * PI * v_ew * v_ew);
    out << "  \"t2_higgs_MS_checks\": [\n";
    first = true;
    for (long double tb : {2.0L, 3.0L, 5.0L, 10.0L, 20.0L, 50.0L}) {
        long double c2b = (1.0L - tb * tb) / (1.0L + tb * tb);
        long double ln_MS2_mt2 = (mh_obs * mh_obs - mZ * mZ * c2b * c2b) / pref;
        long double ms_zero = mt_pole * std::exp(0.5L * ln_MS2_mt2) / 1000.0L;
        long double ms_max = mt_pole * std::exp(0.5L * (ln_MS2_mt2 - 3.0L)) / 1000.0L;
        if (!first) out << ",\n";
        first = false;
        out << "    {\"tanb\": " << tb << ", \"M_S_zero_mix_TeV\": " << ms_zero << ", \"M_S_max_mix_TeV\": " << ms_max << "}";
    }
    out << "\n  ],\n";

    // T3: 1-loop radiative splitting (consistent on-shell sW,cW for wino) & exclusive c*tau
    const long double aem = 1.0L / aem_inv;
    const long double c2w_os = (mW / mZ) * (mW / mZ);
    const long double s2w_os = 1.0L - c2w_os;
    const long double a2_os = aem / s2w_os;
    out << "  \"t3_radiative_checks\": [\n";
    first = true;
    for (long double mv : {100.0L, 150.0L, 200.0L, 300.0L, 500.0L, 1000.0L, 2000.0L, 3000.0L}) {
        long double fw = f_tw_loop(mW / mv);
        long double fz = f_tw_loop(mZ / mv);
        long double dm_w = a2_os * mv / (2.0L * PI) * (fw - c2w_os * fz) * 1000.0L;
        long double dm_h = aem * mv / (2.0L * PI) * fz * 1000.0L;
        if (!first) out << ",\n";
        first = false;
        out << "    {\"m_chi_GeV\": " << mv << ", \"dm_wino_MeV\": " << dm_w << ", \"dm_higgsino_MeV\": " << dm_h << "}";
    }
    out << "\n  ],\n";

    const long double GF = 1.1663785e-5L, Vud = 0.97367L, fpi = 0.1302L, mpi = 0.13957039L;
    const long double me = 0.00051099895069L, mmu = 0.1056583755L, hbarc = 1.973269804e-16L;
    auto ctau_cm = [&](long double dm, int Crep) {
        long double gpi = (dm > mpi) ? (Crep * GF * GF * Vud * Vud * fpi * fpi * std::pow(dm, 3) / PI * std::sqrt(1.0L - (mpi / dm) * (mpi / dm))) : 0.0L;
        long double ge = Crep * GF * GF * std::pow(dm, 5) / (15.0L * std::pow(PI, 3)) * g_3body_num(me / dm);
        long double gmu = Crep * GF * GF * std::pow(dm, 5) / (15.0L * std::pow(PI, 3)) * g_3body_num(mmu / dm);
        return hbarc / (gpi + ge + gmu) * 100.0L;
    };
    out << "  \"t3_ctau_checks\": {\n";
    out << "    \"wino_164p4MeV_ctau_cm\": " << ctau_cm(0.1644L, 2) << ",\n";
    out << "    \"higgsino_355MeV_ctau_cm\": " << ctau_cm(0.355L, 1) << ",\n";
    out << "    \"g3_r0p5\": " << g_3body_num(0.5L) << "\n";
    out << "  },\n";

    // T4: AMSB and CMSSM gaugino ratios at 2 TeV
    long double t2T = std::log(2000.0L / mZ);
    long double a_2T[3] = {
        1.0L / (a1_inv - bSM[0] / (2.0L * PI) * t2T),
        1.0L / (a2_inv - bSM[1] / (2.0L * PI) * t2T),
        1.0L / (a3_inv - bSM[2] / (2.0L * PI) * t2T),
    };
    long double amsb[3] = {
        std::fabsl(bMS[0] * a_2T[0]),
        std::fabsl(bMS[1] * a_2T[1]),
        std::fabsl(bMS[2] * a_2T[2]),
    };
    out << "  \"t4_mediation_2TeV\": {\n";
    out << "    \"CMSSM_M2_over_M1\": " << (a_2T[1] / a_2T[0]) << ",\n";
    out << "    \"CMSSM_M3_over_M1\": " << (a_2T[2] / a_2T[0]) << ",\n";
    out << "    \"AMSB_M1_over_M2\": " << (amsb[0] / amsb[1]) << ",\n";
    out << "    \"AMSB_M3_over_M2\": " << (amsb[2] / amsb[1]) << "\n";
    out << "  },\n";

    // T5: Inelastic Xe-131 threshold at m_chi = 1100 GeV, v_max = 776 km/s
    long double mXe = 131.293L * 0.93149410372L;
    long double muXe = 1100.0L * mXe / (1100.0L + mXe);
    long double beta = 776.0L / 299792.458L;
    long double dm_max_keV = 0.5L * muXe * beta * beta * 1e6L;
    out << "  \"t5_inelastic_Xe_1100GeV_keV\": " << dm_max_keV << "\n";
    out << "}\n";
    return 0;
}
