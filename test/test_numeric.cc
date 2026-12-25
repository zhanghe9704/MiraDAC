/**
 * @file test_numeric.cc
 * @brief Port of ref/tpsa/test/tests.cc against the new da:: API.
 *
 * Changes from the reference:
 *   - DAVector -> da::NDA (= da::DAVector<double>)
 *   - da[i]    -> da::base[i]
 *   - da_init, da_clear, etc. -> da:: namespace
 *   - Tests run from build dir, but reference data files are in the source
 *     test/ directory.  We use a relative path based on CATCH_CONFIG_SOURCE_PATH
 *     or fall back to a hard-coded path for CI.
 *   - compare_da_with_file / compare_cd_with_file use the new API.
 *   - We DO NOT define CATCH_CONFIG_MAIN here (it's in catch_main.cc).
 *
 * NOTE: The file-comparison tests require the working directory to contain
 * (or have access to) the .txt reference files.  The test executable must be
 * run from the directory containing those files, or the tests will skip.
 *
 * Adaptations:
 *   - The local read_da_from_file_c helper is replaced by da::read_da_from_file
 *     and da::compare_da_vectors.
 *   - Using namespace std::complex_literals for 1i.
 */

#include "catch.hpp"
#include "da/da.h"

#include <algorithm>
#include <functional>
#include <complex>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using da::NDA;
using std::complex;
using std::string;
using namespace std::complex_literals;
using std::vector;

// ---------------------------------------------------------------------------
// Helper: check that a file exists (for test skipping)
// ---------------------------------------------------------------------------
static bool file_exists(const std::string& fname)
{
    std::ifstream f(fname);
    return f.good();
}

// ---------------------------------------------------------------------------
// Local helpers for tests (matching ref tests.cc API)
// ---------------------------------------------------------------------------
static bool read_da_from_file_c(string filename, NDA& d)
{
    return da::read_da_from_file(filename, d);
}

static bool compare_da_vectors_c(NDA& a, NDA& b, double eps)
{
    return da::compare_da_vectors(a, b, eps);
}

// ---------------------------------------------------------------------------
// TEST CASES (mirror of ref/tpsa/test/tests.cc)
// ---------------------------------------------------------------------------

TEST_CASE("INITIALIZE DA ENVIRONMENT (numeric)", "[numeric_init]") {
    int da_dim   = 3;
    int da_order = 4;
    int n_vec    = 400;
    int init = da::da_init(static_cast<unsigned>(da_order),
                           static_cast<unsigned>(da_dim),
                           static_cast<unsigned>(n_vec));
    REQUIRE(init == 0);
}

TEST_CASE("DA FUNCTIONS (numeric)", "[numeric]") {
    // Requires the reference .txt files to be present in CWD.
    if (!file_exists("sqrt_da.txt")) {
        WARN("Reference data files not found in CWD -- skipping file-compare tests");
        return;
    }

    NDA x = NDA(1.0) + da::base[0] + NDA(2.0)*da::base[1] + NDA(5.0)*da::base[2];
    double eps = 1e-14;

    NDA y = da::sqrt(x);
    SECTION("SQRT") {
        REQUIRE(da::compare_da_with_file("sqrt_da.txt", y, eps));
    }

    y = da::log(x);
    SECTION("LOG") {
        REQUIRE(da::compare_da_with_file("log_da.txt", y, eps));
    }

    y = da::log(x);
    y = da::da_int(y, 1);
    NDA m;
    read_da_from_file_c("da_int.txt", m);
    SECTION("DA_INT") {
        REQUIRE(compare_da_vectors_c(m, y, eps));
    }

    y = da::log(x);
    y = da::da_der(y, 1);
    read_da_from_file_c("da_der.txt", m);
    SECTION("DA_DER") {
        REQUIRE(compare_da_vectors_c(m, y, eps));
    }

    y = da::pow(x, 3);
    read_da_from_file_c("pow3_da.txt", m);
    SECTION("POW(x,3)") {
        REQUIRE(compare_da_vectors_c(m, y, eps));
    }

    y = da::pow(x, 0.3);
    SECTION("POW(x,0.3)") {
        REQUIRE(da::compare_da_with_file("pow0p3_da.txt", y, eps));
    }

    y = da::exp(x);
    SECTION("EXP") {
        REQUIRE(da::compare_da_with_file("exp_da.txt", y, eps));
    }

    y = da::exp(x);
    NDA z;
    da::da_substitute(y, 0, 1.0, z);
    SECTION("SUBSTITUTE A NUMBER") {
        REQUIRE(da::compare_da_with_file("substitute_number.txt", z, eps));
    }

    y = da::exp(x);
    da::da_substitute(y, 0, x, z);
    SECTION("SUBSTITUTE A DA VECTOR") {
        REQUIRE(da::compare_da_with_file("substitute_da_vector.txt", z, eps));
    }

    y = da::exp(x);
    std::vector<NDA> lv(2);
    lv[0] = da::sin(x);
    lv[1] = da::cos(x);
    std::vector<unsigned int> idx{0, 1};
    da::da_substitute(y, idx, lv, z);
    SECTION("SUBSTITUTE MULTIPLE DA VECTORS") {
        REQUIRE(da::compare_da_with_file("substitute_multiple_da_vectors.txt", z, eps));
    }

    y = da::exp(x);
    std::vector<NDA> lx(3);
    std::vector<NDA> ly(3);
    lx[0] = x;
    lx[1] = y;
    lx[2] = da::sinh(x);

    da::da_substitute(lx, idx, lv, ly);
    SECTION("BUNCH SUBSTITUTION") {
        REQUIRE(da::compare_da_with_file("bunch_substitution_0.txt", ly[0], eps));
        REQUIRE(da::compare_da_with_file("bunch_substitution_1.txt", ly[1], eps));
        REQUIRE(da::compare_da_with_file("bunch_substitution_2.txt", ly[2], eps));
    }

    std::vector<NDA> lu(3);
    lu[0] = da::sin(x);
    lu[1] = da::cos(x);
    lu[2] = da::tan(x);
    da::da_composition(lx, lu, ly);
    SECTION("DA COMPOSITION") {
        REQUIRE(da::compare_da_with_file("da_composition_0.txt", ly[0], eps));
        REQUIRE(da::compare_da_with_file("da_composition_1.txt", ly[1], eps));
        REQUIRE(da::compare_da_with_file("da_composition_2.txt", ly[2], eps));
    }
}

TEST_CASE("CD FUNCTIONS (numeric)", "[numeric_cd]") {
    // Self-initialize so this case can also be run in isolation
    // (Catch2 runs cases independently; do not rely on an earlier case).
    da::da_init(4, 3, 400);

    if (!file_exists("cd_calculation_0.txt")) {
        WARN("Reference data files not found in CWD -- skipping CD tests");
        return;
    }

    double eps = 1e-14;
    NDA x1, x2, x3, x4;
    x1 = da::base[0] + NDA(2.0)*da::base[1] + NDA(3.0)*da::base[2];
    x2 = da::sin(x1);
    x1 = da::cos(x1);

    x3 = NDA(0.5)*da::base[0] + NDA(4.0)*da::base[1] + NDA(2.7)*da::base[2];
    x4 = da::sin(x3);
    x3 = da::cos(x3);

    auto y1 = x1 + x2 * 1i;
    auto y2 = x3 + x4 * 1i;

    SECTION("CD FUNDAMENTAL CALCULATIONS") {
        auto r = y1 + y2;
        REQUIRE(da::compare_cd_with_file("cd_calculation_0.txt", r, eps));
        r = y1 - y2;
        REQUIRE(da::compare_cd_with_file("cd_calculation_1.txt", r, eps));
        r = y1 * y2;
        REQUIRE(da::compare_cd_with_file("cd_calculation_2.txt", r, eps));
        r = y1 / y2;
        REQUIRE(da::compare_cd_with_file("cd_calculation_3.txt", r, eps));
    }

    std::vector<NDA> mmap;
    mmap.push_back(x1);
    mmap.push_back(x2);

    std::vector<complex<NDA>> cnmap;
    cnmap.push_back(y1);
    cnmap.push_back(y2);
    cnmap.push_back(y1 * y2);

    std::vector<complex<NDA>> comap(2);
    da::cd_composition(mmap, cnmap, comap);

    SECTION("DA COMPOSITION CD") {
        REQUIRE(da::compare_cd_with_file("da_composition_cd_0.txt", comap[0], eps));
        REQUIRE(da::compare_cd_with_file("da_composition_cd_1.txt", comap[1], eps));
    }

    std::vector<complex<NDA>> cmmap;
    cmmap.push_back(x1 + 1i * da::exp(x1));
    cmmap.push_back(x2 + 1i * da::exp(x2));

    da::cd_composition(cmmap, cnmap, comap);
    SECTION("CD COMPOSITION CD") {
        REQUIRE(da::compare_cd_with_file("cd_composition_cd_0.txt", comap[0], eps));
        REQUIRE(da::compare_cd_with_file("cd_composition_cd_1.txt", comap[1], eps));
    }

    mmap.push_back(x1 + NDA(0.33) * x2);
    da::cd_composition(cmmap, mmap, comap);
    SECTION("CD COMPOSITION DA") {
        REQUIRE(da::compare_cd_with_file("cd_composition_da_0.txt", comap[0], eps));
        REQUIRE(da::compare_cd_with_file("cd_composition_da_1.txt", comap[1], eps));
    }
}

// ===========================================================================
// Copying a DA vector while the order is temporarily lowered must truncate.
// ad_copy used to ignore Layout::full_len(), which made inv_map treat every
// map as purely linear.
// ===========================================================================
TEST_CASE("da_change_order truncates a copy", "[numeric_order]") {
    da::da_init(5, 2, 1000);
    // Every vector lives in an inner scope: da_clear() destroys the env, so no
    // DAVector may outlive it (see test_multienv.cc).
    {
        NDA x = da::base[0];
        NDA y = da::base[1];
        NDA v = 2.0 * x + 0.3 * y + 0.1 * x * x + 0.05 * x * y;

        da::da_change_order(1);
        NDA linear = v;             // keeps only the linear terms
        da::da_restore_order();

        REQUIRE(NDA::order() == 5);

        NDA nonlinear = v - linear;
        REQUIRE(nonlinear.norm() > 1e-12);                  // quadratic part survives

        std::vector<int> c(2, 0);
        c[0] = 2;
        REQUIRE(std::fabs(nonlinear.element(c) - 0.1) < 1e-14);
        c[0] = 1; c[1] = 1;
        REQUIRE(std::fabs(nonlinear.element(c) - 0.05) < 1e-14);
        c[0] = 1; c[1] = 0;
        REQUIRE(std::fabs(nonlinear.element(c)) < 1e-14);   // linear part removed
    }
    da::da_clear();
}

// ===========================================================================
// inv_map: the inverse composed with the original map is the identity.
// ===========================================================================
TEST_CASE("inv_map inverts a nonlinear map", "[numeric_inv]") {
    da::da_init(5, 2, 1000);
    {
        NDA x = da::base[0];
        NDA y = da::base[1];

        std::vector<NDA> map = { 2.0 * x + 0.3 * y + 0.1 * x * x + 0.05 * x * y,
                                -0.4 * x + 1.5 * y + 0.2 * y * y };
        std::vector<NDA> inv(2);
        da::inv_map(map, 2, inv);

        std::vector<NDA> composed(2);
        da::da_composition(map, inv, composed);
        for (int i = 0; i < 2; ++i) {
            NDA residual = composed[i] - da::base[i];
            REQUIRE(residual.norm() < 1e-12);
        }

        da::da_composition(inv, map, composed);         // other direction too
        for (int i = 0; i < 2; ++i) {
            NDA residual = composed[i] - da::base[i];
            REQUIRE(residual.norm() < 1e-12);
        }
    }
    da::da_clear();
}

// ===========================================================================
// Library functions that lower the order internally must hand back the order
// the caller had set, not the order given to da_init.
// ===========================================================================
TEST_CASE("inv_map keeps a caller-lowered order", "[numeric_order]") {
    da::da_init(5, 2, 1000);
    {
        NDA x = da::base[0];
        NDA y = da::base[1];
        std::vector<NDA> map = { 2.0 * x + 0.3 * y + 0.1 * x * x,
                                -0.4 * x + 1.5 * y + 0.2 * y * y };
        da::da_change_order(3);
        std::vector<NDA> inv(2);
        da::inv_map(map, 2, inv);
        REQUIRE(da::da_current_env().layout().max_order() == 3);
        da::da_restore_order();
    }
    da::da_clear();
}

TEST_CASE("da_composition keeps a caller-lowered order", "[numeric_order]") {
    da::da_init(5, 2, 1000);
    {
        NDA x = da::base[0];
        NDA y = da::base[1];
        std::vector<NDA> f = { x + 0.5 * x * y + 0.2 * y * y * y, y - 0.3 * x * x };
        std::vector<NDA> g = { 1.0 + x + 0.1 * y * y, 2.0 * y + 0.4 * x * y };

        std::vector<NDA> full(2);
        da::da_composition(f, g, full);       // at order 5

        da::da_change_order(3);
        std::vector<NDA> low(2);
        da::da_composition(f, g, low);
        REQUIRE(da::da_current_env().layout().max_order() == 3);

        // Expected: the order-5 result truncated to order 3.
        for (int i = 0; i < 2; ++i) {
            NDA expected = full[i];           // copy truncates at the current order
            REQUIRE(da::compare_da_vectors(expected, low[i], 1e-14));
        }
        da::da_restore_order();
    }
    da::da_clear();
}

TEST_CASE("multi-base da_substitute keeps a caller-lowered order", "[numeric_order]") {
    da::da_init(5, 2, 1000);
    {
        NDA x = da::base[0];
        NDA y = da::base[1];
        std::vector<NDA> f = { x + 0.5 * x * y + 0.2 * y * y * y, y - 0.3 * x * x };
        // Substitute base 0 only: terms that keep y take the internal
        // lower-order product path in ad_substitute.
        std::vector<unsigned int> idx{0};
        std::vector<NDA> g = { x + 0.1 * y * y + 0.3 * x * y };

        std::vector<NDA> full(2);
        da::da_substitute(f, idx, g, full);   // at order 5

        da::da_change_order(3);
        std::vector<NDA> low(2);
        da::da_substitute(f, idx, g, low);
        REQUIRE(da::da_current_env().layout().max_order() == 3);

        for (int i = 0; i < 2; ++i) {
            NDA expected = full[i];           // copy truncates at the current order
            REQUIRE(da::compare_da_vectors(expected, low[i], 1e-14));
        }
        da::da_restore_order();
    }
    da::da_clear();
}

// ===========================================================================
// Moving a DA vector hands over its slot and needs no free slot. It used to
// take a new slot for the source, which threw inside the noexcept move
// constructor (std::terminate) when the pool was full.
// ===========================================================================
TEST_CASE("NDA move needs no free slot", "[numeric_move]") {
    da::da_init(2, 2, 8);
    {
        std::vector<NDA> hold;
        hold.reserve(16);
        while (da::da_remain() > 0) hold.emplace_back(1.0 + hold.size());
        const int used = da::da_count();

        {
            NDA moved(std::move(hold.back()));             // move construction
            REQUIRE(moved.con() == Approx(static_cast<double>(hold.size())));
            REQUIRE(da::da_count() == used);
        }                                                  // frees the moved slot
        REQUIRE(da::da_remain() == 1);

        std::swap(hold[0], hold[1]);                       // move-assign into moved-from
        REQUIRE(hold[0].con() == Approx(2.0));
        REQUIRE(hold[1].con() == Approx(1.0));

        hold.back() = hold[0];                             // copy-assign into moved-from
        REQUIRE(hold.back().con() == Approx(2.0));
        REQUIRE(da::da_remain() == 0);
    }
    REQUIRE(da::da_count() == 2);                          // only the two bases left
    da::da_clear();
}

TEST_CASE("NDA clear() works on a full pool", "[numeric_move]") {
    da::da_init(2, 2, 3);
    {
        NDA a(1.0);
        REQUIRE(da::da_remain() == 0);
        REQUIRE_NOTHROW(a.clear());
        REQUIRE(da::da_remain() == 1);
    }
    REQUIRE(da::da_count() == 2);
    da::da_clear();
}

// ===========================================================================
// Errors must throw, not end the process.
// ===========================================================================
TEST_CASE("NDA / tiny number throws", "[numeric_errors]") {
    da::da_init(3, 2, 100);
    {
        NDA a = 1.0 + da::base[0];
        REQUIRE_THROWS_AS(a / 0.0, std::invalid_argument);
        REQUIRE_THROWS_AS(a / 1e-310, std::invalid_argument);   // subnormal
        REQUIRE_NOTHROW(a / 1e-300);
        REQUIRE(da::da_count() == 3);                           // nothing leaked
    }
    da::da_clear();
}

TEST_CASE("inv_map of a singular map throws", "[numeric_errors]") {
    da::da_init(3, 2, 200);
    {
        NDA x = da::base[0];
        NDA y = da::base[1];
        std::vector<NDA> inv(2);
        // Rank 1: rows are multiples of each other (zero pivot).
        std::vector<NDA> map = { x + y + x * x, 2.0 * x + 2.0 * y };
        REQUIRE_THROWS_AS(da::inv_map(map, 2, inv), std::invalid_argument);
        // A zero row.
        std::vector<NDA> map0 = { x + x * y, y * y };
        REQUIRE_THROWS_AS(da::inv_map(map0, 2, inv), std::invalid_argument);
    }
    da::da_clear();
}

// ===========================================================================
// A kernel that runs out of pool slots part-way must still free the
// temporaries it already took. For each operation, leave k = 0..8 free slots,
// run it (it may succeed or throw), and check that the pool is back to where
// it was once the result is gone.
// ===========================================================================
TEST_CASE("kernels free their temporaries when the pool runs out", "[numeric_leak]") {
    da::da_init(4, 2, 60);
    {
        NDA x = 0.3 + da::base[0] + 0.5 * da::base[1] * da::base[0];
        NDA y = 0.7 + da::base[1] + 0.2 * da::base[0] * da::base[0];
        std::vector<NDA> map = { x, y };
        std::vector<unsigned int> idx{0};
        std::vector<NDA> sub1 = { y };
        const int baseline = da::da_count();

        const std::vector<std::pair<const char*, std::function<void()>>> ops = {
            {"exp",  [&] { NDA r = da::exp(x); }},
            {"log",  [&] { NDA r = da::log(y); }},
            {"sqrt", [&] { NDA r = da::sqrt(y); }},
            {"sin",  [&] { NDA r = da::sin(x); }},
            {"cos",  [&] { NDA r = da::cos(x); }},
            {"div",  [&] { NDA r = x / y; }},
            {"cdiv", [&] { NDA r = 2.0 / y; }},
            {"int",  [&] { NDA r = da::da_int(x, 0); }},
            {"compose", [&] { std::vector<NDA> out(2); da::da_composition(map, map, out); }},
            {"substitute", [&] { NDA r; da::da_substitute(x, 0, y, r); }},
            {"substitute_multi", [&] { NDA r; da::da_substitute(x, idx, sub1, r); }},
        };
        for (const auto& [name, op] : ops) {
            for (int k = 0; k <= 8; ++k) {
                std::vector<NDA> fill;
                fill.reserve(64);
                while (da::da_remain() > k) fill.emplace_back(1.0);
                try { op(); } catch (const std::runtime_error&) {}
                fill.clear();
                INFO(name << " with " << k << " free slot(s)");
                REQUIRE(da::da_count() == baseline);
            }
        }
    }
    da::da_clear();
}

// Row i of the product-index table holds the products i*j for j >= 1 only; its entry 0 is
// never written. ad_mult read it when the right operand was a constant (and read before the
// row when it was zero), so a product's length came from whatever the heap held: a * NDA(1.0)
// lost every term in the Julia binding. Poisoning entry 0 makes the failure deterministic.
TEST_CASE("product by a constant or zero does not read the unwritten prdidx entry",
          "[numeric]") {
    da::da_init(3, 6, 400);
    {
        const da::Layout& layout = da::da_current_env().layout();
        unsigned int** pidx = layout.prdidx();
        for (unsigned i = 1; i < layout.order_index()[layout.max_order()]; ++i)
            pidx[i][0] = 0xFFFFFFFFu;

        NDA a = NDA(1.2) + da::da_base(1) * da::da_base(2);
        NDA one(1.0), zero(0.0);
        REQUIRE(zero.length() <= 1);
        NDA p = a * one;
        REQUIRE(p.length() == a.length());
        REQUIRE(p.con() == 1.2);
        REQUIRE((p - zero).con() == 1.2);
        NDA q = a * zero;
        REQUIRE(q.n_element() == 0);
        REQUIRE((a * one - a).n_element() == 0);
    }
    da::da_clear();
}

// b = (1 + s)^2 with s = 0.7 (x_1 + ... + x_nv): exact coefficients are known, and the
// powers of b - 1 cancel strongly. Summing them lost 8 digits at order 24. (With s the
// plain sum, all terms are integers below 2^53 and the division has no roundoff to lose.)
TEST_CASE("division and log and sqrt keep their digits at high order", "[numeric]") {
    const int cases[][2] = {{1, 24}, {2, 20}, {3, 14}};   // {variables, order}
    for (const auto& vo : cases) {
        const int nv = vo[0], order = vo[1];
        da::da_init(order, nv, 400);
        {
            NDA s(0.0);
            for (int i = 0; i < nv; ++i) s = s + 0.7 * da::da_base(i);
            NDA b = 1.0 + 2.0 * s + s * s;
            NDA inv = 1.0 / b, lg = da::log(b), quot = (1.0 + s) / b,
                rinv = da::sqrt(inv);
            double err_inv = 0, err_log = 0, err_quot = 0, err_sqrt = 0;
            std::vector<int> c(nv);
            const auto n = da::da_current_env().layout().full_len();
            for (unsigned i = 1; i < n; ++i) {
                c = da::da_current_env().layout().orders(i);
                int k = 0;
                double m = 1;   // coefficient of this monomial in (-s)^k
                for (int e : c)
                    for (int j = 1; j <= e; ++j) { ++k; m *= -0.7 * k / j; }
                err_inv  = std::max(err_inv,  std::abs(inv.element(c)  / (m * (k + 1)) - 1));
                err_log  = std::max(err_log,  std::abs(lg.element(c)   / (-2 * m / k) - 1));
                err_quot = std::max(err_quot, std::abs(quot.element(c) / m - 1));
                err_sqrt = std::max(err_sqrt, std::abs(rinv.element(c) / m - 1));
            }
            INFO("variables " << nv << ", order " << order);
            CHECK(err_inv < 1e-13);
            CHECK(err_log < 1e-13);
            CHECK(err_quot < 1e-12);
            CHECK(err_sqrt < 1e-12);

            NDA a = b;                 // result slot = operand slot
            a = 1.0 / a;
            CHECK((a - inv).n_element() == 0);
            a = da::sqrt(a);
            CHECK((a - rinv).n_element() == 0);
        }
        da::da_clear();
    }
}

// f(b0 + b1 s + b2 s^2) with s the sum of all variables: the coefficients of order k are
// those of s^k in one variable (from 90-digit arithmetic) times a multinomial coefficient.
// These functions summed a series, or divided large ones, whose terms cancel.
TEST_CASE("exp, tanh, erf, atan, atanh and negative powers keep their digits at high order", "[numeric]") {
    const int cases[][2] = {{3, 10}, {2, 16}, {1, 24}};   // {variables, order}
    struct Row {
        const char* name;
        double b0, b1, b2;
        NDA (*f)(const NDA&);
        double ref[3];                                    // coefficient of s^order, per case
    };
    const Row rows[] = {
        {"exp", 1, -6, -1, [](const NDA& v) { return da::exp(v); },
         {-2.3176588637409145, -0.0049703456503337651, 4.258652193733895e-8}},
        {"tanh", 3, -4, 3, [](const NDA& v) { return da::tanh(v); },
         {0.96133864417865549, 3.1478264120873237, -8.628714794962446}},
        {"erf", 3, -4, 3, [](const NDA& v) { return da::erf(v); },
         {-17.746554956865159, 371.86107057093837, 18618.540136493979}},
        {"atan", 1, -6, -1, [](const NDA& v) { return da::atan(v); },
         {-241028.525, 427010895.0, 53968492125984.375}},
        {"atanh", -0.4, 1, 0.6, [](const NDA& v) { return da::atanh(v); },
         {0.042076656031432654, 0.21213517078718131, 0.21512873922478517}},
        {"pow", 1, -1.75, 0.875, [](const NDA& v) { return da::pow(v, -8); },
         {567823.40250396729, 10235006.065582165, 7247658.6266938038}},
    };
    for (int n = 0; n < 3; ++n) {
        const int nv = cases[n][0], order = cases[n][1];
        da::da_init(order, nv, 400);
        {
            NDA s(0.0);
            for (int i = 0; i < nv; ++i) s = s + da::da_base(i);
            auto& layout = da::da_current_env().layout();
            for (const Row& row : rows) {
                NDA g = row.f(row.b0 + row.b1 * s + row.b2 * s * s);
                double err = 0;
                for (unsigned i = layout.order_index()[order]; i < layout.full_len(); ++i) {
                    std::vector<int> c = layout.orders(i);
                    double m = 1;
                    int k = 0;
                    for (int e : c)
                        for (int j = 1; j <= e; ++j) m *= double(++k) / j;
                    err = std::max(err, std::abs(g.element(c) / (m * row.ref[n]) - 1));
                }
                INFO(row.name << ", variables " << nv << ", order " << order);
                CHECK(err < 2e-12);
            }

            // Exact zeros of the odd functions, and large arguments.
            NDA x = da::da_base(0);
            for (const NDA& f : {da::tanh(x), da::atan(x), da::atanh(x), da::erf(x)})
                CHECK(f.n_element() == (order + 1) / 2);
            CHECK(da::tanh(800.0 + s).con() == 1.0);
            CHECK(da::tanh(-800.0 + s).con() == -1.0);
        }
        da::da_clear();
    }
}

// As above, for z = x + i y with x and y quadratic in s. Some arguments are next to the
// branch cut, where the composed formulas divided by a nearly vanishing constant part.
TEST_CASE("atan2 and complex functions keep their digits at high order", "[numeric]") {
    using C = std::complex<NDA>;
    using Z = std::complex<double>;
    const int cases[][2] = {{3, 10}, {2, 16}, {1, 24}};   // {variables, order}
    struct Row {
        const char* name;
        double x[3], y[3];
        C (*f)(const C&);
        Z ref[3];                                         // coefficient of s^order, per case
    };
    const Row rows[] = {
        {"atan2", {-1, 0.5, 0.8}, {-1e-3, -1, 0.4}, [](const C& z) { return C(da::atan2(z.imag(), z.real()), NDA(0.0)); },
         {{-0.17187142598310342, 0.0}, {-0.11382392491152659, 0.0}, {0.26103886780994336, 0.0}}},
        {"atan2", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return C(da::atan2(z.imag(), z.real()), NDA(0.0)); },
         {{-7.051348062699555e-8, 0.0}, {-2.2673580967315122e-7, 0.0}, {4.455717467356846e-10, 0.0}}},
        {"exp", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::exp(z); },
         {{-5.4964881035239691e-5, -2.452072980930424e-6}, {2.1857811762212832e-7, 9.4567175697439759e-8}, {-3.1323100099195472e-11, -1.474431009834219e-12}}},
        {"log", {-1, 0.5, 0.8}, {-1e-3, -1, 0.4}, [](const C& z) { return da::log(z); },
         {{0.25146588109137539, -0.17187142598310342}, {-0.33523161422742314, -0.11382392491152659}, {0.49274510827737596, 0.26103886780994336}}},
        {"log", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::log(z); },
         {{5.3658938275221407e-5, -7.051348062699555e-8}, {-1.7200192364428341e-7, -2.2673580967315122e-7}, {3.5396912668079959e-11, 4.455717467356846e-10}}},
        {"sqrt", {-1, 0.5, 0.8}, {-1e-3, -1, 0.4}, [](const C& z) { return da::sqrt(z); },
         {{-0.011775776811859386, -0.032306549370013051}, {-0.017262616886906137, 0.025964148894391659}, {0.026725753693171574, -0.028997655714159186}}},
        {"sqrt", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::sqrt(z); },
         {{-7.3581649347305381e-7, -1.6356495755453482e-5}, {-5.1533557765733401e-8, 4.8301331645034842e-8}, {8.6354682941320082e-11, -1.3666177627188177e-11}}},
        {"pow2.5", {-1, 0.5, 0.8}, {-1e-3, -1, 0.4}, [](const C& z) { return da::pow(z, 2.5); },
         {{0.0057851111978992575, -0.0024287659936114128}, {-0.0014897686687200469, -0.00031094138413775672}, {0.00069265462617706972, 0.00020444204339053068}}},
        {"pow2.5", {1, -1.5, 1}, {0.5, 0.7, -0.3}, [](const C& z) { return da::pow(z, 2.5); },
         {{-0.087457817123194056, 0.050486806907818952}, {0.059612093303920544, 0.17205612565837679}, {-1.0991049308473219, -0.32277762810209996}}},
        {"asin", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::asin(z); },
         {{2.2605487428496397e-6, -6.9160217829455119e-5}, {-4.4054544296738999e-7, 2.1337220161852498e-7}, {1.2953896848633641e-9, 2.686055796425431e-10}}},
        {"acos", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::acos(z); },
         {{-2.2605487428496397e-6, 6.9160217829455119e-5}, {4.4054544296738999e-7, -2.1337220161852498e-7}, {-1.2953896848633641e-9, -2.686055796425431e-10}}},
        {"atan", {1, -1.5, 1}, {0.5, 0.7, -0.3}, [](const C& z) { return da::atan(z); },
         {{0.16947236913429491, -0.13486878843742345}, {0.28604268109113029, 0.34934035434468846}, {0.75855404507210781, -1.1553632599869715}}},
        {"asinh", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::asinh(z); },
         {{-4.1112063768688127e-5, 1.5720344356121835e-6}, {1.2749801333720092e-7, 9.6767402362708257e-8}, {-7.5900698869968062e-11, -5.772572595665089e-11}}},
        {"acosh", {0.3, 0.4, -0.6}, {-0.9, 0.3, 0.2}, [](const C& z) { return da::acosh(z); },
         {{-0.0026186130264147264, 0.002461692623454103}, {0.00035411724792969039, 0.00014507895654656855}, {4.7356730688354073e-5, -2.2581429547311531e-5}}},
        {"atanh", {-6, 1, 0.5}, {-0.5, 1, -1}, [](const C& z) { return da::atanh(z); },
         {{6.3831159561143631e-5, 6.3583429109598975e-6}, {-1.9017602198862004e-7, -6.415125632620482e-7}, {-7.4791006376734512e-10, 2.3079331352049158e-9}}},
    };
    for (int n = 0; n < 3; ++n) {
        const int nv = cases[n][0], order = cases[n][1];
        da::da_init(order, nv, 400);
        {
            NDA s(0.0);
            for (int i = 0; i < nv; ++i) s = s + da::da_base(i);
            auto& layout = da::da_current_env().layout();
            for (const Row& row : rows) {
                C g = row.f(C(row.x[0] + row.x[1] * s + row.x[2] * s * s,
                              row.y[0] + row.y[1] * s + row.y[2] * s * s));
                double err = 0;
                for (unsigned i = layout.order_index()[order]; i < layout.full_len(); ++i) {
                    std::vector<int> c = layout.orders(i);
                    double m = 1;
                    int k = 0;
                    for (int e : c)
                        for (int j = 1; j <= e; ++j) m *= double(++k) / j;
                    err = std::max(err, std::abs(Z(g.real().element(c), g.imag().element(c)) / (m * row.ref[n]) - 1.0));
                }
                INFO(row.name << ", variables " << nv << ", order " << order);
                CHECK(err < 5e-12);
            }
        }
        da::da_clear();
    }
}

TEST_CASE("atan2 and complex functions on the axes and at branch points", "[numeric]") {
    using C = std::complex<NDA>;
    using Z = std::complex<double>;
    da::da_init(4, 1, 400);
    {
        NDA t = da::da_base(0), zero(0.0);
        auto con = [](const C& z) { return Z(z.real().con(), z.imag().con()); };
        auto lin = [](const C& z) { return Z(z.real().element({1}), z.imag().element({1})); };
        const double pi = std::acos(-1.0);

        CHECK(da::atan2(zero + t, -1.0 + t).con() == Approx(pi));
        CHECK(da::atan2(NDA(-0.0), -1.0 + t).con() == Approx(pi));
        CHECK(da::atan2(-1.0 + t, zero + t).con() == Approx(-pi / 2));
        CHECK_THROWS_AS(da::atan2(t, t), std::domain_error);

        // sqrt(-4 + t) = 2i sqrt(1 - t/4), exactly imaginary
        C r = da::sqrt(C(-4.0 + t, zero));
        CHECK(con(r) == Z(0, 2));
        CHECK(std::abs(lin(r) - Z(0, -0.25)) < 1e-15);
        CHECK(da::sqrt(C(zero, zero)).real().iszero());

        // Constant parts where z + sqrt(z^2 + 1) and the like cancel
        CHECK(std::abs(con(da::acosh(C(-1e6 + t, NDA(1.0)))) - std::acosh(Z(-1e6, 1))) < 1e-9);
        CHECK(std::abs(con(da::asinh(C(-1e6 + t, NDA(1.0)))) - std::asinh(Z(-1e6, 1))) < 1e-9);
        CHECK(std::abs(con(da::asin(C(0.5 + t, NDA(1e6)))) - std::asin(Z(0.5, 1e6))) < 1e-9);

        // acosh has the standard branch in every quadrant and on the axes, and its slope
        // 1 / (sqrt(z - 1) sqrt(z + 1)) has the matching sign
        for (Z z : {Z(2, 0), Z(-2, 0), Z(0.5, 0), Z(-0.5, 0), Z(0, 2), Z(0, -2),
                    Z(1, 1), Z(-1, 1), Z(-1, -1), Z(1, -1)}) {
            INFO("acosh at " << z);
            C w = da::acosh(C(z.real() + t, NDA(z.imag())));
            CHECK(std::abs(con(w) - std::acosh(z)) < 1e-14);
            CHECK(std::abs(lin(w) * std::sqrt(z - 1.0) * std::sqrt(z + 1.0) - 1.0) < 1e-14);
        }

        // Constant arguments at a branch point
        CHECK(std::abs(con(da::asin(C(NDA(1.0), zero))) - pi / 2) < 1e-15);
        CHECK(std::abs(con(da::acos(C(NDA(1.0), zero)))) < 1e-15);
        CHECK(std::abs(con(da::acosh(C(NDA(1.0), zero)))) < 1e-15);
    }
    da::da_clear();
}

// 0/b, the derivative of a constant and the like used to have length 0, and later
// operations then dropped terms: 0/b - v gave 0.
TEST_CASE("Zero results are ordinary zero vectors", "[numeric]") {
    using C = std::complex<NDA>;
    da::da_init(3, 2, 400);
    {
        const NDA x = da::da_base(0), v = 2.0 + x + x * x, none(0.0);
        NDA reset = v;
        reset.reset();
        auto same = [](const NDA& a, const NDA& b) {
            NDA d = a + (-1.0) * b;
            return d.norm() < 1e-14;
        };
        for (NDA z : {0.0 / v, da::da_der(NDA(3.0), 0), reset}) {
            CHECK(z.length() >= 1);
            CHECK(same(z - v, -1.0 * v));
            CHECK(same(v - z, v));
            CHECK(same(z + v, v));
            CHECK((z + 1.0).con() == 1.0);
            CHECK((z - 1.0).con() == -1.0);
            CHECK(da::exp(z).con() == 1.0);
            CHECK(da::atan(z).iszero());
            C (*const fs[])(const C&) = {da::exp, da::sqrt, da::log, da::asin, da::acos, da::atan,
                                         da::asinh, da::acosh, da::atanh};
            for (auto f : fs) {
                const C a = f(C(z, v)), b = f(C(none, v)), c = f(C(v, z)), d = f(C(v, none));
                CHECK(same(a.real(), b.real()));
                CHECK(same(a.imag(), b.imag()));
                CHECK(same(c.real(), d.real()));
                CHECK(same(c.imag(), d.imag()));
            }
        }
    }
    da::da_clear();
}

TEST_CASE("Real vector and complex number: sum and difference", "[numeric]") {
    da::da_init(2, 1, 100);
    {
        const NDA v = 2.0 + da::da_base(0);
        const std::complex<double> c(1.0, 3.0);
        const std::complex<NDA> d = v - c, r = c - v, s = v + c;
        CHECK(d.real().con() == 1.0);
        CHECK(d.imag().con() == -3.0);
        CHECK(r.real().con() == -1.0);
        CHECK(r.imag().con() == 3.0);
        CHECK(s.real().con() == 3.0);
        CHECK(s.imag().con() == 3.0);
    }
    da::da_clear();
}

// x^2 + y^2 under- or overflows for these arguments, but the coefficients do not depend on the scale
TEST_CASE("atan2 of very small and very large arguments", "[numeric]") {
    da::da_init(3, 2, 200);
    {
        const NDA t = da::da_base(0), u = da::da_base(1);
        const double points[][2] = {{1, 1}, {0, -1}, {-1, 0}, {-0.5, 2}};   // {y, x}
        for (double scale : {5e-324, 1e-310, 1e-170, 1e170, 1e300}) {
            for (const auto& p : points) {
                INFO("scale " << scale << ", y " << p[0] << ", x " << p[1]);
                const NDA y = p[0] + 0.25 * u, x = p[1] + 0.5 * t;
                // 4 y and 4 x have integer coefficients: exact also for subnormal scales
                const NDA d = da::atan2(4.0 * y * scale, 4.0 * x * scale) - da::atan2(y, x);
                CHECK(d.norm() < 1e-13);
            }
        }
    }
    da::da_clear();
}
