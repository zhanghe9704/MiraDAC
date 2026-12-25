/**
 * @file functions.cpp
 * @brief Math functions for DAVector<double> and DAVector<Expression>.
 *
 * @details Ported from ref/tpsa/src/da.cc.  Algorithms are unchanged, except
 *   where a comment says so;
 *   only the API surface changes (namespace da, DAVector<double>/NDA,
 *   kernels take Layout+Pool instead of globals).
 */

#include "da/da.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace da {

// ===========================================================================
// Scalar functions for both coefficient types
// ===========================================================================
namespace {

double con_of(const NDA& v) { return static_cast<double>(v.con()) + 0.0; }   // + 0.0: -0 counts as 0
bool   zero(double x)       { return x == 0.0; }
double s_atan(double x)     { return std::atan(x); }
double s_tanh(double x)     { return std::tanh(x); }
double s_cosh(double x)     { return std::cosh(x); }
double s_erf(double x)      { return std::erf(x); }

// The constant part of a complex DA vector. std::complex is only for floating-point types.
template<class T> struct Cx { T re, im; };

using CD = std::complex<double>;
CD         cd(const Cx<double>& z) { return {z.re, z.im}; }
Cx<double> cx(CD z)                { return {z.real() + 0.0, z.imag() + 0.0}; }
Cx<double> c_inv(const Cx<double>& z)           { return cx(1.0 / cd(z)); }
Cx<double> c_exp(const Cx<double>& z)           { return cx(std::exp(cd(z))); }
Cx<double> c_log(const Cx<double>& z)           { return cx(std::log(cd(z))); }
Cx<double> c_sqrt(const Cx<double>& z)          { return cx(std::sqrt(cd(z))); }
Cx<double> c_pow(const Cx<double>& z, double p) { return cx(std::pow(cd(z), p)); }

#ifdef DA_WITH_SYMBOLIC
using E = SymEngine::Expression;
// A floating-point zero becomes the exact 0, so -0.0 counts as 0 here too
E    con_of(const SDA& v)
{
    const E c = v.con();
    return SymEngine::is_number_and_zero(*c.get_basic()) ? E(0) : c;
}
bool zero(const E& x)     { return is_zero(x); }
E    s_atan(const E& x)   { return SymEngine::atan(x.get_basic()); }
E    s_tanh(const E& x)   { return SymEngine::tanh(x.get_basic()); }
E    s_cosh(const E& x)   { return SymEngine::cosh(x.get_basic()); }
E    s_erf(const E& x)    { return SymEngine::erf(x.get_basic()); }

Cx<E> c_inv(const Cx<E>& z)
{
    const E d = E(1) / (z.re * z.re + z.im * z.im);
    return {z.re * d, -z.im * d};
}
Cx<E> c_exp(const Cx<E>& z)
{
    const E m = SymEngine::exp(z.re.get_basic());
    return {m * E(SymEngine::cos(z.im.get_basic())), m * E(SymEngine::sin(z.im.get_basic()))};
}
Cx<E> c_log(const Cx<E>& z)
{
    const E r2 = z.re * z.re + z.im * z.im;
    return {E(SymEngine::log(r2.get_basic())) / E(2), E(SymEngine::atan2(z.im.get_basic(), z.re.get_basic()))};
}
// Polar form: valid in every quadrant and on the negative real axis
Cx<E> c_pow(const Cx<E>& z, const E& p)
{
    const Cx<E> w = c_log(z);
    return c_exp({p * w.re, p * w.im});
}
Cx<E> c_sqrt(const Cx<E>& z) { return c_pow(z, E(1) / E(2)); }
#endif

// ===========================================================================
// Multiply (or divide) each monomial by its order; the constant term becomes 0.
//
// For g = F(v) this operator E gives E g = F'(v) E v. atan, atanh, erf and others evaluate
// the right-hand side and divide by the order. Summing a series in v forms large terms
// that cancel, and loses digits at high order.
// ===========================================================================
template<class T>
void mult_by_order(DAVector<T>& v)
{
    const unsigned int* oi = v.env_->layout().order_index();
    T* p = v.env_->template pool<T>().slot(v.slot_);
    p[0] = T{};
    for (unsigned i = 1, ord = 1; i < v.length(); ++i) {
        if (i >= oi[ord+1]) ++ord;
        p[i] *= static_cast<T>(static_cast<int>(ord));
    }
}

template<class T>
void div_by_order(DAVector<T>& v, const T& con)
{
    const unsigned int* oi = v.env_->layout().order_index();
    T* p = v.env_->template pool<T>().slot(v.slot_);
    for (unsigned i = 1, ord = 1; i < v.length(); ++i) {
        if (i >= oi[ord+1]) ++ord;
        p[i] /= static_cast<T>(static_cast<int>(ord));
    }
    p[0] = con;
}

// ===========================================================================
// Real functions with one implementation for numeric and symbolic coefficients
// ===========================================================================
template<class T>
DAVector<T> atan_impl(const DAVector<T>& v)
{
    DAVector<T> res = v;
    mult_by_order(res);
    res = res / (T{1} + v * v);
    div_by_order(res, s_atan(con_of(v)));
    return res;
}

template<class T>
DAVector<T> asin_impl(const DAVector<T>& v)
{
    return T{2} * atan(v / (T{1} + sqrt(T{1} - v * v)));
}

template<class T>
DAVector<T> tanh_impl(const DAVector<T>& v)
{
    DAVector<T> res = v;   // in the environment of v
    const T con = con_of(v), sech = T{1} / s_cosh(con);
    detail::ad_tanh(v.env_->layout(), v.env_->template pool<T>(), v.slot_,
                    s_tanh(con), sech * sech, res.slot_);
    return res;
}

template<class T>
DAVector<T> erf_impl(const DAVector<T>& v)
{
    const T coef = static_cast<T>(1.1283791670955125585607);   // 2/sqrt(pi)
    DAVector<T> res = v;
    mult_by_order(res);
    res = coef * res * exp(-(v * v));
    div_by_order(res, s_erf(con_of(v)));
    return res;
}

} // namespace

// ===========================================================================
// sqrt
// ===========================================================================
NDA sqrt(const NDA& v) {
    NDA res(0.0);
    if (res.env_ != v.env_) {
        res.env_->pool<double>().free(res.slot_);
        res.env_ = v.env_;
        res.slot_ = v.env_->pool<double>().alloc();
    }
    double c = static_cast<double>(v.con());
    if (std::abs(c) < std::numeric_limits<double>::min()) {
        if (!const_cast<NDA&>(v).iszero()) {
            std::cout << "Warning: sqrt not defined because the constant part of the DA vector is zero." << std::endl;
            detail::ad_const(v.env_->layout(), v.env_->pool<double>(), res.slot_, (double)NAN);
        }
    } else {
        detail::ad_sqrt(v.env_->layout(), v.env_->pool<double>(), v.slot_, res.slot_);
    }
    return res;
}

// ===========================================================================
// exp
// ===========================================================================
NDA exp(const NDA& v) {
    NDA res;
    if (res.env_ != v.env_) {
        res.env_->pool<double>().free(res.slot_);
        res.env_ = v.env_;
        res.slot_ = v.env_->pool<double>().alloc();
    }
    detail::ad_exp(v.env_->layout(), v.env_->pool<double>(), v.slot_, res.slot_);
    return res;
}

// ===========================================================================
// log
// ===========================================================================
NDA log(const NDA& v) {
    NDA res;
    if (res.env_ != v.env_) {
        res.env_->pool<double>().free(res.slot_);
        res.env_ = v.env_;
        res.slot_ = v.env_->pool<double>().alloc();
    }
    double c = static_cast<double>(v.con());
    if (std::abs(c) < std::numeric_limits<double>::min()) {
        detail::ad_const(v.env_->layout(), v.env_->pool<double>(), res.slot_,
                         -std::numeric_limits<double>::infinity());
    } else {
        detail::ad_log(v.env_->layout(), v.env_->pool<double>(), v.slot_, res.slot_);
    }
    return res;
}

// ===========================================================================
// sin
// ===========================================================================
NDA sin(const NDA& v) {
    double cons = static_cast<double>(v.con());
    NDA pol = v - cons;
    NDA high_order = pol;
    int ord = NDA::order();
    std::vector<double> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = std::sin(cons);
    coefs[1] = std::cos(cons);
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] = -coefs[static_cast<std::size_t>(i-2)] / (i*(i-1));
    NDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order *= pol;
    }
    return result;
}

// ===========================================================================
// cos
// ===========================================================================
NDA cos(const NDA& v) {
    double cons = static_cast<double>(v.con());
    NDA pol = v - cons;
    NDA high_order = pol;
    int ord = NDA::order();
    std::vector<double> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = std::cos(cons);
    coefs[1] = -std::sin(cons);
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] = -coefs[static_cast<std::size_t>(i-2)] / (i*(i-1));
    NDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order *= pol;
    }
    return result;
}

// ===========================================================================
// tan
// ===========================================================================
NDA tan(const NDA& v) {
    return sin(v) / cos(v);
}

// ===========================================================================
// atan
// ===========================================================================
NDA atan(const NDA& v) { return atan_impl(v); }

// ===========================================================================
// asin
// ===========================================================================
NDA asin(const NDA& v) {
    double cons = static_cast<double>(v.con());
    if (cons < -1.0 || cons > 1.0)
        throw std::domain_error("The constant part of the input DA vector of asin() should be within [-1,1].");
    return asin_impl(v);
}

// ===========================================================================
// acos
// ===========================================================================
NDA acos(const NDA& v) {
    double cons = static_cast<double>(v.con());
    if (cons < -1.0 || cons > 1.0)
        throw std::domain_error("The constant part of the input DA vector of acos() should be within [-1,1].");
    const double half_pi = 1.57079632679489661923132169163975144209858469968755291048;
    return NDA(half_pi) - asin(v);
}

// ===========================================================================
// sinh
// ===========================================================================
NDA sinh(const NDA& v) {
    double cons = static_cast<double>(v.con());
    NDA pol = v - cons;
    NDA high_order = pol;
    int ord = NDA::order();
    std::vector<double> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = std::sinh(cons);
    coefs[1] = std::cosh(cons);
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] = coefs[static_cast<std::size_t>(i-2)] / (i*(i-1));
    NDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order *= pol;
    }
    return result;
}

// ===========================================================================
// cosh
// ===========================================================================
NDA cosh(const NDA& v) {
    double cons = static_cast<double>(v.con());
    NDA pol = v - cons;
    NDA high_order = pol;
    int ord = NDA::order();
    std::vector<double> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = std::cosh(cons);
    coefs[1] = std::sinh(cons);
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] = coefs[static_cast<std::size_t>(i-2)] / (i*(i-1));
    NDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order *= pol;
    }
    return result;
}

// ===========================================================================
// tanh
// ===========================================================================
NDA tanh(const NDA& v) { return tanh_impl(v); }

// ===========================================================================
// asinh
// ===========================================================================
NDA asinh(const NDA& v) {
    return log(v + sqrt(v * v + 1.0));
}

// ===========================================================================
// acosh
// ===========================================================================
NDA acosh(const NDA& v) {
    double cons = static_cast<double>(v.con());
    if (cons < 1.0)
        throw std::domain_error("Error in ACOSH: the constant part of the DA vector should be in [1, +inf).");
    return log(v + sqrt(v * v - 1.0));
}

// ===========================================================================
// atanh
// ===========================================================================
NDA atanh(const NDA& v) {
    double cons = static_cast<double>(v.con());
    if (cons <= -1.0 || cons >= 1.0)
        throw std::domain_error("Error in ATANH: the constant part of the DA vector should be in (-1,1).");
    NDA res = v;
    mult_by_order(res);
    res = res / (1.0 - v * v);
    div_by_order(res, std::atanh(cons));
    return res;
}

// ===========================================================================
// abs (DA version: max |coeff|)
// ===========================================================================
double abs(const NDA& v) {
    return v.norm();
}

double abs(const std::complex<NDA>& cv) {
    double r1 = abs(get_real(cv));
    double r2 = abs(get_imag(cv));
    return r1 > r2 ? r1 : r2;
}

// ===========================================================================
// pow helpers
// ===========================================================================

static NDA pow_pos(const NDA& v, int order) {
    NDA res;
    if (order == 0) {
        res.reset_const(1.0);
    } else if (order == 1) {
        res = v;
    } else if (order & 1) {
        res = v * pow_pos(v * v, order / 2);
    } else {
        res = pow_pos(v * v, order / 2);
    }
    return res;
}

NDA pow(const NDA& v, int order) {
    NDA res;
    if (order < 0) {
        double c = static_cast<double>(v.con());
        if (std::abs(c) < std::numeric_limits<double>::min()) {
            res.reset_const(std::numeric_limits<double>::infinity());
            return res;
        }
        res = pow_pos(1.0 / v, -order);   // not 1/v^n: dividing by v^n loses digits
    } else {
        res = pow_pos(v, order);
    }
    return res;
}

NDA pow(const NDA& v, double order) {
    if (std::floor(order) == order)
        return pow(v, static_cast<int>(order));
    double bas = static_cast<double>(v.con());
    NDA res;
    if (bas > 0) {
        res = exp(order * log(v));
    } else if (bas == 0.0) {
        res.reset_const(std::numeric_limits<double>::infinity());
    } else {
        res.reset_const(NAN);
    }
    return res;
}

// ===========================================================================
// erf
// ===========================================================================
NDA erf(const NDA& v) { return erf_impl(v); }

// ===========================================================================
// atan2
// ===========================================================================
NDA atan2(const NDA& y, const NDA& x) {
    const double cx = con_of(x), cy = con_of(y);
    if (cx == 0.0 && cy == 0.0)
        throw std::domain_error("Error: ATAN2 undefined.  Zero constant part for both the DA vectors.");
    // d atan2(y, x) = (x dy - y dx) / (x^2 + y^2) holds on both sides of the negative x axis.
    // The half-angle formulas divide by a vanishing constant part near it.
    // Scaling by a power of two is exact and keeps x^2 + y^2 from under- or overflowing.
    const int e = std::max(-1023, std::min(1023, std::ilogb(std::max(std::abs(cx), std::abs(cy)))));
    const double scale = std::ldexp(1.0, -e);
    const NDA sy = y * scale, sx = x * scale;
    NDA ey = sy, ex = sx;
    mult_by_order(ey);
    mult_by_order(ex);
    NDA res = (sx * ey - sy * ex) / (sx * sx + sy * sy);
    div_by_order(res, std::atan2(cy, cx));
    return res;
}

// ===========================================================================
// Complex DA functions — templates over DAVector<T>, the same for both coefficient types.
// Explicitly instantiated below for T=double and (guarded) T=Expression.
//
// Composing the real functions, or log and sqrt, forms large terms that cancel, and
// breaks down near the branch cuts.
// ===========================================================================
namespace {

template<class T> using CDA = std::complex<DAVector<T>>;

template<class T>
Cx<T> con_of(const CDA<T>& z) { return {con_of(get_real(z)), con_of(get_imag(z))}; }

template<class T>
bool zero(const Cx<T>& z) { return zero(z.re) && zero(z.im); }

// Constants are added and multiplied as T, not double: exact integers for a symbolic T.
template<class T>
CDA<T> add(const T& c, const CDA<T>& z) { return CDA<T>(c + get_real(z), get_imag(z)); }

template<class T>
CDA<T> neg(const CDA<T>& z) { return CDA<T>(-get_real(z), -get_imag(z)); }

template<class T>
CDA<T> times_i(const CDA<T>& z) { return CDA<T>(-get_imag(z), get_real(z)); }

template<class T>
CDA<T> scale(const CDA<T>& z, const Cx<T>& c)
{
    const DAVector<T> &re = get_real(z), &im = get_imag(z);
    return CDA<T>(re * c.re - im * c.im, re * c.im + im * c.re);
}

// g0 * g with g = exp(u) or (1 + u)^a (see ad_complex_by_order)
template<class T>
CDA<T> by_order(const CDA<T>& u, const T& a, const T& b, const Cx<T>& g0)
{
    CDA<T> g = u;   // in the environment of u
    DAVector<T> &re = get_real(g), &im = get_imag(g);
    detail::ad_complex_by_order(re.env_->layout(), re.env_->template pool<T>(),
                                get_real(u).slot_, get_imag(u).slot_, a, b, re.slot_, im.slot_);
    return scale(g, g0);
}

// z^a for a nonzero constant part z0, given z0^a
template<class T>
CDA<T> cpow(const CDA<T>& z, const T& a, const Cx<T>& z0_pow_a)
{
    return by_order(scale(z, c_inv(con_of(z))), a, T{-1}, z0_pow_a);
}

template<class T>
CDA<T> inverse(const CDA<T>& z) { return cpow(z, T{-1}, c_inv(con_of(z))); }

template<class T>
CDA<T> inverse_sqrt(const CDA<T>& z) { return cpow(z, T{-1} / T{2}, c_inv(c_sqrt(con_of(z)))); }

// The function of z with derivative d and constant part g0
template<class T>
CDA<T> from_derivative(const CDA<T>& z, const CDA<T>& d, const Cx<T>& g0)
{
    CDA<T> dz = z;
    mult_by_order(get_real(dz));
    mult_by_order(get_imag(dz));
    CDA<T> res = dz * d;
    div_by_order(get_real(res), g0.re);
    div_by_order(get_imag(res), g0.im);
    return res;
}

// log(a), given b = 1/a: uses the larger of the two, which has not lost digits
Cx<double> log_with_inverse(const Cx<double>& a, const Cx<double>& b)
{
    return std::abs(cd(a)) >= std::abs(cd(b)) ? c_log(a)
                                              : Cx<double>{-std::log(std::abs(cd(b))), std::arg(cd(a))};
}
#ifdef DA_WITH_SYMBOLIC
Cx<E> log_with_inverse(const Cx<E>& a, const Cx<E>&) { return c_log(a); }
#endif

} // namespace

template<class T>
std::complex<DAVector<T>> exp(const std::complex<DAVector<T>>& c) {
    return by_order(c, T{1}, T{}, c_exp(con_of(c)));
}

template<class T>
std::complex<DAVector<T>> sqrt(const std::complex<DAVector<T>>& c) {
    const Cx<T> c0 = con_of(c);
    if (!zero(c0)) return cpow(c, T{1} / T{2}, c_sqrt(c0));
    if (get_real(c).iszero() && get_imag(c).iszero()) return c;
    const DAVector<T> r = sqrt(get_real(c) * get_real(c) + get_imag(c) * get_imag(c));   // NaN, with a warning
    return std::complex<DAVector<T>>(r, r);
}

template<class T>
std::complex<DAVector<T>> log(const std::complex<DAVector<T>>& c) {
    const Cx<T> c0 = con_of(c);
    if (!zero(c0)) return from_derivative(c, inverse(c), c_log(c0));
    if (!get_real(c).iszero() || !get_imag(c).iszero())
        throw std::domain_error("Error: complex LOG undefined.  Zero constant part of a nonzero DA vector.");
    std::complex<DAVector<T>> res = c;
    get_real(res).reset_const(static_cast<T>(-std::numeric_limits<double>::infinity()));
    get_imag(res).reset_const(T{});
    return res;
}

// asin, acos, asinh, acosh, atan, atanh: at a branch point the derivative is infinite, and
// the composed formula serves constant arguments.

template<class T>
std::complex<DAVector<T>> asin(const std::complex<DAVector<T>>& c) {
    const CDA<T> w = add(T{1}, neg(c)) * add(T{1}, c);
    if (zero(con_of(w))) return neg(times_i(log(times_i(c) + sqrt(w))));
    const Cx<T> s0 = c_sqrt(con_of(w)), z0 = con_of(c);
    const Cx<T> w0 = log_with_inverse(Cx<T>{s0.re - z0.im, s0.im + z0.re}, Cx<T>{s0.re + z0.im, s0.im - z0.re});
    return from_derivative(c, inverse_sqrt(w), Cx<T>{w0.im, -w0.re});
}

template<class T>
std::complex<DAVector<T>> acos(const std::complex<DAVector<T>>& c) {
    const double half_pi = 1.57079632679489661923132169163975144209858469968755291048;
    return add(static_cast<T>(half_pi), neg(asin(c)));
}

template<class T>
std::complex<DAVector<T>> atan(const std::complex<DAVector<T>>& c) {
    const CDA<T> a = add(T{1}, neg(times_i(c))), b = add(T{1}, times_i(c));
    const Cx<T> a0 = con_of(a), b0 = con_of(b);
    if (zero(a0) || zero(b0)) return times_i(log(a) - log(b)) / 2.0;
    const Cx<T> la = c_log(a0), lb = c_log(b0);
    return from_derivative(c, inverse(a * b), Cx<T>{(lb.im - la.im) / T{2}, (la.re - lb.re) / T{2}});
}

template<class T>
std::complex<DAVector<T>> asinh(const std::complex<DAVector<T>>& c) {
    const CDA<T> w = add(T{1}, c * c);
    if (zero(con_of(w))) return log(c + sqrt(w));
    const Cx<T> s0 = c_sqrt(con_of(w)), z0 = con_of(c);
    return from_derivative(c, inverse_sqrt(w), log_with_inverse(Cx<T>{s0.re + z0.re, s0.im + z0.im},
                                                  Cx<T>{s0.re - z0.re, s0.im - z0.im}));
}

template<class T>
std::complex<DAVector<T>> acosh(const std::complex<DAVector<T>>& c) {
    // sqrt(c - 1) sqrt(c + 1), not sqrt(c^2 - 1): the standard branch, with real part >= 0
    const CDA<T> a = add(T{-1}, c), b = add(T{1}, c);
    const Cx<T> z0 = con_of(c), a0 = con_of(a), b0 = con_of(b);
    if (zero(a0) || zero(b0)) return log(c + sqrt(a) * sqrt(b));
    const Cx<T> p = c_sqrt(a0), q = c_sqrt(b0);
    const Cx<T> w0 = {z0.re + p.re * q.re - p.im * q.im, z0.im + p.re * q.im + p.im * q.re};
    return from_derivative(c, inverse_sqrt(a) * inverse_sqrt(b), c_log(w0));
}

template<class T>
std::complex<DAVector<T>> atanh(const std::complex<DAVector<T>>& c) {
    const CDA<T> a = add(T{1}, c), b = add(T{1}, neg(c));
    const Cx<T> a0 = con_of(a), b0 = con_of(b);
    if (zero(a0) || zero(b0)) return (log(a) - log(b)) / 2.0;
    const Cx<T> la = c_log(a0), lb = c_log(b0);
    return from_derivative(c, inverse(a * b), Cx<T>{(la.re - lb.re) / T{2}, (la.im - lb.im) / T{2}});
}

// Complex pow helpers — template
template<class T>
static std::complex<DAVector<T>> cpow_pos(const std::complex<DAVector<T>>& v, int order) {
    std::complex<DAVector<T>> res;
    if (order == 0) {
        get_real(res).reset_const(1.0);
        get_imag(res).reset_const(0.0);
    } else if (order == 1) {
        res = v;
    } else if (order & 1) {
        res = v * cpow_pos(v * v, order / 2);
    } else {
        res = cpow_pos(v * v, order / 2);
    }
    return res;
}

template<class T>
std::complex<DAVector<T>> pow(const std::complex<DAVector<T>>& v, int order) {
    if (order < 0) {
        std::complex<DAVector<T>> inv = 1.0 / v;
        return cpow_pos(inv, -order);
    }
    return cpow_pos(v, order);
}

template<class T>
std::complex<DAVector<T>> pow(const std::complex<DAVector<T>>& v, double order) {
    if (std::floor(order) == order)
        return pow(v, static_cast<int>(order));
    const T a = static_cast<T>(order);
    const Cx<T> v0 = con_of(v);
    if (!zero(v0)) return cpow(v, a, c_pow(v0, a));
    return exp(DAVector<T>(order) * log(v));
}

// ===========================================================================
// Explicit instantiations for T = double
// ===========================================================================
template std::complex<DAVector<double>> exp(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> sqrt(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> log(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> asin(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> acos(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> atan(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> asinh(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> acosh(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> atanh(const std::complex<DAVector<double>>&);
template std::complex<DAVector<double>> pow(const std::complex<DAVector<double>>&, int);
template std::complex<DAVector<double>> pow(const std::complex<DAVector<double>>&, double);


#ifdef DA_WITH_SYMBOLIC

// ===========================================================================
// Helper: allocate SDA result in v's env
// ===========================================================================
static SDA sda_result_in_env(const SDA& v) {
    SDA res;
    if (res.env_ != v.env_) {
        res.env_->template pool<SymEngine::Expression>().free(res.slot_);
        res.env_ = v.env_;
        res.slot_ = v.env_->template pool<SymEngine::Expression>().alloc();
    }
    return res;
}

// ===========================================================================
// sqrt (SDA)
// ===========================================================================
SDA sqrt(const SDA& v) {
    SDA res = sda_result_in_env(v);
    // Check constant term is non-zero symbolically
    const SymEngine::Expression& c0 = v.env_->template pool<SymEngine::Expression>().slot(v.slot_)[0];
    if (da::is_zero(c0)) {
        // warn and return NaN-constant SDA
        std::cerr << "Warning: sqrt not defined because constant part is zero." << std::endl;
        SymEngine::Expression nan_val(std::numeric_limits<double>::quiet_NaN());
        detail::ad_const(v.env_->layout(),
                         v.env_->template pool<SymEngine::Expression>(), res.slot_, nan_val);
    } else {
        detail::ad_sqrt(v.env_->layout(),
                        v.env_->template pool<SymEngine::Expression>(), v.slot_, res.slot_);
    }
    return res;
}

// ===========================================================================
// exp (SDA)
// ===========================================================================
SDA exp(const SDA& v) {
    SDA res = sda_result_in_env(v);
    detail::ad_exp(v.env_->layout(),
                   v.env_->template pool<SymEngine::Expression>(), v.slot_, res.slot_);
    return res;
}

// ===========================================================================
// log (SDA)
// ===========================================================================
SDA log(const SDA& v) {
    SDA res = sda_result_in_env(v);
    const SymEngine::Expression& c0 = v.env_->template pool<SymEngine::Expression>().slot(v.slot_)[0];
    if (da::is_zero(c0)) {
        SymEngine::Expression neg_inf(-std::numeric_limits<double>::infinity());
        detail::ad_const(v.env_->layout(),
                         v.env_->template pool<SymEngine::Expression>(), res.slot_, neg_inf);
    } else {
        detail::ad_log(v.env_->layout(),
                       v.env_->template pool<SymEngine::Expression>(), v.slot_, res.slot_);
    }
    return res;
}

// ===========================================================================
// sin (SDA) — mirrors NDA sin: Taylor expansion around constant part
// ===========================================================================
SDA sin(const SDA& v) {
    SymEngine::Expression cons = v.con();
    SDA pol = v - cons;
    SDA high_order = pol;
    int ord = SDA::order();
    using E = SymEngine::Expression;
    std::vector<E> coefs(static_cast<std::size_t>(ord + 1));
    // sin Taylor: coefs[0]=sin(c0), coefs[1]=cos(c0), coefs[k] = -coefs[k-2]/(k*(k-1))
    // Use exact integer divisor to preserve rational arithmetic in SymEngine.
    coefs[0] = E(SymEngine::sin(cons.get_basic()));
    coefs[1] = E(SymEngine::cos(cons.get_basic()));
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] =
            -coefs[static_cast<std::size_t>(i-2)] / E(i*(i-1));
    SDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order *= pol;
    }
    return result;
}

// ===========================================================================
// cos (SDA)
// ===========================================================================
SDA cos(const SDA& v) {
    SymEngine::Expression cons = v.con();
    SDA pol = v - cons;
    SDA high_order = pol;
    int ord = SDA::order();
    using E = SymEngine::Expression;
    std::vector<E> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = E(SymEngine::cos(cons.get_basic()));
    coefs[1] = E(SymEngine::Expression(-1) * SymEngine::sin(cons.get_basic()));
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] =
            -coefs[static_cast<std::size_t>(i-2)] / E(i*(i-1));
    SDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order *= pol;
    }
    return result;
}

// ===========================================================================
// tan (SDA)
// ===========================================================================
SDA tan(const SDA& v) {
    return sin(v) / cos(v);
}

// ===========================================================================
// atan (SDA)
// ===========================================================================
SDA atan(const SDA& v) { return atan_impl(v); }

// ===========================================================================
// asin (SDA)
// ===========================================================================
SDA asin(const SDA& v) { return asin_impl(v); }

// ===========================================================================
// acos (SDA)
// ===========================================================================
SDA acos(const SDA& v) {
    const double half_pi = 1.57079632679489661923132169163975144209858469968755291048;
    return SDA(SymEngine::Expression(half_pi)) - asin(v);
}

// ===========================================================================
// sinh (SDA) — mirrors NDA direct Taylor expansion algorithm
// sinh(cons + pol) = sum_i coefs[i] * pol^i
// where coefs[0]=sinh(cons), coefs[1]=cosh(cons), coefs[i]=coefs[i-2]/(i*(i-1))
// Uses E(int) constructor to get exact SymEngine integer (preserves rational arithmetic).
// ===========================================================================
SDA sinh(const SDA& v) {
    using E = SymEngine::Expression;
    E cons = v.con();
    SDA pol = v - cons;          // purely non-constant part
    SDA high_order = pol;        // pol^1
    int ord = SDA::order();
    // symbolic Taylor coefficients — use exact integer divisors
    std::vector<E> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = E(SymEngine::sinh(cons.get_basic()));
    coefs[1] = E(SymEngine::cosh(cons.get_basic()));
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] =
            coefs[static_cast<std::size_t>(i-2)] / E(i*(i-1));
    SDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order = high_order * pol;
    }
    return result;
}

// ===========================================================================
// cosh (SDA) — mirrors NDA direct Taylor expansion algorithm
// cosh(cons + pol) = sum_i coefs[i] * pol^i
// where coefs[0]=cosh(cons), coefs[1]=sinh(cons), coefs[i]=coefs[i-2]/(i*(i-1))
// Uses E(int) constructor to get exact SymEngine integer (preserves rational arithmetic).
// ===========================================================================
SDA cosh(const SDA& v) {
    using E = SymEngine::Expression;
    E cons = v.con();
    SDA pol = v - cons;
    SDA high_order = pol;
    int ord = SDA::order();
    std::vector<E> coefs(static_cast<std::size_t>(ord + 1));
    coefs[0] = E(SymEngine::cosh(cons.get_basic()));
    coefs[1] = E(SymEngine::sinh(cons.get_basic()));
    for (int i = 2; i < ord + 1; ++i)
        coefs[static_cast<std::size_t>(i)] =
            coefs[static_cast<std::size_t>(i-2)] / E(i*(i-1));
    SDA result(coefs[0]);
    for (int i = 1; i < ord + 1; ++i) {
        result += coefs[static_cast<std::size_t>(i)] * high_order;
        high_order = high_order * pol;
    }
    return result;
}

// ===========================================================================
// tanh (SDA)
// ===========================================================================
SDA tanh(const SDA& v) { return tanh_impl(v); }

// ===========================================================================
// pow (SDA, int)
// ===========================================================================
static SDA sda_pow_pos(const SDA& v, int order) {
    if (order == 0) {
        SDA res = sda_result_in_env(v);
        detail::ad_const(v.env_->layout(),
                         v.env_->template pool<SymEngine::Expression>(),
                         res.slot_, SymEngine::Expression(1));
        return res;
    }
    if (order == 1) return v;
    if (order & 1) return v * sda_pow_pos(v * v, order / 2);
    return sda_pow_pos(v * v, order / 2);
}

SDA pow(const SDA& v, int order) {
    if (order < 0) {
        SDA inv = SymEngine::Expression(1) / v;
        return sda_pow_pos(inv, -order);
    }
    return sda_pow_pos(v, order);
}

// ===========================================================================
// pow (SDA, double)
// ===========================================================================
SDA pow(const SDA& v, double order) {
    if (std::floor(order) == order) return pow(v, static_cast<int>(order));
    return exp(SDA(SymEngine::Expression(order)) * log(v));
}

// ===========================================================================
// erf (SDA)
// ===========================================================================
SDA erf(const SDA& v) { return erf_impl(v); }

// ===========================================================================
// abs(complex<SDA>) — symbolic magnitude: sqrt(re^2 + im^2) as SDA
// ===========================================================================
SDA abs(const std::complex<SDA>& cv) {
    const SDA& re = get_real(cv);
    const SDA& im = get_imag(cv);
    return sqrt(re * re + im * im);
}

// ===========================================================================
// Explicit instantiations for T = Expression (symbolic complex DA functions)
// ===========================================================================
template std::complex<DAVector<SymEngine::Expression>> exp(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> sqrt(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> log(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> asin(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> acos(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> atan(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> asinh(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> acosh(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> atanh(const std::complex<DAVector<SymEngine::Expression>>&);
template std::complex<DAVector<SymEngine::Expression>> pow(const std::complex<DAVector<SymEngine::Expression>>&, int);
template std::complex<DAVector<SymEngine::Expression>> pow(const std::complex<DAVector<SymEngine::Expression>>&, double);

#endif // DA_WITH_SYMBOLIC

} // namespace da
