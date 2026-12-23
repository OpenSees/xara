// poly34.cpp : solution of cubic and quartic equation
// (c) Khashin S.I. http://math.ivanovo.ac.ru/dalgebra/Khashin/index.html
// khash2 (at) gmail.com
// Thanks to Alexandr Rakhmanin <rakhmanin (at) gmail.com>
// Thanks to John Fairman <jfairman1066 (at) gmail.com>
//
// public domain
//
#include <algorithm>
#include <cmath>

#include "poly34.h" // solution of cubic and quartic equation
#define TwoPi 6.28318530717958648
constexpr static double eps = 1e-14; // relative tolerance

// x - array of size 2
// return 2: 2 real roots x[0], x[1]
// return 0: pair of complex roots: x[0]+-i*x[1]
int
SolveP2(double* x, double a, double b)
{
  // solve equation x^2 + a*x + b = 0
  double D = 0.25 * a * a - b;
  if (D >= 0) {
    D    = std::sqrt(D);
    x[0] = -0.5 * a + D;
    x[1] = -0.5 * a - D;
    return 2;
  }
  x[0] = -0.5 * a;
  x[1] = std::sqrt(-D);
  return 0;
}

//---------------------------------------------------------------------------
// x - array of size 3
// In case 3 real roots: => x[0], x[1], x[2], return 3
//         2 real roots: x[0], x[1],          return 2
//         1 real root : x[0], x[1] +- i*x[2], return 1
int
SolveP3(double* x, double a, double b, double c)
{ // solve cubic equation x^3 + a*x^2 + b*x + c = 0
  double a2 = a * a;
  double q  = (a2 - 3 * b) / 9;
  double r  = (a * (2 * a2 - 9 * b) + 27 * c) / 54;
  // equation y^3 - 3q*y + 2r = 0 where x = y-a/3
  // q and r are compared with the size of the terms they are computed from
  double sq = std::fmax(a2, std::fabs(b));
  double sr = std::fmax(std::fabs(a) * sq, std::fabs(c));

  if (std::fabs(q) <= eps * sq && std::fabs(r) <= eps * sr) { // three identical roots
    x[0] = x[1] = x[2] = -a / 3;
    return 3;
  }
  double r2 = r * r;
  double q3 = q * q * q;
  double A, B;
  if (q > 0 && r2 <= q3 * (1 + eps)) {
    double t = r / std::sqrt(q3);
    if (t < -1)
      t = -1;
    if (t > 1)
      t = 1;
    t = std::acos(t);
    a /= 3;
    q    = -2 * std::sqrt(q);
    x[0] = q * std::cos(t / 3) - a;
    x[1] = q * std::cos((t + TwoPi) / 3) - a;
    x[2] = q * std::cos((t - TwoPi) / 3) - a;
    return 3;
  }
  else {
    // also covers q=0, where y^3 = -2r
    A = -std::cbrt(std::fabs(r) + std::sqrt(r2 - q3));
    if (r < 0)
      A = -A;
    B = (A == 0 ? 0 : q / A);

    a /= 3;
    x[0] = (A + B) - a;
    x[1] = -0.5 * (A + B) - a;
    x[2] = 0.5 * std::sqrt(3.) * (A - B);
    if (std::fabs(x[2]) <= eps * (std::fabs(A + B) + std::fabs(a))) {
      x[2] = x[1];
      return 2;
    }
    return 1;
  }
} // SolveP3(double *x,double a,double b,double c)


//---------------------------------------------------------------------------
// a>=0!
void
CSqrt(double x, double y, double& a, double& b) // returns:  a+i*s = sqrt(x+i*y)
{
  double r = std::sqrt(x * x + y * y);
  if (y == 0) {
    r = std::sqrt(r);
    if (x >= 0) {
      a = r;
      b = 0;
    } else {
      a = 0;
      b = r;
    }
  }
  else { // y != 0
    // compute the larger part first, to avoid cancellation in r+x or r-x
    if (x >= 0) {
      a = std::sqrt(0.5 * (r + x));
      b = 0.5 * y / a;
    } else {
      b = std::copysign(std::sqrt(0.5 * (r - x)), y);
      a = 0.5 * y / b;
    }
  }
}

//---------------------------------------------------------------------------
int
SolveP4Bi(double* x, double b, double d) // solve equation x^4 + b*x^2 + d = 0
{
  double D = b * b - 4 * d;
  if (D >= 0) {
    double sD = std::sqrt(D);
    double x1 = (-b + sD) / 2;
    double x2 = (-b - sD) / 2; // x2 <= x1
    if (x2 >= 0)               // 0 <= x2 <= x1, 4 real roots
    {
      double sx1 = std::sqrt(x1);
      double sx2 = std::sqrt(x2);
      x[0]       = -sx1;
      x[1]       = sx1;
      x[2]       = -sx2;
      x[3]       = sx2;
      return 4;
    }
    if (x1 < 0) // x2 <= x1 < 0, two pair of imaginary roots
    {
      double sx1 = std::sqrt(-x1);
      double sx2 = std::sqrt(-x2);
      x[0]       = 0;
      x[1]       = sx1;
      x[2]       = 0;
      x[3]       = sx2;
      return 0;
    }
    // now x2 < 0 <= x1 , two real roots and one pair of imginary root
    double sx1 = std::sqrt(x1);
    double sx2 = std::sqrt(-x2);
    x[0]       = -sx1;
    x[1]       = sx1;
    x[2]       = 0;
    x[3]       = sx2;
    return 2;
  } else { // if( D < 0 ), two pair of compex roots
    double sD2 = 0.5 * std::sqrt(-D);
    CSqrt(-0.5 * b, sD2, x[0], x[1]);
    x[2] = -x[0]; // second pair is the negative of the first
    x[3] = x[1];
    return 0;
  } // if( D>=0 )
} // SolveP4Bi(double *x, double b, double d)	// solve equation x^4 + b*x^2 d

//---------------------------------------------------------------------------
int
SolveP4De(double* x, double b, double c, double d) // solve equation x^4 + b*x^2 + c*x + d
{
  //if( c==0 ) return SolveP4Bi(x,b,d); // After that, c!=0
  if (std::fabs(c) <=
      eps * std::fmax(std::fabs(b) * std::sqrt(std::fabs(b)), std::pow(std::fabs(d), 0.75)))
    return SolveP4Bi(x, b, d); // After that, c!=0

  int res3 = SolveP3(x, 2 * b, b * b - 4 * d, -c * c); // solve resolvent
  // by Viet theorem:  x1*x2*x3=-c*c not equals to 0, so x1!=0, x2!=0, x3!=0
  if (res3 > 1) // 3 real roots,
  {
    std::sort(x, x + 3); // sort roots to x[0] <= x[1] <= x[2]
    // Note: x[0]*x[1]*x[2]= c*c > 0
    // so x[0] and x[1] have the same sign, but rounding can flip the smaller one
    if (x[0] + x[1] > 0) // all roots are positive
    {
      double sz1 = std::sqrt(std::fmax(x[0], 0.));
      double sz2 = std::sqrt(x[1]);
      double sz3 = std::sqrt(x[2]);
      // Note: sz1*sz2*sz3= -c (and not equal to 0)
      if (c > 0) {
        x[0] = (-sz1 - sz2 - sz3) / 2;
        x[1] = (-sz1 + sz2 + sz3) / 2;
        x[2] = (+sz1 - sz2 + sz3) / 2;
        x[3] = (+sz1 + sz2 - sz3) / 2;
        return 4;
      }
      // now: c<0
      x[0] = (-sz1 - sz2 + sz3) / 2;
      x[1] = (-sz1 + sz2 - sz3) / 2;
      x[2] = (+sz1 - sz2 - sz3) / 2;
      x[3] = (+sz1 + sz2 + sz3) / 2;
      return 4;
    } // if( x[0]+x[1] > 0) // all roots are positive
    // now x[0] <= x[1] < 0, x[2] > 0
    // two pair of comlex roots
    double sz1 = std::sqrt(-x[0]);
    double sz2 = std::sqrt(std::fmax(-x[1], 0.));
    double sz3 = std::sqrt(x[2]);

    if (c > 0) // sign = -1
    {
      x[0] = -sz3 / 2;
      x[1] = (sz1 - sz2) / 2; // x[0]+-i*x[1]
      x[2] = sz3 / 2;
      x[3] = (-sz1 - sz2) / 2; // x[2]+-i*x[3]
      return 0;
    }
    // now: c<0 , sign = +1
    x[0] = sz3 / 2;
    x[1] = (-sz1 + sz2) / 2;
    x[2] = -sz3 / 2;
    x[3] = (sz1 + sz2) / 2;
    return 0;
  } // if( res3>1 )	// 3 real roots,
  // now resoventa have 1 real and pair of compex roots
  // x[0] - real root, and x[0]>0,
  // x[1]+-i*x[2] - complex roots,
  // x[0] must be >=0. But one times x[0]=~ 1e-17, so:
  if (x[0] < 0)
    x[0] = 0;
  double sz1 = std::sqrt(x[0]);
  double szr, szi;
  CSqrt(x[1], x[2], szr, szi); // (szr+i*szi)^2 = x[1]+i*x[2]

  if (c > 0) // sign = -1
  {
    x[0] = -sz1 / 2 - szr; // 1st real root
    x[1] = -sz1 / 2 + szr; // 2nd real root
    x[2] = sz1 / 2;
    x[3] = szi;
    return 2;
  }
  // now: c<0 , sign = +1
  x[0] = sz1 / 2 - szr; // 1st real root
  x[1] = sz1 / 2 + szr; // 2nd real root
  x[2] = -sz1 / 2;
  x[3] = szi;
  return 2;
} // SolveP4De(double *x, double b, double c, double d)	// solve equation x^4 + b*x^2 + c*x + d

//-----------------------------------------------------------------------------
double
N4Step(double x, double a, double b, double c, double d)
// one Newton step for x^4 + a*x^3 + b*x^2 + c*x + d
{
  double fxs = ((4 * x + 3 * a) * x + 2 * b) * x + c; // f'(x)
  if (fxs == 0)
    return x;                                      //return 1e99; <<-- FIXED!
  double fx = (((x + a) * x + b) * x + c) * x + d; // f(x)
  return x - fx / fxs;
}

//-----------------------------------------------------------------------------
// x - array of size 4
// return 4: 4 real roots x[0], x[1], x[2], x[3], possible multiple roots
// return 2: 2 real roots x[0], x[1] and complex x[2]+-i*x[3],
// return 0: two pair of complex roots: x[0]+-i*x[1],  x[2]+-i*x[3],
int
SolveP4(double* x, double a, double b, double c, double d)
{ // solve equation x^4 + a*x^3 + b*x^2 + c*x + d by Dekart-Euler method
  // move to a=0:
  double d1 = d + 0.25 * a * (0.25 * b * a - 3. / 64 * a * a * a - c);
  double c1 = c + 0.5 * a * (0.25 * a * a - b);
  double b1 = b - 0.375 * a * a;
  int res   = SolveP4De(x, b1, c1, d1);
  if (res == 4) {
    x[0] -= a / 4;
    x[1] -= a / 4;
    x[2] -= a / 4;
    x[3] -= a / 4;
  } 
  else if (res == 2) {
    x[0] -= a / 4;
    x[1] -= a / 4;
    x[2] -= a / 4;
  } 
  else {
    x[0] -= a / 4;
    x[2] -= a / 4;
  }
  // one Newton step for each real root:
  if (res > 0) {
    x[0] = N4Step(x[0], a, b, c, d);
    x[1] = N4Step(x[1], a, b, c, d);
  }
  if (res > 2) {
    x[2] = N4Step(x[2], a, b, c, d);
    x[3] = N4Step(x[3], a, b, c, d);
  }
  return res;
}

//-----------------------------------------------------------------------------
#define F5(t) (((((t + a) * t + b) * t + c) * t + d) * t + e)
//-----------------------------------------------------------------------------
double
SolveP5_1(double a, double b, double c, double d, double e)
// return real root of x^5 + a*x^4 + b*x^3 + c*x^2 + d*x + e = 0
// Newton iteration, safeguarded by bisection
{
  if (e == 0)
    return 0;

  // Fujiwara bound: every root satisfies |x| <= brd
  double brd = std::fabs(a);
  brd        = std::fmax(brd, std::sqrt(std::fabs(b)));
  brd        = std::fmax(brd, std::cbrt(std::fabs(c)));
  brd        = std::fmax(brd, std::sqrt(std::sqrt(std::fabs(d))));
  brd        = std::fmax(brd, std::pow(std::fabs(e), 0.2));
  brd *= 2.01; // slightly more than 2, for rounding

  // f(x0)<0, f(x1)>0
  double x0    = e < 0 ? 0 : -brd;
  double x1    = e < 0 ? brd : 0;
  double x2    = 0.5 * (x0 + x1);
  double dxold = brd, dx = brd;

  for (int cnt = 0; cnt < 200; cnt++) {
    double f2 = F5(x2);
    if (f2 == 0)
      return x2;
    if (f2 > 0)
      x1 = x2;
    else
      x0 = x2;
    double f2s = (((5 * x2 + 4 * a) * x2 + 3 * b) * x2 + 2 * c) * x2 + d; // f'(x2)

    // Newton step if it stays in (x0,x1) and converges fast enough, else bisection
    double xn = f2s != 0 ? x2 - f2 / f2s : x0;
    if (!(xn > x0 && xn < x1) || std::fabs(2 * f2) > std::fabs(dxold * f2s))
      xn = 0.5 * (x0 + x1);
    dxold = dx;
    dx    = xn - x2;
    x2    = xn;
    if (std::fabs(dx) <= 4e-16 * std::fabs(x2))
      break;
  }
  return x2;
}

// SolveP5_1(double a,double b,double c,double d,double e)
// return real root of x^5 + a*x^4 + b*x^3 + c*x^2 + d*x + e = 0
//-----------------------------------------------------------------------------
int
SolveP5(double* x, double a, double b, double c, double d,
        double e) // solve equation x^5 + a*x^4 + b*x^3 + c*x^2 + d*x + e = 0
{
  double r = x[0] = SolveP5_1(a, b, c, d, e);
  double a1 = a + r, b1 = b + r * a1, c1 = c + r * b1, d1 = d + r * c1;
  return 1 + SolveP4(x + 1, a1, b1, c1, d1);
}
