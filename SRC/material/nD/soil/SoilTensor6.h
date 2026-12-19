// SoilTensor6.h
//
// Fixed-size, inline counterparts of Vector(6), T2Vector and MultiYieldSurface
// for the inner loops of the multi-yield-surface soil models. Same operations,
// in the same order, as the originals (so results are unchanged), without heap
// storage or out-of-line calls. The surfaces of a material point are contiguous.
//
// Tensor components: 11 22 33 12 23 31, tensor (not engineering) shear.

#ifndef _SoilTensor6_H_
#define _SoilTensor6_H_

#include <math.h>
#include <stdlib.h>
#include <Vector.h>
#include <T2Vector.h>   // LOW_LIMIT, UP_LIMIT

class SoilVec6
{
public:
  SoilVec6() { Zero(); }
  explicit SoilVec6(const Vector &o) { *this = o; }
  SoilVec6 &operator=(const Vector &o) {
    if (o.Size() != 6) {
      opserr << "FATAL:SoilVec6: vector size not equal 6" << endln;
      exit(-1);
    }
    for (int i=0; i<6; i++) v[i] = o(i);
    return *this;
  }

  double  operator[](int i) const { return v[i]; }
  double &operator[](int i)       { return v[i]; }
  double  operator()(int i) const { return v[i]; }
  double &operator()(int i)       { return v[i]; }
  double *data() { return v; }

  void Zero() { for (int i=0; i<6; i++) v[i] = 0.; }

  // this = this*thisFact + other*otherFact (thisFact == 0 ignores old values)
  void addVector(double thisFact, const SoilVec6 &o, double otherFact) {
    if (thisFact == 1.0)
      for (int i=0; i<6; i++) v[i] += o.v[i]*otherFact;
    else if (thisFact == 0.0)
      for (int i=0; i<6; i++) v[i] = o.v[i]*otherFact;
    else
      for (int i=0; i<6; i++) v[i] = v[i]*thisFact + o.v[i]*otherFact;
  }
  SoilVec6 &operator+=(const SoilVec6 &o) { for (int i=0; i<6; i++) v[i] += o.v[i]; return *this; }
  SoilVec6 &operator-=(const SoilVec6 &o) { for (int i=0; i<6; i++) v[i] -= o.v[i]; return *this; }
  SoilVec6 &operator*=(double f) { for (int i=0; i<6; i++) v[i] *= f; return *this; }
  SoilVec6 &operator/=(double f) {
    if (f == 0.0) for (int i=0; i<6; i++) v[i] = 1.0e200;   // as Vector::operator/=
    else          for (int i=0; i<6; i++) v[i] /= f;
    return *this;
  }
  SoilVec6 operator/(double f) const { SoilVec6 r(*this); r /= f; return r; }

private:
  double v[6];
};

// a:b
inline double operator&&(const SoilVec6 &a, const SoilVec6 &b)
{
  double r = 0.;
  for (int i=0; i<3; i++) r += a[i]*b[i] + 2*a[i+3]*b[i+3];
  return r;
}


class SoilTensor
{
public:
  SoilTensor() : theVolume(0.) {}
  explicit SoilTensor(const SoilVec6 &init) { setData(init); }

  void setData(const SoilVec6 &init, int isEngrgStrain = 0) {
    t = init;
    theVolume = (t[0]+t[1]+t[2])/3.0;
    for (int i=0; i<3; i++) {
      d[i] = t[i] - theVolume;
      d[i+3] = t[i+3];
      if (isEngrgStrain == 1) { d[i+3] /= 2.; t[i+3] /= 2.; }
    }
  }
  void setData(const SoilVec6 &deviat, double volume) {
    theVolume = volume;
    double devolum = (deviat[0]+deviat[1]+deviat[2])/3.;
    for (int i=0; i<3; i++) {
      d[i] = deviat[i] - devolum;
      d[i+3] = deviat[i+3];
      t[i] = d[i] + theVolume;
      t[i+3] = d[i+3];
    }
  }

  const SoilVec6 &t2Vector() const { return t; }
  SoilVec6 engineering() const { SoilVec6 e(t); for (int i=3; i<6; i++) e[i] *= 2.; return e; }
  const SoilVec6 &deviator() const { return d; }
  double volume() const { return theVolume; }
  double *data() { return t.data(); }

  double deviatorLength() const { return sqrt(d && d); }
  double octahedralShear(int isEngrgStrain = 0) const {
    return isEngrgStrain ? 2.*sqrt(1./3.)*deviatorLength() : sqrt(1./3.)*deviatorLength();
  }
  double deviatorRatio(double residualPress = 0.) const {
    if ((fabs(theVolume)+fabs(residualPress)) <= LOW_LIMIT) {
      opserr << "FATAL:SoilTensor::deviatorRatio(): volume <=" << LOW_LIMIT << endln;
      exit(-1);
    }
    return sqrt(3./2.*(d && d)) / (fabs(theVolume)+fabs(residualPress));
  }
  SoilVec6 unitT2Vector() const {
    SoilVec6 u(t);
    double length = sqrt(t && t);
    if (length <= LOW_LIMIT) {
      opserr << "WARNING:SoilTensor::unitT2Vector(): vector length <=" << LOW_LIMIT << endln;
      u /= LOW_LIMIT;
    } else
      u /= length;
    return u;
  }
  int isZero() const { for (int i=0; i<6; i++) if (t[i] != 0.0) return 0; return 1; }

private:
  SoilVec6 t, d;      // full tensor, deviator
  double theVolume;   // mean of the normal components
};


class SoilYieldSurface
{
public:
  SoilYieldSurface() : theSize(0.), plastShearModulus(0.) {}
  SoilYieldSurface(const SoilVec6 &c, double size, double modulus)
    : theSize(size), plastShearModulus(modulus), theCenter(c) {}
  void setData(const SoilVec6 &c, double size, double modulus)
    { theCenter = c; theSize = size; plastShearModulus = modulus; }
  const SoilVec6 &center() const { return theCenter; }
  double size() const { return theSize; }
  double modulus() const { return plastShearModulus; }
  void setCenter(const SoilVec6 &c) { theCenter = c; }

private:
  double theSize;
  double plastShearModulus;
  SoilVec6 theCenter;
};

// The yield surfaces of one PressureDependMultiYield02 Gauss point: the
// centres belong to the point, the sizes and plastic moduli to the material
// (one table per material, shared by all its copies). Surfaces are numbered
// 1..n as in the original arrays; slot 0 is not stored.
class SoilSurfaceRef
{
public:
  SoilSurfaceRef(SoilVec6 *c, double *sm) : c_(c), sm_(sm) {}
  const SoilVec6 &center() const { return *c_; }
  double size() const { return sm_[0]; }
  double modulus() const { return sm_[1]; }
  void setCenter(const SoilVec6 &c) { *c_ = c; }
  void setData(const SoilVec6 &c, double size, double modulus)
    { *c_ = c; sm_[0] = size; sm_[1] = modulus; }
  // between surfaces of one material only the centre differs
  SoilSurfaceRef &operator=(const SoilSurfaceRef &o) { *c_ = *o.c_; return *this; }
  SoilSurfaceRef &operator=(const SoilYieldSurface &s)
    { setData(s.center(), s.size(), s.modulus()); return *this; }

private:
  SoilVec6 *c_;
  double *sm_;
};

class SoilSurfaceSet
{
public:
  SoilSurfaceSet() : c_(0), sm_(0) {}
  ~SoilSurfaceSet() { delete [] c_; }
  void allocate(int n, double *sharedTable)
    { delete [] c_; c_ = new SoilVec6[n]; sm_ = sharedTable; }
  // surface 0 is never set: the old arrays kept it at zero, read e.g. as the
  // surface below surface 1
  SoilSurfaceRef operator[](int i) const {
    static SoilVec6 zeroCenter;
    static double zeroSizeModulus[2] = {0., 0.};
    if (i == 0) return SoilSurfaceRef(&zeroCenter, zeroSizeModulus);
    return SoilSurfaceRef(c_+i-1, sm_+2*(i-1));
  }

private:
  SoilSurfaceSet(const SoilSurfaceSet &);
  SoilSurfaceSet &operator=(const SoilSurfaceSet &);
  SoilVec6 *c_;
  double *sm_;
};

#endif
