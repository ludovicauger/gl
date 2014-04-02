/*
* Copyright 2011 ECMWF
* 
* This software was developed at ECMWF for evaluation
* and may be used for academic and research purposes only.
* The software is provided as is without any warranty.
* 
* This software can be used, copied and modified but not
* redistributed or sold. This notice must be reproduced
* on each copy made.
*/

#ifndef OOPS_ASSIMILATION_SADDLEPOINTPRECONDMATRIX_H_
#define OOPS_ASSIMILATION_SADDLEPOINTPRECONDMATRIX_H_

#include <boost/noncopyable.hpp>
#include <boost/scoped_ptr.hpp>

#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/DualVector.h"
#include "oops/assimilation/SaddlePointVector.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"

namespace oops {

  /// The preconditioner for the saddle-point minimizer.
  /*!
   *  The solvers represent matrices as objects that implement a "multiply"
   *  method. This class defines objects that apply the saddle-point matrix.
   */

// -----------------------------------------------------------------------------
template<typename MODEL>
class SaddlePointPrecondMatrix : private boost::noncopyable {
  typedef typename MODEL::Increment             Increment_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef SaddlePointVector<MODEL>   SPVector_;

 public:
  explicit SaddlePointPrecondMatrix(const CostFct_ & j): j_(j) {}
  void multiply(const SPVector_ &, SPVector_ &) const;

 private:
  CtrlInc_ * Lhatinv(const CtrlInc_ &, const int) const;
  CtrlInc_ * Lhatinvt(const CtrlInc_ &, const int) const;

  CostFct_ const & j_;
};

// =============================================================================

template<typename MODEL>
void SaddlePointPrecondMatrix<MODEL>::multiply(const SPVector_ & x,
                                               SPVector_ & z) const {
  z.lambda().clear();
  int norder = 0;  // truncation order for Lhatinv and Lhatinvt

  z.lambda().dx(Lhatinvt(x.dx(), norder));

  CtrlInc_ l(z.lambda().dx());
  j_.jb().Bmult(z.lambda().dx(), l);
  l *= -1.0;
  l += x.lambda().dx();
  z.dx(Lhatinv(l, norder));

  for (unsigned jj = 0; jj < j_.nterms(); ++jj) {
    z.lambda().append(j_.jterm(jj).CovarMinv(*x.lambda().getv(jj)));
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * SaddlePointPrecondMatrix<MODEL>::Lhatinv(
                              const CtrlInc_ & xx, const int norder) const {
// Approximate L=I + (I-L) + (I-L)^2 + ... + (I-L)^norder
  PostProcessor<Increment_> post;
  PostProcessorTL<Increment_> cost;

  CtrlInc_ * zz = new CtrlInc_(xx);
  CtrlInc_ ww(xx);

  for (int i = 0; i < norder; ++i) {
    j_.runTLM(ww, post, cost);
    ww.shift_front();
    *zz += ww;
  }

  return zz;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
ControlIncrement<MODEL> * SaddlePointPrecondMatrix<MODEL>::Lhatinvt(
                               const CtrlInc_ & xx, const int norder) const {
// Approximate L'=I + (I-L') + (I-L')^2 + ... + (I-L')^norder
  PostProcessor<Increment_> post;
  PostProcessorAD<Increment_> cost;

  CtrlInc_ * zz = new CtrlInc_(xx);
  CtrlInc_ ww(xx);

  for (int i = 0; i < norder; ++i) {
    ww.shift_back();
    j_.runADJ(ww, post, cost);
    *zz += ww;
  }

  return zz;
}

// -----------------------------------------------------------------------------
}  // namespace oops

#endif  // OOPS_ASSIMILATION_SADDLEPOINTPRECONDMATRIX_H_
