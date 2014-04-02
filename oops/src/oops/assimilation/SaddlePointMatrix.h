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

#ifndef OOPS_ASSIMILATION_SADDLEPOINTMATRIX_H_
#define OOPS_ASSIMILATION_SADDLEPOINTMATRIX_H_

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

/// The Saddle-point matrix.
/*!
 *  The solvers represent matrices as objects that implement a "multiply"
 *  method. This class defines objects that apply the saddle-point matrix.
 */

template<typename MODEL>
class SaddlePointMatrix : private boost::noncopyable {
  typedef typename MODEL::Increment             Increment_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef SaddlePointVector<MODEL>   SPVector_;

 public:
  explicit SaddlePointMatrix(const CostFct_ & j): j_(j) {}
  void multiply(const SPVector_ &, SPVector_ &) const;

 private:
  CostFct_ const & j_;
};

}  // namespace oops

// ====================================================================================

namespace oops {

template<typename MODEL>
void SaddlePointMatrix<MODEL>::multiply(const SPVector_ & x,
                                        SPVector_ & z) const {
  PostProcessor<Increment_> post;

// The three blocks below could be done in parallel

// ADJ block
  PostProcessorAD<Increment_> costad;
  z.dx(j_.jb().evaluateAD(x.lambda().dx()));
  for (unsigned jj = 0; jj < j_.nterms(); ++jj) {
    costad.enrollProcessor(j_.jterm(jj).setupAD(x.lambda().getv(jj)));
  }
  j_.runADJ(z.dx(), post, costad);
  z.dx() += x.lambda().dx();

// TLM block
  ControlIncrement<MODEL> ww(x.dx());
  PostProcessorTL<Increment_> costtl;
  for (unsigned jj = 0; jj < j_.nterms(); ++jj) {
    costtl.enrollProcessor(j_.jterm(jj).setupTL(ww));
  }
  j_.runTLM(ww, post, costtl);
  z.lambda().clear();
  z.lambda().dx(j_.jb().evaluateTL(ww, x.dx()));
  for (unsigned jj = 0; jj < j_.nterms(); ++jj) {
    z.lambda().append(costtl.releaseOutputFromTL(jj));
  }

// Diagonal block
  DualVector<MODEL> diag;
  diag.dx(j_.jb().newIncrement());
  j_.jb().Bmult(x.lambda().dx(), diag.dx());
  for (unsigned jj = 0; jj < j_.nterms(); ++jj) {
    diag.append(j_.jterm(jj).CovarMult(*x.lambda().getv(jj)));
  }

// The three blocks above could be done in parallel

  z.lambda() += diag;
}

}  // namespace oops

#endif  // OOPS_ASSIMILATION_SADDLEPOINTMATRIX_H_
