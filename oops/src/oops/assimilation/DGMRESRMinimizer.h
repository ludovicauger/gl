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

#ifndef OOPS_ASSIMILATION_DGMRESRMINIMIZER_H_
#define OOPS_ASSIMILATION_DGMRESRMINIMIZER_H_

#include "logger/Logger.h"
#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/DGMRESR.h"
#include "oops/assimilation/HtRinvHMatrix.h"
#include "oops/assimilation/Minimizer.h"
#include "util/Config.h"
#include "util/IdentityMatrix.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace util {
  class Config;
}

namespace oops {

/// Double GMRESR Minimizer
/*!
 * Following Derber and Rosati (1989), an alternative to the change of
 * variable based on the \f$ B^{1/2}\f$ to precondition the variational
 * minimisation problem is to use the auxiliary variable \f$ \hat{x}=B^{-1}x\f$
 * and to update it in parallel to \f$ x\f$. \f$ J_b\f$ is then computed as
 * \f$ x^T\hat{x}\f$ eliminating the need for \f$ B^{-1}\f$ or \f$ B^{1/2}\f$.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class DGMRESRMinimizer : public Minimizer<MODEL> {
  typedef CostFunction<MODEL>        CostFct_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
  DGMRESRMinimizer() {}
  ~DGMRESRMinimizer() {}
  void minimize(const CostFct_ &, CtrlInc_ &, const util::Config &);
};

// -----------------------------------------------------------------------------
}  // namespace oops

// ====================================================================================

// -----------------------------------------------------------------------------
namespace oops {
// -----------------------------------------------------------------------------

template<typename MODEL>
void DGMRESRMinimizer<MODEL>::minimize(const CostFct_ & J, CtrlInc_ & dx,
                                       const util::Config & config) {
  int ninner = config.getInt("ninner");
  double gnreduc = config.getReal("gradient_norm_reduction");

  LOG(Trace) << "DGMRESRMinimizer: max iter = " << ninner <<
                ", requested norm reduction = " << gnreduc;

  dx.zero();
  CtrlInc_ dh(dx);
  LOG(Info) << "DGMRESRMinimizer input" << dx;

// Compute RHS
  CtrlInc_ rhs = J.getGradientFG();
  rhs *= -1.0;
  LOG(Info) << "DGMRESRMinimizer rhs" << rhs;

// Define the matrices
  IdentityMatrix<CtrlInc_> I;
  BMatrix<MODEL> B(J);
  HtRinvHMatrix<MODEL> HtRinvH(J);

// Solve the linear system
  double reduc = DGMRESR(dx, dh, rhs, B, HtRinvH, I, ninner, gnreduc);

  LOG(Info) << "DGMRESRMinimizer reduction in residual norm = " << reduc;

  J.jb().updateGradient(dh);
  LOG(Info) << "DGMRESRMinimizer output" << dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_DGMRESRMINIMIZER_H_
