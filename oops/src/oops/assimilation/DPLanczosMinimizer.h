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

#ifndef OOPS_ASSIMILATION_DPLANCZOSMINIMIZER_H_
#define OOPS_ASSIMILATION_DPLANCZOSMINIMIZER_H_

#include <vector>

#include "logger/Logger.h"
#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/DPLanczos.h"
#include "oops/assimilation/FMatrix.h"
#include "oops/assimilation/HtRinvHMatrix.h"
#include "oops/assimilation/Minimizer.h"
#include "util/Config.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace util {
  class Config;
}

namespace oops {

/// DPLanczos Minimizer
/*!
 * Lanczos version of DPCG Minimizer
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class DPLanczosMinimizer : public Minimizer<MODEL> {
  typedef CostFunction<MODEL>        CostFct_;
  typedef ControlIncrement<MODEL>    CtrlInc_;

 public:
  DPLanczosMinimizer() {}
  ~DPLanczosMinimizer() {}
  void minimize(const CostFct_ &, CtrlInc_ &, const util::Config &);

 private:
  FMatrix<CtrlInc_> F_;
  std::vector<CtrlInc_> Zl_;
  std::vector<CtrlInc_> Zhl_;
  std::vector<double> alphas_;
  std::vector<double> betas_;
};

// =============================================================================

template<typename MODEL>
void DPLanczosMinimizer<MODEL>::minimize(const CostFct_ & J, CtrlInc_ & dx,
                                         const util::Config & config) {
  int ninner = config.getInt("ninner");
  double gnreduc = config.getReal("gradient_norm_reduction");

  LOG(Trace) << "DPLanczosMinimizer: max iter = " << ninner
             << ", requested norm reduction = " << gnreduc;

// Define the matrices
  BMatrix<MODEL> B(J);
  HtRinvHMatrix<MODEL> HtRinvH(J);

// Define minimisation starting point
  dx.zero();
  CtrlInc_ dh(dx);
  LOG(Info) << "DPLanczosMinimizer input" << dx;

// Compute RHS
  CtrlInc_ rhs = J.getGradientFG();
  rhs *= -1.0;
  LOG(Info) << "DPLanczosMinimizer rhs" << rhs;

// Generate the preconditioner F
  F_.setup(Zhl_, Zl_, alphas_, betas_);

// Solve the linear system
  double reduc = DPLanczos(dx, dh, rhs, B, HtRinvH, F_, ninner, gnreduc,
                           Zhl_, Zl_, alphas_, betas_);

  LOG(Info) << "DPLanczosMinimizer reduction in residual norm = " << reduc;

  J.jb().updateGradient(dh);
  LOG(Info) << "DPLanczosMinimizer output" << dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_DPLANCZOSMINIMIZER_H_
