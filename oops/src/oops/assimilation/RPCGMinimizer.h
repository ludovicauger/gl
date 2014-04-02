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

#ifndef OOPS_ASSIMILATION_RPCGMINIMIZER_H_
#define OOPS_ASSIMILATION_RPCGMINIMIZER_H_

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/DualVector.h"
#include "oops/assimilation/HBHtMatrix.h"
#include "oops/assimilation/HMatrix.h"
#include "oops/assimilation/HtMatrix.h"
#include "oops/assimilation/Minimizer.h"
#include "oops/assimilation/RPCG.h"
#include "oops/assimilation/RinvMatrix.h"
#include "util/Config.h"
#include "util/IdentityMatrix.h"
#include "util/dot_product.h"

namespace util {
  class Config;
}

namespace oops {

/// RPCG Minimizer
/*!
 * Observation space minimisation algorithm from
 * Gratton and Tshimanga, QJRMS, 135: 1573-1585 (2009).
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class RPCGMinimizer : public Minimizer<MODEL> {
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef CostFunction<MODEL>        CostFct_;
  typedef DualVector<MODEL>          Dual_;

 public:
  RPCGMinimizer() {}
  ~RPCGMinimizer() {}
  void minimize(const CostFct_ &, CtrlInc_ &, const util::Config &);
};

// =============================================================================

template<typename MODEL>
void RPCGMinimizer<MODEL>::minimize(const CostFct_ & J, CtrlInc_ & dx,
                                    const util::Config & config) {
  int ninner = config.getInt("ninner");
  double gnreduc = config.getReal("gradient_norm_reduction");

  LOG(Info) << "RPCGMinimizer: max iter = " << ninner
            << ", requested norm reduction = " << gnreduc;

// Define the matrices
  IdentityMatrix<Dual_> I;
  const HBHtMatrix<MODEL> HBHt(J);
  const HtMatrix<MODEL> Ht(J);
  const RinvMatrix<MODEL> Rinv(J);
  const HMatrix<MODEL> H(J);

// Define minimisation starting point in dual space
  Dual_ vv;
  for (unsigned jj = 0; jj < J.nterms(); ++jj) {
    vv.append(J.jterm(jj).newDualVector());
  }
  double vvp;

// Get R^{-1} d
  Dual_ rr;
  for (unsigned jj = 0; jj < J.nterms(); ++jj) {
    rr.append(J.jterm(jj).newGradientFG());
  }
  rr *= -1.0;

// Compute a = H (xb - xk)
  Dual_ dy;
  H.multiply(J.jb().getFirstGuess(), dy);
  dy *= -1.0;

// Compute sigma = (xb - xk)^T Binv (xb - xk)
  double sigma = dot_product(J.jb().getFirstGuess(), J.jb().getGradientFG());

// Solve the linear system
  double reduc = RPCG(vv, vvp, rr, HBHt, Rinv, I, I, ninner, gnreduc, dy, sigma);

  LOG(Info) << "RPCGMinimizer: reduction in residual norm = " << reduc;

// Recover solution in primal space
  CtrlInc_ dh(dx);
  Ht.multiply(vv, dh);
  dh.axpy(-vvp, J.jb().getGradientFG());
  J.jb().Bmult(dh, dx);    // BHtaug vvaug

  LOG(Info) << "RPCGMinimizer: Estimated Final Jb = " << 0.5 * dot_product(dh, dx);

// Save gradient Jb
  J.jb().updateGradient(dh);
  LOG(Info) << "RPCGMinimizer output" << dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_RPCGMINIMIZER_H_
