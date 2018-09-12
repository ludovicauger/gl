/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_ASSIMILATION_SQRTPCGMINIMIZER_H_
#define OOPS_ASSIMILATION_SQRTPCGMINIMIZER_H_

#include <cmath>
#include <string>
#include <vector>

#include "eckit/config/Configuration.h"
#include "util/Logger.h"
#include "oops/assimilation/ControlVector.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/JbMatrix.h"
#include "oops/assimilation/SQRTMinimizer.h"
#include "oops/assimilation/UtHtRinvHUMatrix.h"
#include "util/dot_product.h"
#include "util/formats.h"

namespace oops {

/// SQRTPCG Minimizer
/*!
 * \brief Preconditioned Conjugate Gradients solver.
 *
 * Description to be provided..
 *
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class SQRTPCGMinimizer : public SQRTMinimizer<MODEL> {
  typedef BMatrix<MODEL>          Bmat_;
  typedef CostFunction<MODEL>     CostFct_;
  typedef ControlVector<MODEL>    CtrlVec_;
  typedef JbMatrix<MODEL>         Jbmat_;
  typedef UtHtRinvHUMatrix<MODEL> UtHtRinvHU_;

 public:
  const std::string classname() const override {return "SQRTPCGMinimizer";}
  SQRTPCGMinimizer(const eckit::Configuration &, const CostFct_ &);
  ~SQRTPCGMinimizer() {}

 private:
  double solve(CtrlVec_ &, CtrlVec_ &, const Jbmat_ &, const UtHtRinvHU_ &,
               const double, const double, const double, const int, const double) override;

};

// =============================================================================

template<typename MODEL>
SQRTPCGMinimizer<MODEL>::SQRTPCGMinimizer(const eckit::Configuration & conf, const CostFct_ & J)
  : SQRTMinimizer<MODEL>(J)
{}

// -----------------------------------------------------------------------------

template<typename MODEL>
double SQRTPCGMinimizer<MODEL>::solve(CtrlVec_ & dv, CtrlVec_ & rr,
                                   const Jbmat_ & Jb, const UtHtRinvHU_ & UtHtRinvHU,
                                   const double costJ0Jb, const double costJ0JbVarBC,
                                   const double costJ0JoJc,
                                   const int maxiter, const double tolerance) {
  // dv   control vector
  // rr   (sum dv_i^{b} +) U^T G^T R^{-1} d

  CtrlVec_ qq(dv);
  CtrlVec_ hh(dv);
  CtrlVec_ jbhh(dv);
  CtrlVec_ jbdv(dv);
  CtrlVec_ zz(dv);
  CtrlVec_ r0(dv);
  CtrlVec_ ww(dv);

  // vectors for re-orthogonalization
  std::vector<CtrlVec_> vvecs;
  std::vector<CtrlVec_> zvecs;
  std::vector<double> scals;

  // J0
  const double costJ0 = costJ0Jb + costJ0JoJc;

  // r_{0}
  r0 = rr;

  // r_{0}^T r_{0}
  Log::info() << "normr0 " << dot_product(rr, rr) << std::endl;

  // z_{0} = LMP r_{0} - TO BE IMPLEMENTED..IN THE MEANWHILE..
  zz = rr;
  // h_{0} = LMP r_{0}
  hh = zz;

  // r_{0}^T z_{0}
  double dotRr0  = dot_product(rr, zz);
  double dotRr0VarBC  = dot_product(rr.obsVar(), zz.obsVar());
  double normReduction = 1.0;
  double normReductionVarBC = 1.0;
  double rdots = dotRr0;
  double rdotsVarBC = dotRr0VarBC;
  double rdots_old = 0.0;

  vvecs.push_back(rr);
  zvecs.push_back(zz);
  scals.push_back(1.0/dotRr0);

  Log::info() << std::endl;
  for (int jiter = 0; jiter < maxiter; ++jiter) {
    Log::info() << " SQRTPCG Starting Iteration " << jiter+1 << std::endl;

    if (jiter > 0) {
      // beta_{i} = r_{i+1}^T z_{i+1} / r_{i}^T z_{i}
      double beta = rdots/rdots_old;

      // h_{i+1} = LMP r_{i+1} + beta*h_{i}
      hh *= beta;
      hh += zz;
    }

    // q_{i} = h_{i} + U^T H^T R^{-1} H U h_{i}
    UtHtRinvHU.multiply(hh, qq);
    Jb.multiply(hh, jbhh);
    qq += jbhh;

    // alpha_{i} = r_{i}^T z_{i} / q_{i}^T h_{i}
    double rho = dot_product(hh, qq);
    double alpha = rdots/rho;

    // dv_{i+1} = dv_{i} + alpha * h_{i}
    dv.axpy(alpha, hh);

    // jbdv_{i+1} = jbdv_{i} + alpha * jbh_{i}
    jbdv.axpy(alpha, jbhh);
    
    // r_{i+1} = r_{i} - alpha * q_{i}
    rr.axpy(-alpha, qq);

    // Compute the quadratic cost function
    // J[dv_{i}] = J[0] - 0.5 dv_{i}^T r_{0}
    double costJ = costJ0 - 0.5 * dot_product(dv, r0);
    // Jb[dv_{i}] = 0.5 dv_{i}^T Jb.dv_{i}
    double costJb = costJ0Jb + 0.5 * dot_product(dv, jbdv);
    double costJbVarBC = costJ0JbVarBC + 0.5 * dot_product(dv.obsVar(), jbdv.obsVar());
    // Jo[dv_{i}] + Jc[dv_{i}] = J[dv_{i}] - Jb[dv_{i}]
    double costJoJc = costJ - costJb;

    // Re-orthogonalization
    for (int jj = 0; jj < jiter; ++jj) {
      double proj = scals[jj] * dot_product(rr, zvecs[jj]);
      rr.axpy(-proj, vvecs[jj]);
    }

    // z_{i+1} = LMP r_{i+1} TO BE IMPLEMENTED..IN THE MEANWHILE..
    zz = rr; 

    // r_{i}^T z_{i}
    rdots_old = rdots;
    // r_{i+1}^T z_{i+1}
    rdots = dot_product(rr, zz);
    rdotsVarBC = dot_product(rr.obsVar(), zz.obsVar());

    Log::info() << "rdots " << rdots << "      iteration    " << jiter << std::endl;

    // r_{i+1}^T z_{i+1} / r_{0}^T z_{0}
    normReduction = sqrt(rdots/dotRr0);
    // normReductionVarBC = sqrt(rdotsVarBC/dotRr0VarBC);

    Log::info() << "SQRTPCG end of iteration " << jiter+1 << std::endl
                << "  Norm reduction ("               << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(normReduction) << std::endl 
      //        << "  Norm reduction VarBC("               << std::setw(2) << jiter+1 << ") = "
      //          << util::full_precision(normReductionVarBC) << std::endl 
                << "  Quadratic cost function: J   (" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJ)         << std::endl
                << "  Quadratic cost function: Jb  (" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJb)        << std::endl
                << "  Quadratic cost function: JbVarBC  (" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJbVarBC)   << std::endl
                << "  Quadratic cost function: JoJc(" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJoJc)      << std::endl << std::endl;

    if (normReduction < tolerance) {
      Log::info() << "SQRTPCG: Achieved required reduction in residual norm." << std::endl;
      break;
    }

    vvecs.push_back(rr);
    zvecs.push_back(zz);
    scals.push_back(1.0/rdots);
  }

  return normReduction;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_SQRTPCGMINIMIZER_H_
