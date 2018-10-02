/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_ASSIMILATION_SQRTPLANCZOSMINIMIZER_H_
#define OOPS_ASSIMILATION_SQRTPLANCZOSMINIMIZER_H_

#include <cmath>
#include <string>
#include <vector>

#include <boost/ptr_container/ptr_vector.hpp>

#include "util/Logger.h"
#include "oops/assimilation/ControlVector.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/JbMatrix.h"
#include "oops/assimilation/SQRTMinimizer.h"
#include "oops/assimilation/TriDiagSolve.h"
#include "oops/assimilation/UtHtRinvHUMatrix.h"
#include "util/dot_product.h"
#include "util/formats.h"

namespace oops {

/// SQRTPLanczos Minimizer
/*!
 * \brief Square root formulation Preconditioned Lanczos solver.
 *
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class SQRTPLanczosMinimizer : public SQRTMinimizer<MODEL> {
  typedef CostFunction<MODEL>     CostFct_;
  typedef ControlVector<MODEL>    CtrlVec_;
  typedef JbMatrix<MODEL>         Jbmat_;
  typedef UtHtRinvHUMatrix<MODEL> UtHtRinvHU_;

 public:
  const std::string classname() const override {return "SQRTPLanczosMinimizer";}
  SQRTPLanczosMinimizer(const eckit::Configuration &, const CostFct_ &);
  ~SQRTPLanczosMinimizer() {}

 private:
  double solve(CtrlVec_ &, CtrlVec_ &, const Jbmat_ &, const UtHtRinvHU_ &,
               const double, const double, const double, const int, const double) override;

  boost::ptr_vector<CtrlVec_> vvecs_;
  boost::ptr_vector<CtrlVec_> zvecs_;
  std::vector<double> alphas_;
  std::vector<double> betas_;
};

// =============================================================================

template<typename MODEL>
SQRTPLanczosMinimizer<MODEL>::SQRTPLanczosMinimizer(const eckit::Configuration & conf,
                                                    const CostFct_ & J)
  : SQRTMinimizer<MODEL>(J), 
    vvecs_(), zvecs_(), alphas_(), betas_() {}

// -----------------------------------------------------------------------------

template<typename MODEL>
double SQRTPLanczosMinimizer<MODEL>::solve(CtrlVec_ & dv, CtrlVec_ & rr,
                                           const Jbmat_ & Jb, const UtHtRinvHU_ & UtHtRinvHU,
                                           const double costJ0Jb, const double costJ0JbVarBC,
                                           const double costJ0JoJc,
                                           const int maxiter, const double tolerance) {
  // dv   control vector
  // rr   (sum dv_i^{b} +) U^T G^T H^{-1} d

  CtrlVec_ zz(dv);
  CtrlVec_ jbzz(dv);
  CtrlVec_ pr(dv);
  CtrlVec_ vv(rr);

  std::vector<double> ss;
  std::vector<double> dd;

  // J0
  const double costJ0 = costJ0Jb + costJ0JoJc;

  // Reset
  vvecs_.clear();
  zvecs_.clear();
  alphas_.clear();
  betas_.clear();

  //lmp_.update(vvecs_, zvecs_, alphas_, betas_);

  // z_{0} = LMP r_{0} - TO BE IMPLEMENTED..IN THE MEANWHILE..
  //lmp_.multiply(vv, zz);
  zz = vv;

  // beta_{0} = sqrt( z_{0}^T r_{0} )
  double beta = sqrt(dot_product(zz, vv));
  const double beta0 = beta;

  // v_{1} = r_{0} / beta_{0}
  vv *= 1/beta;
  // z_{1} = LMP r_{0} / beta_{0}
  zz *= 1/beta;

  // zvecs[0] = z_{1} ---> for re-orthogonalization
  zvecs_.push_back(new CtrlVec_(zz));
  // vvecs[0] = v_{1} ---> for re-orthogonalization
  vvecs_.push_back(new CtrlVec_(vv));

  double normReduction = 1.0;

  Log::info() << std::endl;
  for (int jiter = 0; jiter < maxiter; ++jiter) {
    Log::info() << "SQRTPLanczos Starting Iteration " << jiter+1 << std::endl;

    // v_{i+1} = ( z_{i} + U^T H^T R^{-1} H U z_{i} ) - beta * v_{i-1}
    UtHtRinvHU.multiply(zz, vv);
    Jb.multiply(zz, jbzz);
    vv += jbzz;
    if (jiter > 0) vv.axpy(-beta, vvecs_[jiter-1]);

    // alpha_{i} = v_{i+1}^T z_{i}
    double alpha = dot_product(zz, vv);

    // v_{i+1} = v_{i+1} - alpha_{i} v_{i}
    vv.axpy(-alpha, vvecs_[jiter]);  // vv = vv - alpha * v_j

    // Re-orthogonalization
    for (int jj = 0; jj < jiter; ++jj) {
      double proj = dot_product(vv, zvecs_[jj]);
      vv.axpy(-proj, vvecs_[jj]);
    }

    // z_{i+1} = LMP v_{i+1}
    //lmp_.multiply(vv, zz);
    zz = vv;

    // beta_{i+1} = sqrt( zz_{i+1}^t, vv_{i+1} )
    beta = sqrt(dot_product(zz, vv));

    // v_{i+1} = v_{i+1} / beta_{i+1}
    vv *= 1/beta;
    // z_{i+1} = z_{i+1} / beta_{i+1}
    zz *= 1/beta;

    // zvecs[i+1] = z_{i+1}
    zvecs_.push_back(new CtrlVec_(zz));
    // vvecs[i+1] = v_{i+1}
    vvecs_.push_back(new CtrlVec_(vv));

    alphas_.push_back(alpha);

    if (jiter == 0) {
      ss.push_back(beta0/alpha);
      dd.push_back(beta0);
    } else {
      // Solve the tridiagonal system T_{i} s_{i} = beta0 * e_1
      dd.push_back(beta0*dot_product(zvecs_[0], vv));
      TriDiagSolve(alphas_, betas_, dd, ss);
    }

    betas_.push_back(beta);

    // Compute the quadratic cost function
    // J[du_{i}] = J[0] - 0.5 s_{i}^T Z_{i}^T r_{0}
    // Jb[du_{i}] = 0.5 s_{i}^T V_{i}^T Z_{i} s_{i}
    double costJ = costJ0;
    double costJb = costJ0Jb;
    double costJbVarBC = costJ0JbVarBC;
    for (int jj = 0; jj < jiter+1; ++jj) {
      costJ -= 0.5 * ss[jj] * dot_product(zvecs_[jj], rr);
      costJb += 0.5 * ss[jj] * dot_product(vvecs_[jj], zvecs_[jj]) * ss[jj];
      costJbVarBC += 0.5 * ss[jj] * dot_product(vvecs_[jj].obsVar(), zvecs_[jj].obsVar()) * ss[jj];
    }
    double costJoJc = costJ - costJb;

    // Gradient norm in precond metric --> sqrt(r'z) --> beta * s_{i}
    double rznorm = beta*std::abs(ss[jiter]);
    normReduction = rznorm/beta0;

    Log::info() << "SQRTPLanczos end of iteration " << jiter+1 << std::endl
                << "  Norm reduction ("               << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(normReduction) << std::endl
                << "  Quadratic cost function: J   (" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJ)         << std::endl
                << "  Quadratic cost function: Jb  (" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJb)        << std::endl
                << "  Quadratic cost function: JbVarBC  (" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJbVarBC)   << std::endl
                << "  Quadratic cost function: JoJc(" << std::setw(2) << jiter+1 << ") = "
                  << util::full_precision(costJoJc)      << std::endl << std::endl;

    if (normReduction < tolerance) {
      Log::info() << "SQRTPLanczos: Achieved required reduction in residual norm." << std::endl;
      break;
    }
  }

  // Calculate the solution
  for (unsigned int jj = 0; jj < ss.size(); ++jj) {
    dv.axpy(ss[jj], zvecs_[jj]);
  }

  return normReduction;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_SQRTPLANCZOSMINIMIZER_H_
