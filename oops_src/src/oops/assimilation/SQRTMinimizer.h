/*
 * (C) Copyright 2009-2016 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_ASSIMILATION_SQRTMINIMIZER_H_
#define OOPS_ASSIMILATION_SQRTMINIMIZER_H_

#include <string>
#include <vector>

#include <boost/scoped_ptr.hpp>

#include "eckit/config/Configuration.h"
#include "oops/assimilation/BMatrix.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVector.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/JbMatrix.h"
#include "oops/assimilation/UtHtRinvHUMatrix.h"
#include "oops/assimilation/Minimizer.h"

#include "util/dot_product.h"
#include "util/formats.h"
#include "util/Logger.h"

namespace oops {

/// SQRT Minimizers
/*!
 * SQRTMinimizer is the base class for all minimizers that use \f$ U\f$ to
 * precondition the variational minimisation problem and use the auxiliary
 * variable \f$ \hat{v}=U^{-1}x\f$
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class SQRTMinimizer : public Minimizer<MODEL> {
  typedef BMatrix<MODEL>          Bmat_;
  typedef CostFunction<MODEL>     CostFct_;
  typedef ControlIncrement<MODEL> CtrlInc_;
  typedef ControlVector<MODEL>    CtrlVec_;
  typedef JbMatrix<MODEL>         Jbmat_;
  typedef UtHtRinvHUMatrix<MODEL> UtHtRinvHU_;
  typedef Minimizer<MODEL>        Minimizer_;

 public:
  explicit SQRTMinimizer(const CostFct_ & J)
   : Minimizer_(J), J_(J), dxsum_(0), gradJb_(0), costJ0Jb_(0), costJ0JbVarBC_(0), iter_(0) {}
  ~SQRTMinimizer() {}
  virtual const std::string classname() const override =0;

 private:
  CtrlInc_ * doMinimize(const eckit::Configuration &) override;
  virtual double solve(CtrlVec_ &, CtrlVec_ &, 
                       const Jbmat_ &,
                       const UtHtRinvHU_ &, 
                       const double, const double, const double, 
                       const int, const double) =0;

  const CostFct_ & J_;
  boost::scoped_ptr<CtrlInc_> dxsum_;
  boost::scoped_ptr<CtrlVec_> gradJb_;
  std::vector<CtrlVec_> dvh_;
  double costJ0Jb_;
  double costJ0JbVarBC_;
  int iter_;
};

// =============================================================================

template<typename MODEL>
ControlIncrement<MODEL> * SQRTMinimizer<MODEL>::doMinimize(const eckit::Configuration & config) {
  iter_++;
  Log::info() << "DEBUG VARBC: iter = " << iter_ << std::endl;

  int ninner = config.getInt("ninner");
  double gnreduc = config.getDouble("gradient_norm_reduction");

  bool runOnlineAdjTest = false;
  if (config.has("onlineDiagnostics")) {
    const eckit::LocalConfiguration onlineDiag(config, "onlineDiagnostics");
    runOnlineAdjTest = onlineDiag.getBool("onlineAdjTest");
  }

  if (gradJb_ == 0) {
    gradJb_.reset(new CtrlVec_(J_.jb()));
    dxsum_.reset(new CtrlInc_(J_.jb()));
  } else {
    gradJb_.reset(new CtrlVec_(J_.jb(), *gradJb_));
    Log::info() << "DEBUG VARBC: <sum(dx_varbc),sum(dx_varbc)> before resetting: " << util::full_precision(dot_product(dxsum_->obsVar(),dxsum_->obsVar())) << std::endl;
    dxsum_.reset(new CtrlInc_(J_.jb().resolution(), *dxsum_));
    Log::info() << "DEBUG VARBC: <sum(dx_varbc),sum(dx_varbc)> after resetting: " << util::full_precision(dot_product(dxsum_->obsVar(),dxsum_->obsVar())) << std::endl;
  }

  Log::info() << std::endl;
  Log::info() << classname() << ": max iter = " << ninner 
              <<  ", requested norm reduction = " << gnreduc << std::endl;

// Define the matrices
  const Jbmat_      Jb(J_);
  const Bmat_       B(J_);
  const UtHtRinvHU_ UtHtRinvHU(J_, runOnlineAdjTest);

// Compute RHS (sum v_{i}) + U^T H^T R^{-1} d
  CtrlInc_ rhs(J_.jb());
  J_.computeGradientFG(rhs);
  Log::info() << "DEBUG VARBC: <rhs_varbc,rhs_varbc>: " << util::full_precision(dot_product(rhs.obsVar(),rhs.obsVar())) << std::endl;
  Log::info() << "DEBUG VARBC: <rhs_state,rhs_state>: " << util::full_precision(dot_product(rhs.state(),rhs.state())) << std::endl;
  CtrlVec_ utrhs(J_.jb());
  B.multiplySqrtTrans(rhs, utrhs);
  Log::info() << "DEBUG VARBC: <gradJb_varbc,gradJb_varbc> before updating: " << util::full_precision(dot_product(gradJb_->obsVar(),gradJb_->obsVar())) << std::endl;
  Log::info() << "Test ObsAuxCovariance" << std::endl;
  Jb.test(utrhs);
  Jb.updateGradientFG(*dxsum_, *gradJb_); 
  Log::info() << "DEBUG VARBC: <gradJb_varbc,gradJb_varbc> after updating: " << util::full_precision(dot_product(gradJb_->obsVar(),gradJb_->obsVar())) << std::endl;
  Log::info() << "DEBUG VARBC: <utrhs_varbc,utrhs_varbc> before adding gradJb_varbc: " << util::full_precision(dot_product(utrhs.obsVar(),utrhs.obsVar())) << std::endl;
  Log::info() << "DEBUG VARBC: <utrhs_state,utrhs_state> before adding gradJb_state: " << util::full_precision(dot_product(utrhs.state(),utrhs.state())) << std::endl;
  J_.jb().addGradientFG(utrhs, *gradJb_);
  Log::info() << "DEBUG VARBC: <utrhs_varbc,utrhs_varbc> after adding gradJb_varbc: " << util::full_precision(dot_product(utrhs.obsVar(),utrhs.obsVar())) << std::endl;
  Log::info() << "DEBUG VARBC: <utrhs_state,utrhs_state> after adding gradJb_state: " << util::full_precision(dot_product(utrhs.state(),utrhs.state())) << std::endl;
  utrhs *= -1.0;
  Log::info() << "DEBUG VARBC: <utrhs_varbc,utrhs_varbc> after multiplying by -1: " << util::full_precision(dot_product(utrhs.obsVar(),utrhs.obsVar())) << std::endl;

  Log::info() << classname() << " Ut rhs" << utrhs << std::endl;

// Define minimisation starting point
  // dv = U dx
  CtrlVec_ dv(J_.jb());

// Set J[0] = 0.5 (x_i - x_b)^T B^{-1} (x_i - x_b) + 0.5 d^T R^{-1} d
  const double costJ0Jb = costJ0Jb_;
  const double costJ0JbVarBC = costJ0JbVarBC_;
  const double costJ0JoJc = J_.getCostJoJc();

  Log::info() << "DEBUG VARBC: <dv_varbc,dv_varbc> before minimization: " << util::full_precision(dot_product(dv.obsVar(),dv.obsVar())) << std::endl;

// Solve the linear system
  double reduc = this->solve(dv, utrhs, Jb, UtHtRinvHU, costJ0Jb, costJ0JbVarBC, costJ0JoJc, ninner, gnreduc);

  Log::info() << "DEBUG VARBC: <dv_varbc,dv_varbc> after minimization: " << util::full_precision(dot_product(dv.obsVar(),dv.obsVar())) << std::endl;
// Calculate dx
  CtrlInc_ * dx = new CtrlInc_(J_.jb());
  B.multiplySqrt(dv, *dx);
  Log::info() << "DEBUG VARBC: <dx_varbc,dx_varbc> after minimization: " << util::full_precision(dot_product(dx->obsVar(),dx->obsVar())) << std::endl;
  *dxsum_ += *dx;

// Print
  Log::test() << classname() << ": reduction in residual norm = " << reduc << std::endl;
  Log::info() << classname() << " output increment:" << *dx << std::endl;

// Update gradient Jb
  *gradJb_ += dv;

// Calculate quadratic cost function
  CtrlVec_ jbdv(dv, false);
  Jb.multiply(dv, jbdv);
  dvh_.push_back(jbdv);

// Update Jb component of J[0]: 0.5 (x_i - x_b)^T B^-1 (x_i - x_b)
  costJ0Jb_ += 0.5 * dot_product(dv, jbdv);
  costJ0JbVarBC_ += 0.5 * dot_product(dv.obsVar(), jbdv.obsVar());
  for (unsigned int jouter = 1; jouter < dvh_.size(); ++jouter) {
    CtrlVec_ dvhtmp(J_.jb(), dvh_[jouter-1]);
    costJ0Jb_ += dot_product(dv, dvhtmp);
    costJ0JbVarBC_ += dot_product(dv.obsVar(), dvhtmp.obsVar());
  }
  Log::info() << "DEBUG VARBC: costJ0Jb      : " << util::full_precision(costJ0Jb_) << std::endl;
  Log::info() << "DEBUG VARBC: costJ0JbVarBC_: " << util::full_precision(costJ0JbVarBC_) << std::endl;

  if (iter_ == 2) {
    Log::info() << "DEBUG VARBC: second iteration - set dx.obsVar() to dx.obsVar()" << std::endl;
    //dx->obsVar() = dxsum_->obsVar();
    Log::info() << "DEBUG VARBC: <dxsum_varbc,dxsum_varbc>: " << util::full_precision(dot_product(dx->obsVar(),dx->obsVar())) << std::endl;
  } else {
    Log::info() << "DEBUG VARBC: first iteration - set dx.obsVar() to zero" << std::endl;
    dx->obsVar().zero();
    Log::info() << "DEBUG VARBC: <dx_varbc,dx_varbc> set to 0: " << util::full_precision(dot_product(dx->obsVar(),dx->obsVar())) << std::endl;
  }
  return dx;
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_SQRTMINIMIZ_H_
