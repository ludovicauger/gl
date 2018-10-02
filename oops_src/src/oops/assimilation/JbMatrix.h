/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_ASSIMILATION_JBMATRIX_H_
#define OOPS_ASSIMILATION_JBMATRIX_H_

#include <boost/noncopyable.hpp>

#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVector.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/interface/ObsAuxIncrement.h"

#include "util/dot_product.h"
#include "util/formats.h"
#include "util/Logger.h"

namespace oops {

  /// The \f$ Jb \f$ matrix.
  /*!
   *  The solvers represent matrices as objects that implement a "multiply"
   *  method. This class defines objects that apply the \f$ Jb \f$ matrix for
   *  a general case where U' is not equal to U, where B = UU^t
   */

template<typename MODEL> class JbMatrix : private boost::noncopyable {
  typedef ControlIncrement<MODEL> CtrlInc_;
  typedef ControlVector<MODEL>    CtrlVec_;
  typedef CostFunction<MODEL>     CostFct_;
  typedef ObsAuxIncrement<MODEL>  ObsAuxIncrement_;
  typedef ObsAuxCtlVec<MODEL>     ObsAuxCtlVec_;

 public:
  explicit JbMatrix(const CostFct_ & j): j_(j), dx_(j.jb()) {}
  void multiply(const CtrlVec_ & v, CtrlVec_ & jbv) const {
    /*! JbMatrix = | I              |
     *             |   U'^T B^-1 U' |
     * where B = UU^T and U' does not have to be equal to U
     */
   
    // State part
    jbv.state() = v.state();

    // ObsAux part
    ObsAuxIncrement_ upv(dx_.obsVar()); upv.zero();
    ObsAuxIncrement_ invb_upv(dx_.obsVar()); invb_upv.zero();
    // U'v 
    j_.jb().jbObsBias().multiplySqrt(v.obsVar(), upv);
    // B^-1 U' v
    j_.jb().jbObsBias().inverseMultiply(upv, invb_upv);
    // U'^T B^-1 U' v
    j_.jb().jbObsBias().multiplySqrtTrans(invb_upv, jbv.obsVar());

    //Adjoint Test

    // U'^t U'v 
    double fwd = dot_product(upv, invb_upv);
    double bwd = dot_product(v.obsVar(), jbv.obsVar()); 
    Log::info() << "ObsBiasCov adjoint test: <u dv,     dx> =" << fwd << std::endl;
    Log::info() << "ObsBiasCov adjoint test: <  dv, u^t dx> =" << bwd << std::endl;
//  Log::info() << "ObsBiasCov normalized adjoint test: " << std::abs(fwd-bwd)/fwd << std::endl;
  }

  void updateGradientFG(const CtrlInc_ & dx, CtrlVec_ & grad) const {
    //// obsVar component: B^-1 dx
    //ObsAuxIncrement_ invb_dx(dx_.obsVar()); invb_dx.zero();
    //j_.jb().jbObsBias().inverseMultiply(dx.obsVar(), invb_dx);
    //// obsVar component: U'^T B^-1 dx
    //j_.jb().jbObsBias().multiplySqrtTrans(invb_dx, grad.obsVar());
    grad.obsVar().zero();
  }

  void test(const CtrlVec_ & dv) const {
    // randomize the increment
    ObsAuxIncrement_ dxvarbcin(dx_.obsVar()); dxvarbcin.zero();
    ObsAuxIncrement_ dxvarbcout(dx_.obsVar()); dxvarbcout.zero();
    j_.jb().jbObsBias().randomize(dxvarbcin);
    // multiply by B^-1
    j_.jb().jbObsBias().inverseMultiply(dxvarbcin, dxvarbcout);
    Log::info() << "DEBUG VARBC: B^{-1} dx_one: " << util::full_precision(dot_product(dxvarbcout, dxvarbcout)) << std::endl;
    // multiply by U
    ObsAuxCtlVec_ dvvarbc(dv.obsVar()); dvvarbc.zero();
    j_.jb().jbObsBias().multiplySqrtTrans(dxvarbcin, dvvarbc);
    Log::info() << "DEBUG VARBC: U^T dx_one: " << util::full_precision(dot_product(dvvarbc, dvvarbc)) << std::endl;
   
  }

 private:
  CostFct_ const & j_;
  const CtrlInc_ dx_;
};

}  // namespace oops

#endif  // OOPS_ASSIMILATION_JBMATRIX_H_
