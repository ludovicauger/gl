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

#ifndef OOPS_ASSIMILATION_COSTFCT3DVAR_H_
#define OOPS_ASSIMILATION_COSTFCT3DVAR_H_

#include <string>

#include "logger/Logger.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/CostJb.h"
#include "oops/assimilation/CostJo.h"
#include "oops/assimilation/CostTermBase.h"
#include "oops/base/Geometry.h"
#include "oops/base/ModelIncrement.h"
#include "oops/base/ModelState.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// 3D-Var Cost Function
/*!
 * This class is not really necessary since it is only a special
 * case of the more general 4D-Var cost function. It is provided
 * for readability.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class CostFct3DVar : public CostFunction<MODEL> {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostFunction<MODEL>        CostFct_;

 public:
  CostFct3DVar(const util::Config &, const ModelConfig_ &);
  ~CostFct3DVar() {}

  void runTLM(CtrlInc_ &,
              PostProcessor<Increment_>&, PostProcessorTL<Increment_>&) const;
  void runADJ(CtrlInc_ &,
              PostProcessor<Increment_>&, PostProcessorAD<Increment_>&) const;

 private:
  void runNL(CtrlVar_ &, PostProcessor<State_>&) const;
  void addIncr(CtrlVar_ &, const CtrlInc_ &, PostProcessor<Increment_>&) const;

  CostJb<MODEL>       * newJb(const util::Config &, const Geometry &) const;
  CostJo<MODEL>       * newJo(const util::Config &) const;
  CostTermBase<MODEL> * newJc(const util::Config &, const Geometry &) const;

  util::Duration windowLength_;
  util::DateTime windowBegin_;
  util::DateTime windowEnd_;
  util::DateTime windowHalf_;
};

// =============================================================================

template<typename MODEL>
CostFct3DVar<MODEL>::CostFct3DVar(const util::Config & config, const ModelConfig_ & model)
  : CostFunction<MODEL>::CostFunction(model), windowHalf_(), windowLength_()
{
  windowLength_ = util::Duration(config.getData("window_length"));
  windowBegin_ = util::DateTime(config.getData("window_begin"));
  windowEnd_ = windowBegin_ + windowLength_;
  windowHalf_ = windowBegin_ + windowLength_/2;
  this->setupTerms(config);
  LOG(Trace) << "CostFct3DVar constructed";
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJb<MODEL> * CostFct3DVar<MODEL>::newJb(const util::Config & jbConf,
                                           const Geometry & resol) const {
  return new CostJb<MODEL>(jbConf, resol, util::Duration(0));
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJo<MODEL> * CostFct3DVar<MODEL>::newJo(const util::Config & joConf) const {
  return new CostJo<MODEL>(joConf, windowBegin_, windowEnd_, windowLength_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostTermBase<MODEL> * CostFct3DVar<MODEL>::newJc(const util::Config & jcConf,
                                                 const Geometry &) const {
  ASSERT(jcConf.empty());  // For now there is no Jc that can work with 3D-Var
  CostTermBase<MODEL> * pjc = 0;
  return pjc;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::runNL(CtrlVar_ & xx,
                                PostProcessor<State_> & post) const {
  ASSERT(xx.nsubwin() == 1);
  ASSERT(xx[0].validTime() == windowHalf_);
  ModelState<MODEL> zz(xx[0], CostFct_::getModel());
  zz.forecast(xx.modVar(), util::Duration(0), post);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::runTLM(CtrlInc_ & dx,
                                 PostProcessor<Increment_> & post,
                                 PostProcessorTL<Increment_> & cost) const {
  ModelIncrement<MODEL> dz(dx[0], CostFct_::getTLM());
  ASSERT(dz.validTime() == windowHalf_);
  dz.forecastTL(dx.modVar(), util::Duration(0), post, cost);
  ASSERT(dz.validTime() == windowHalf_);
  dx[0] = dz;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::runADJ(CtrlInc_ & dx,
                                 PostProcessor<Increment_> & post,
                                 PostProcessorAD<Increment_> & cost) const {
  ModelIncrement<MODEL> dz(dx[0], CostFct_::getTLM());
  ASSERT(dz.validTime() == windowHalf_);
  dz.forecastAD(dx.modVar(), util::Duration(0), post, cost);
  ASSERT(dz.validTime() == windowHalf_);
  dx[0] = dz;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFct3DVar<MODEL>::addIncr(CtrlVar_ & xx, const CtrlInc_ & dx,
                                  PostProcessor<Increment_> &) const {
  ASSERT(xx.nsubwin() == 1);
  ASSERT(xx[0].validTime() == windowHalf_);
  ASSERT(dx[0].validTime() == windowHalf_);
  dx.updateControlVariable(xx);
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTFCT3DVAR_H_
