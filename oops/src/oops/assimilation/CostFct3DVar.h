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

#include "logger/Logger.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/CostJb3D.h"
#include "oops/assimilation/CostJo.h"
#include "oops/assimilation/CostTermBase.h"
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
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostFunction<MODEL>        CostFct_;

 public:
  CostFct3DVar(const util::Config &, const ModelConfig_ &);
  ~CostFct3DVar() {}

  void runTLM(const CtrlInc_ &, PostProcessorTL<Increment_> &,
              PostProcessor<Increment_>) const;
  void runADJ(CtrlInc_ &, PostProcessorAD<Increment_> &,
              PostProcessor<Increment_>) const;
  void zeroAD(CtrlInc_ &) const;

 private:
  void runNL(const CtrlVar_ &, PostProcessor<State_>&) const;
  void addIncr(CtrlVar_ &, const CtrlInc_ &, PostProcessor<Increment_>&) const;

  CostJb3D<MODEL>     * newJb(const util::Config &, const Geometry_ &) const;
  CostJo<MODEL>       * newJo(const util::Config &) const;
  CostTermBase<MODEL> * newJc(const util::Config &, const Geometry_ &) const;

  util::Duration windowLength_;
  util::DateTime windowBegin_;
  util::DateTime windowEnd_;
  util::DateTime windowHalf_;
  util::Duration zero_;
};

// =============================================================================

template<typename MODEL>
CostFct3DVar<MODEL>::CostFct3DVar(const util::Config & config, const ModelConfig_ & model)
  : CostFunction<MODEL>::CostFunction(model),
    windowHalf_(), windowLength_(), zero_(0)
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
CostJb3D<MODEL> * CostFct3DVar<MODEL>::newJb(const util::Config & jbConf,
                                             const Geometry_ & resol) const {
  return new CostJb3D<MODEL>(jbConf, resol, zero_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJo<MODEL> * CostFct3DVar<MODEL>::newJo(const util::Config & joConf) const {
  return new CostJo<MODEL>(joConf, windowBegin_, windowEnd_, windowLength_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostTermBase<MODEL> * CostFct3DVar<MODEL>::newJc(const util::Config & jcConf,
                                                 const Geometry_ &) const {
  ASSERT(jcConf.empty());  // For now there is no Jc that can work with 3D-Var
  CostTermBase<MODEL> * pjc = 0;
  return pjc;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::runNL(const CtrlVar_ & xx,
                                PostProcessor<State_> & post) const {
  ASSERT(xx.state().checkStatesNumber(1));
  ASSERT(xx.state()[0].validTime() == windowHalf_);
  ModelState<MODEL> zz(xx.state()[0], CostFct_::getModel());
  zz.forecast(xx.modVar(), util::Duration(0), post);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::runTLM(const CtrlInc_ & dx,
                                 PostProcessorTL<Increment_> & cost,
                                 PostProcessor<Increment_> post) const {
  ModelIncrement<MODEL> dz(dx.state()[0], CostFct_::getTLM());
  ASSERT(dz.validTime() == windowHalf_);
  dz.forecastTL(dx.modVar(), util::Duration(0), post, cost);
  ASSERT(dz.validTime() == windowHalf_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::zeroAD(CtrlInc_ & dx) const {
  dx.state()[0].zero(windowHalf_);
  dx.modVar().zero();
  dx.obsVar().zero();
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct3DVar<MODEL>::runADJ(CtrlInc_ & dx,
                                 PostProcessorAD<Increment_> & cost,
                                 PostProcessor<Increment_> post) const {
  ModelIncrement<MODEL> dz(dx.state()[0], CostFct_::getTLM());
  ASSERT(dz.validTime() == windowHalf_);
  dz.forecastAD(dx.modVar(), util::Duration(0), post, cost);
  ASSERT(dz.validTime() == windowHalf_);
  dx.state()[0] = dz;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFct3DVar<MODEL>::addIncr(CtrlVar_ & xx, const CtrlInc_ & dx,
                                  PostProcessor<Increment_> &) const {
  ASSERT(xx.state().checkStatesNumber(1));
  ASSERT(xx.state()[0].validTime() == windowHalf_);
  ASSERT(dx.state()[0].validTime() == windowHalf_);
  xx.state()[0] += dx.state()[0];
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTFCT3DVAR_H_
