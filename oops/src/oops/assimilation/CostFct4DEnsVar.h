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

#ifndef OOPS_ASSIMILATION_COSTFCT4DENSVAR_H_
#define OOPS_ASSIMILATION_COSTFCT4DENSVAR_H_

#include <boost/ptr_container/ptr_vector.hpp>
#include <map>

#include "logger/Logger.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/CostJb4D.h"
#include "oops/assimilation/CostJcDFI.h"
#include "oops/assimilation/CostJo.h"
#include "oops/assimilation/CostTermBase.h"
#include "oops/base/Geometry.h"
#include "oops/base/ModelIncrement.h"
#include "oops/base/ModelState.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "oops/base/StateInfo.h"
#include "oops/base/TrajSaver.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace util {
  class Config;
}

namespace oops {

/// 4D-Ens-Var Cost Function
/*!
 *  Although so far only used for 4D-Ens-Var this cost function can
 *  be interpreted more generally as a four dimensional 3D-Var in the
 *  sense that the control variable is 4D (like weak-constraint 4D-Var)
 *  but the observation operator is 3D (does not involve the forecast
 *  model).
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class CostFct4DEnsVar : public CostFunction<MODEL> {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostFunction<MODEL>        CostFct_;

 public:
  CostFct4DEnsVar(const util::Config &, const ModelConfig_ &);
  ~CostFct4DEnsVar() {}

  void runTLM(CtrlInc_ &,
              PostProcessor<Increment_>&, PostProcessorTL<Increment_>&) const;
  void runADJ(CtrlInc_ &,
              PostProcessor<Increment_>&, PostProcessorAD<Increment_>&) const;

 private:
  void runNL(CtrlVar_ &, PostProcessor<State_>&) const;
  void addIncr(CtrlVar_ &, const CtrlInc_ &, PostProcessor<Increment_>&) const;

  CostJb4D<MODEL>     * newJb(const util::Config &, const Geometry &) const;
  CostJo<MODEL>       * newJo(const util::Config &) const;
  CostTermBase<MODEL> * newJc(const util::Config &, const Geometry &) const;

  util::Duration windowLength_;
  util::DateTime windowBegin_;
  util::DateTime windowEnd_;
  util::Duration windowSub_;
  int ncontrol_;
};

// =============================================================================

template<typename MODEL>
CostFct4DEnsVar<MODEL>::CostFct4DEnsVar(const util::Config & config,
                                        const ModelConfig_ & model)
  : CostFunction<MODEL>::CostFunction(model)
{
  windowLength_ = util::Duration(config.getData("window_length"));
  windowBegin_ = util::DateTime(config.getData("window_begin"));
  windowEnd_ = windowBegin_ + windowLength_;
  windowSub_ = util::Duration(config.getData("window_sub"));

  ncontrol_ = windowLength_.toSeconds() / windowSub_.toSeconds();
  ASSERT(windowLength_.toSeconds() == windowSub_.toSeconds()*ncontrol_);

  this->setupTerms(config);
  LOG(Trace) << "CostFct4DEnsVar constructed";
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJb4D<MODEL> * CostFct4DEnsVar<MODEL>::newJb(const util::Config & jbConf,
                                                const Geometry & resol) const {
  return new CostJb4D<MODEL>(jbConf, resol, util::Duration(0));
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJo<MODEL> * CostFct4DEnsVar<MODEL>::newJo(const util::Config & joConf) const {
  return new CostJo<MODEL>(joConf, windowBegin_, windowEnd_, windowSub_, true);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostTermBase<MODEL> * CostFct4DEnsVar<MODEL>::newJc(const util::Config & jcConf,
                                                    const Geometry & resol) const {
  const util::Config jcdfi(jcConf, "jcdfi");
  const util::DateTime vt(windowBegin_ + windowLength_/2);
  return new CostJcDFI<MODEL>(jcdfi, resol, vt, windowLength_, windowSub_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct4DEnsVar<MODEL>::runNL(CtrlVar_ & xx,
                                   PostProcessor<State_> & post) const {
  for (int jsub = 0; jsub <= ncontrol_; ++jsub) {
    util::DateTime now(windowBegin_ + jsub*windowSub_);

    ModelState<MODEL> zz(xx[jsub], CostFct_::getModel());
    ASSERT(zz.validTime() == now);
    zz.forecast(xx.modVar(), util::Duration(0), post);
    ASSERT(zz.validTime() == now);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct4DEnsVar<MODEL>::runTLM(CtrlInc_ & dx,
                                    PostProcessor<Increment_> & post,
                                    PostProcessorTL<Increment_> & cost) const {
  for (int jsub = 0; jsub <= ncontrol_; ++jsub) {
    util::DateTime now(windowBegin_ + jsub*windowSub_);

    ASSERT(dx[jsub].validTime() == now);
    ModelIncrement<MODEL> dz(dx[jsub], CostFct_::getTLM(jsub));
    dz.forecastTL(dx.modVar(), util::Duration(0), post, cost);
    dx[jsub] = dz;
    ASSERT(dx[jsub].validTime() == now);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFct4DEnsVar<MODEL>::runADJ(CtrlInc_ & dx,
                                    PostProcessor<Increment_> & post,
                                    PostProcessorAD<Increment_> & cost) const {
  for (int jsub = ncontrol_; jsub >= 0; --jsub) {
    util::DateTime now(windowBegin_ + jsub*windowSub_);

    ASSERT(dx[jsub].validTime() == now);
    ModelIncrement<MODEL> dz(dx[jsub], CostFct_::getTLM(jsub));
    dz.forecastAD(dx.modVar(), util::Duration(0), post, cost);
    dx[jsub] = dz;
    ASSERT(dx[jsub].validTime() == now);
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFct4DEnsVar<MODEL>::addIncr(CtrlVar_ & xx, const CtrlInc_ & dx,
                                     PostProcessor<Increment_> &) const {
  dx.updateControlVariable(xx);
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTFCT4DENSVAR_H_
