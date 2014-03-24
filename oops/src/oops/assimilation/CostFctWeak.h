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

#ifndef OOPS_ASSIMILATION_COSTFCTWEAK_H_
#define OOPS_ASSIMILATION_COSTFCTWEAK_H_

#include <boost/ptr_container/ptr_vector.hpp>
#include <map>

#include "logger/Logger.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/CostJbJq.h"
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
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"

namespace util {
  class Config;
}

namespace oops {

/// Weak Constraint 4D-Var Cost Function
/*!
 * General weak constraint constraint 4D-Var cost function.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class CostFctWeak : public CostFunction<MODEL> {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostFunction<MODEL>        CostFct_;

 public:
  CostFctWeak(const util::Config &, const ModelConfig_ &);
  ~CostFctWeak() {}

  void runTLM(CtrlInc_ &,
              PostProcessor<Increment_> &, PostProcessorTL<Increment_> &) const;
  void runADJ(CtrlInc_ &,
              PostProcessor<Increment_> &, PostProcessorAD<Increment_> &) const;

 private:
  void runNL(CtrlVar_ &, PostProcessor<State_> &) const;
  void addIncr(CtrlVar_ &, const CtrlInc_ &, PostProcessor<Increment_> &) const;

  CostJbJq<MODEL>     * newJb(const util::Config &, const Geometry &) const;
  CostJo<MODEL>       * newJo(const util::Config &) const;
  CostTermBase<MODEL> * newJc(const util::Config &, const Geometry &) const;

  util::Duration windowLength_;
  util::DateTime windowBegin_;
  util::DateTime windowEnd_;
  util::Duration windowSub_;
  int nsubwin_;
  bool tlforcing_;
};

// =============================================================================

template<typename MODEL>
CostFctWeak<MODEL>::CostFctWeak(const util::Config & config, const ModelConfig_ & model)
  : CostFunction<MODEL>::CostFunction(model),
    tlforcing_(false)
{
  windowLength_ = util::Duration(config.getData("window_length"));
  windowBegin_ = util::DateTime(config.getData("window_begin"));
  windowEnd_ = windowBegin_ + windowLength_;
  windowSub_ = util::Duration(config.getData("window_sub"));

  nsubwin_ = windowLength_.toSeconds() / windowSub_.toSeconds();
  ASSERT(windowLength_.toSeconds() == windowSub_.toSeconds()*nsubwin_);

  if (config.elementExists("tlforcing")) {
    if (config.getData("tlforcing") == "on") tlforcing_ = true;
  }

  this->setupTerms(config);
  LOG(Trace) << "CostFctWeak constructed";
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJbJq<MODEL> * CostFctWeak<MODEL>::newJb(const util::Config & jbConf,
                                            const Geometry & resol) const {
  return new CostJbJq<MODEL>(jbConf, resol, windowSub_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJo<MODEL> * CostFctWeak<MODEL>::newJo(const util::Config & joConf) const {
  return new CostJo<MODEL>(joConf, windowBegin_, windowEnd_, util::Duration(0), true);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostTermBase<MODEL> * CostFctWeak<MODEL>::newJc(const util::Config & jcConf,
                                                const Geometry & resol) const {
  const util::Config jcdfi(jcConf, "jcdfi");
  const util::DateTime vt(windowBegin_ + windowLength_/2);
  return new CostJcDFI<MODEL>(jcdfi, resol, vt, windowLength_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runNL(CtrlVar_ & xx,
                               PostProcessor<State_> & post) const {
  for (int jsub = 0; jsub < nsubwin_; ++jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);

    ModelState<MODEL> zz(xx[jsub], CostFct_::getModel());

    ASSERT(zz.validTime() == bgn);
    zz.forecast(xx.modVar(), windowSub_, post);
    ASSERT(zz.validTime() == end);

    xx[jsub] = zz;
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runTLM(CtrlInc_ & dx,
                                PostProcessor<Increment_> & post,
                                PostProcessorTL<Increment_> & cost) const {
  for (int jsub = 0; jsub < nsubwin_; ++jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);

    ASSERT(dx[jsub].validTime() == bgn);
    if (tlforcing_ && jsub > 0) dx[jsub] += dx[jsub-1];
    ModelIncrement<MODEL> dz(dx[jsub], CostFct_::getTLM(jsub));
    dz.forecastTL(dx.modVar(), windowSub_, post, cost);
    dx[jsub] = dz;
    ASSERT(dx[jsub].validTime() == end);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runADJ(CtrlInc_ & dx,
                                PostProcessor<Increment_> & post,
                                PostProcessorAD<Increment_> & cost) const {
  for (int jsub = nsubwin_-1; jsub >= 0; --jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);

    ASSERT(dx[jsub].validTime() == end);
    ModelIncrement<MODEL> dz(dx[jsub], CostFct_::getTLM(jsub));
    dz.forecastAD(dx.modVar(), windowSub_, post, cost);
    dx[jsub] = dz;
    if (tlforcing_ && jsub > 0) dx[jsub-1] += dx[jsub];
    ASSERT(dx[jsub].validTime() == bgn);
  }
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFctWeak<MODEL>::addIncr(CtrlVar_ & xx, const CtrlInc_ & dx,
                                 PostProcessor<Increment_> & post) const {
  if (tlforcing_) {
    Increment_ xi(dx[0]);
    for (int jsub = 0; jsub < nsubwin_; ++jsub) {
      if (jsub > 0) xi += dx[jsub];
      xx[jsub] += xi;
      if (jsub < nsubwin_-1) {
        ModelIncrement<MODEL> dz(xi, CostFct_::getTLM(jsub));
        dz.forecastTL(dx.modVar(), windowSub_, post);
        xi = dz;
      }
    }
  } else {
    dx.updateControlVariable(xx);
  }
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTFCTWEAK_H_
