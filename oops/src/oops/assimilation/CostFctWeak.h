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

#include <map>

#include "logger/Logger.h"
#include "oops/assimilation/CostFunction.h"
#include "oops/assimilation/CostJbJq.h"
#include "oops/assimilation/CostJcDFI.h"
#include "oops/assimilation/CostJo.h"
#include "oops/assimilation/CostTermBase.h"
#include "oops/base/ModelIncrement.h"
#include "oops/base/ModelState.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "oops/base/StateInfo.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/asser1.h"

namespace oops {

/// Weak Constraint 4D-Var Cost Function
/*!
 * General weak constraint constraint 4D-Var cost function.
 */

// -----------------------------------------------------------------------------

template<typename MODEL> class CostFctWeak : public CostFunction<MODEL> {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostFunction<MODEL>        CostFct_;

 public:
  CostFctWeak(const util::Config &, const ModelConfig_ &);
  ~CostFctWeak() {}

  void runTLM(const CtrlInc_ &, PostProcessorTL<Increment_> &,
              PostProcessor<Increment_>) const;
  void runADJ(CtrlInc_ &, PostProcessorAD<Increment_> &,
              PostProcessor<Increment_>) const;
  void zeroAD(CtrlInc_ &) const;

  void runTLM(CtrlInc_ &, const bool idmodel = false) const;
  void runADJ(CtrlInc_ &, const bool idmodel = false) const;

 private:
  void runNL(const CtrlVar_ &, PostProcessor<State_> &) const;
  void addIncr(CtrlVar_ &, const CtrlInc_ &, PostProcessor<Increment_> &) const;

  CostJbJq<MODEL>     * newJb(const util::Config &, const Geometry_ &) const;
  CostJo<MODEL>       * newJo(const util::Config &) const;
  CostTermBase<MODEL> * newJc(const util::Config &, const Geometry_ &) const;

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
                                            const Geometry_ & resol) const {
  return new CostJbJq<MODEL>(jbConf, resol, windowSub_, tlforcing_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostJo<MODEL> * CostFctWeak<MODEL>::newJo(const util::Config & joConf) const {
  return new CostJo<MODEL>(joConf, windowBegin_, windowEnd_, util::Duration(0), true);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostTermBase<MODEL> * CostFctWeak<MODEL>::newJc(const util::Config & jcConf,
                                                const Geometry_ & resol) const {
  const util::Config jcdfi(jcConf, "jcdfi");
  const util::DateTime vt(windowBegin_ + windowLength_/2);
  return new CostJcDFI<MODEL>(jcdfi, resol, vt, windowLength_);
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runNL(const CtrlVar_ & xx,
                               PostProcessor<State_> & post) const {
  for (int jsub = 0; jsub < nsubwin_; ++jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);

    ModelState<MODEL> zz(xx.state()[jsub], CostFct_::getModel());

    ASSERT(zz.validTime() == bgn);
    zz.forecast(xx.modVar(), windowSub_, post);
    ASSERT(zz.validTime() == end);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runTLM(const CtrlInc_ & dx,
                                PostProcessorTL<Increment_> & cost,
                                PostProcessor<Increment_> post) const {
  Increment_ dw(dx.state()[0], false);
  for (int jsub = dx.state().first(); jsub <= dx.state().last(); ++jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);

    ASSERT(dx.state()[jsub].validTime() == bgn);
    ModelIncrement<MODEL> dz(dx.state()[jsub], CostFct_::getTLM(jsub));
    if (tlforcing_ && jsub > 0) dz += dw;
    dz.forecastTL(dx.modVar(), windowSub_, post, cost);
    dw = dz;
    ASSERT(dz.validTime() == end);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runTLM(CtrlInc_ & dx, const bool idmodel) const {
  PostProcessor<Increment_> post;
  PostProcessorTL<Increment_> cost;
  ASSERT(!tlforcing_);

  for (int jsub = dx.state().first(); jsub <= dx.state().last(); ++jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);
    ASSERT(dx.state()[jsub].validTime() == bgn);

    if (idmodel) {
      dx.state()[jsub].timeUpdate(windowSub_);
    } else {
      ModelIncrement<MODEL> dz(dx.state()[jsub], CostFct_::getTLM(jsub));
      dz.forecastTL(dx.modVar(), windowSub_, post, cost);
      dx.state()[jsub] = dz;
    }

    ASSERT(dx.state()[jsub].validTime() == end);
  }

  dx.state().shift_forward();
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::zeroAD(CtrlInc_ & dx) const {
  util::DateTime end(windowBegin_);
  for (int jsub = dx.state().first(); jsub <= dx.state().last(); ++jsub) {
    util::DateTime end(windowBegin_ + (jsub+1)*windowSub_);
    dx.state()[jsub].zero(end);
  }
  dx.modVar().zero();
  dx.obsVar().zero();
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runADJ(CtrlInc_ & dx,
                                PostProcessorAD<Increment_> & cost,
                                PostProcessor<Increment_> post) const {
  for (int jsub = dx.state().last(); jsub >= dx.state().first(); --jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);

    ASSERT(dx.state()[jsub].validTime() == end);
    ModelIncrement<MODEL> dz(dx.state()[jsub], CostFct_::getTLM(jsub));
    dz.forecastAD(dx.modVar(), windowSub_, post, cost);
    dx.state()[jsub] = dz;
    if (tlforcing_ && jsub > 0) dx.state()[jsub-1] += dx.state()[jsub];
    ASSERT(dx.state()[jsub].validTime() == bgn);
  }
}

// -----------------------------------------------------------------------------

template <typename MODEL>
void CostFctWeak<MODEL>::runADJ(CtrlInc_ & dx, const bool idmodel) const {
  PostProcessor<Increment_> post;
  PostProcessorAD<Increment_> cost;
  ASSERT(!tlforcing_);

  dx.state().shift_backward();

  for (int jsub = dx.state().last(); jsub >= dx.state().first(); --jsub) {
    util::DateTime bgn(windowBegin_ + jsub*windowSub_);
    util::DateTime end(bgn + windowSub_);
    ASSERT(dx.state()[jsub].validTime() == end);

    if (idmodel) {
      dx.state()[jsub].timeUpdate(-windowSub_);
    } else {
      ModelIncrement<MODEL> dz(dx.state()[jsub], CostFct_::getTLM(jsub));
      dz.forecastAD(dx.modVar(), windowSub_, post, cost);
      dx.state()[jsub] = dz;
    }

    ASSERT(dx.state()[jsub].validTime() == bgn);
  }
}

// -----------------------------------------------------------------------------


template<typename MODEL>
void CostFctWeak<MODEL>::addIncr(CtrlVar_ & xx, const CtrlInc_ & dx,
                                 PostProcessor<Increment_> & post) const {
  if (tlforcing_) {
    Increment_ xi(dx.state()[0]);
    for (unsigned jsub = 0; jsub < nsubwin_; ++jsub) {
      if (jsub > 0) xi += dx.state()[jsub];
      xx.state()[jsub] += xi;
      if (jsub < nsubwin_-1) {
        ModelIncrement<MODEL> dz(xi, CostFct_::getTLM(jsub));
        dz.forecastTL(dx.modVar(), windowSub_, post);
        xi = dz;
      }
    }
  } else {
    for (unsigned jsub = 0; jsub < nsubwin_; ++jsub) {
      xx.state()[jsub] += dx.state()[jsub];
    }
  }
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTFCTWEAK_H_
