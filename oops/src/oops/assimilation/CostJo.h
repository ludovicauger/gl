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

#ifndef OOPS_ASSIMILATION_COSTJO_H_
#define OOPS_ASSIMILATION_COSTJO_H_

#include <string>
#include <boost/noncopyable.hpp>
#include <boost/pointer_cast.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/base/Departures.h"
#include "oops/base/ObsErrorCovariance.h"
#include "oops/base/Observations.h"
#include "oops/base/Observer.h"
#include "oops/base/ObserverTL.h"
#include "oops/base/ObserverAD.h"
#include "oops/base/PostBase.h"
#include "oops/base/PostBaseTL.h"
#include "oops/base/PostBaseAD.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Jo Cost Function
/*!
 * The CostJo class encapsulates the Jo term of the cost function.
 * The Observer to be called during the model integration is managed
 * inside the CostJo class.
 */

template<typename MODEL> class CostJo : public CostTermBase<MODEL>,
                                        private boost::noncopyable {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ObsAuxIncrement       ObsAuxIncr_;
  typedef typename MODEL::State                 State_;
  typedef typename MODEL::ObsOperatorLinearizationTrajectory  ObsOpTraj_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef Departures<MODEL>          Departures_;
  typedef Observations<MODEL>        Observations_;

 public:
  /// Construct \f$ J_o\f$ from \f$ R\f$ and \f$ y_{obs}\f$.
  CostJo(const util::Config &, const util::DateTime &, const util::DateTime &,
         const util::Duration &, const bool subwindows = false);

  /// Destructor
  virtual ~CostJo() {}

  /// Initialize \f$ J_o\f$ before starting the integration of the model.
  boost::shared_ptr<PostBase<State_> > initialize(const CtrlVar_ &) const;
  boost::shared_ptr<PostBase<State_> > initializeTraj(const CtrlVar_ &,
                                                      const Geometry_ &,
                                                      const util::Config &);
  /// Finalize \f$ J_o\f$ after the integration of the model.
  double finalize(const util::Config &) const;
  double finalizeTraj(const util::Config &);

  /// Initialize \f$ J_o\f$ before starting the TL run.
  boost::shared_ptr<PostBaseTL<Increment_> > setupTL(const CtrlInc_ &) const;

  /// Initialize \f$ J_o\f$ before starting the AD run.
  boost::shared_ptr<PostBaseAD<Increment_> > setupAD(
           boost::shared_ptr<const GeneralizedDepartures>, CtrlInc_ &) const;

  /// Multiply by \f$ R\f$ and \f$ R^{-1}\f$.
  Departures_ * multiplyCovar(const GeneralizedDepartures &) const;
  Departures_ * multiplyCoInv(const GeneralizedDepartures &) const;

  /// Provide new departure.
  Departures_ * newDualVector() const;

  /// Return gradient at first guess ie \f$ R^{-1} {\cal H}(x^t ) - y\f$.
  Departures_ * newGradientFG() const {return new Departures_(*gradFG_);}

  /// Reset obs operator trajectory.
  void resetLinearization();

 private:
  const Observations_ yobs_;
  ObsErrorCovariance<MODEL> R_;

  /// Gradient at first guess : \f$ R^{-1} (H(x_{fg})-y_{obs}) \f$.
  boost::scoped_ptr<Departures_> gradFG_;

  /// Trajectory for observation operators.
  const bool subwindows_;
  bool ltraj_;
  boost::scoped_ptr<ObsOpTraj_> traj_;

  /// Observer passed by \f$ J_o\f$ to the model during integration.
  mutable boost::shared_ptr<Observer<MODEL, State_> > pobs_;

  /// Time slot.
  const util::Duration tslot_;
};

// =============================================================================

template<typename MODEL>
CostJo<MODEL>::CostJo(const util::Config & joConf,
                      const util::DateTime & winbgn, const util::DateTime & winend,
                      const util::Duration & ts, const bool subwindows)
  : yobs_(util::Config(joConf, "Observation"), winbgn, winend),
    R_(yobs_, util::Config(joConf, "Covariance")),
    gradFG_(), subwindows_(subwindows),
    ltraj_(false), traj_(0), tslot_(ts)
{
  LOG(Debug) << "CostJo:setup tslot_ = " << tslot_;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
boost::shared_ptr<PostBase<typename MODEL::State> >
CostJo<MODEL>::initialize(const CtrlVar_ & xx) const {
  ASSERT(ltraj_ == false);
  pobs_.reset(new Observer<MODEL, State_>(yobs_, xx.obsVar(),
                                          tslot_, ltraj_, subwindows_));
  return pobs_;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostJo<MODEL>::finalize(const util::Config & conf) const {
  ASSERT(ltraj_ == false);

  boost::scoped_ptr<Observations_> yeqv(pobs_->release());
  LOG(Info) << "Jo Observation Equivalent:" << *yeqv;

  Departures_ ydep = *yeqv - yobs_;
  LOG(Info) << "Jo Departures:" << ydep;

  boost::scoped_ptr<Departures_> grad(R_.inv_mult(ydep));

  const double zjo = 0.5 * dot_product(ydep, *grad);

  const unsigned nobs = ydep.nobs();
  if (nobs > 0) {
    LOGS(Info, Test) << "CostJo   : Nonlinear Jo = " << zjo
                     << ", nobs = " << nobs << ", Jo/n = " << zjo/nobs
                     << ", err = " << R_.getMeanError();
  } else {
    LOGS(Info, Test) << "CostJo   : Nonlinear Jo = " << zjo << " --- No Observations";
    LOG(Warning) << "CostJo: No Observations!!!";
  }

  if (conf.elementExists("departures")) {
    const std::string depname = conf.getData("departures");
    ydep.save(depname);
  }

  pobs_.reset();
  return zjo;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
boost::shared_ptr<PostBase<typename MODEL::State> >
CostJo<MODEL>::initializeTraj(const CtrlVar_ & xx, const Geometry_ &,
                              const util::Config &) {
  ltraj_ = true;
  pobs_.reset(new Observer<MODEL, State_>(yobs_, xx.obsVar(),
                                          tslot_, ltraj_, subwindows_));
  return pobs_;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostJo<MODEL>::finalizeTraj(const util::Config & conf) {
  ASSERT(ltraj_);

  boost::scoped_ptr<Observations_> yeqv(pobs_->release());
  LOG(Info) << "Jo Observation Equivalent:" << *yeqv;
  R_.linearize(*yeqv);

  Departures_ ydep = *yeqv - yobs_;
  LOG(Info) << "Jo Departures:" << ydep;

  gradFG_.reset(R_.inv_mult(ydep));

  const double zjo = 0.5 * dot_product(ydep, *gradFG_);

  const unsigned nobs = ydep.nobs();
  if (nobs > 0) {
    LOGS(Info, Test) << "CostJo   : Nonlinear Jo = " << zjo
                     << ", nobs = " << nobs << ", Jo/n = " << zjo/nobs
                     << ", err = " << R_.getMeanError();
  } else {
    LOGS(Info, Test) << "CostJo   : Nonlinear Jo = " << zjo << " --- No Observations";
    LOG(Warning) << "CostJo: No Observations!!!";
  }

  if (conf.elementExists("departures")) {
    const std::string depname = conf.getData("departures");
    ydep.save(depname);
  }

  traj_.reset(pobs_->releaseTrajectory());
  ltraj_ = false;

  pobs_.reset();
  return zjo;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
boost::shared_ptr<PostBaseTL<typename MODEL::Increment> > CostJo<MODEL>::setupTL(
                               const CtrlInc_ & dx) const {
  boost::shared_ptr<PostBaseTL<Increment_> > spobs;
  spobs.reset(new ObserverTL<MODEL, Increment_>(yobs_, dx.obsVar(),
                                                *traj_, tslot_, subwindows_));
  return spobs;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
boost::shared_ptr<PostBaseAD<typename MODEL::Increment> > CostJo<MODEL>::setupAD(
                               boost::shared_ptr<const GeneralizedDepartures> pv,
                               CtrlInc_ & dx) const {
  boost::shared_ptr<const Departures_> dy =
    boost::dynamic_pointer_cast<const Departures_>(pv);

  boost::shared_ptr<PostBaseAD<Increment_> > spobs;
  spobs.reset(new ObserverAD<MODEL, Increment_>(dy, dx.obsVar(),
                                                *traj_, tslot_, subwindows_));
  return spobs;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
Departures<MODEL> * CostJo<MODEL>::multiplyCovar(const GeneralizedDepartures & v1) const {
  const Departures_ & y1 = dynamic_cast<const Departures_ &>(v1);
  return R_.mult(y1);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
Departures<MODEL> * CostJo<MODEL>::multiplyCoInv(const GeneralizedDepartures & v1) const {
  const Departures_ & y1 = dynamic_cast<const Departures_ &>(v1);
  return R_.inv_mult(y1);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
Departures<MODEL> * CostJo<MODEL>::newDualVector() const {
  Departures_ * ydep = yobs_.newDepartures();
  ydep->zero();
  return ydep;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostJo<MODEL>::resetLinearization() {
  traj_.reset();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTJO_H_
