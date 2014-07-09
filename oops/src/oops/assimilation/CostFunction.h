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

#ifndef OOPS_ASSIMILATION_COSTFUNCTION_H_
#define OOPS_ASSIMILATION_COSTFUNCTION_H_

#include <boost/noncopyable.hpp>
#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/scoped_ptr.hpp>
#include <boost/shared_ptr.hpp>
#include <map>
#include <string>

#include "logger/Logger.h"
#include "oops/assimilation/ControlIncrement.h"
#include "oops/assimilation/ControlVariable.h"
#include "oops/assimilation/CostJbState.h"
#include "oops/assimilation/CostJbTotal.h"
#include "oops/assimilation/CostTermBase.h"
#include "oops/assimilation/CostJo.h"
#include "oops/assimilation/DualVector.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "oops/base/TrajSaver.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/abor1_cpp.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {
  template<typename MODEL> class JqTerm;

// -----------------------------------------------------------------------------

/// Cost Function
/*!
 * The CostFunction defines and manages the computation of all the terms
 * of the variational data assimilation cost function.
 */

template<typename MODEL> class CostFunction : private boost::noncopyable {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;
  typedef typename MODEL::LinearModel           LinearModel_;
  typedef ControlIncrement<MODEL>    CtrlInc_;
  typedef ControlVariable<MODEL>     CtrlVar_;
  typedef CostJbTotal<MODEL>         Jb_;
  typedef CostTermBase<MODEL>        CostBase_;
  typedef JqTerm<MODEL>              JqTerm_;

 public:
  explicit CostFunction(const ModelConfig_ &);
  virtual ~CostFunction() {}

  double evaluate(const CtrlVar_ &, const util::Config & config = util::emptyConfig(),
                  PostProcessor<State_> post = PostProcessor<State_>() ) const;
  double linearize(const CtrlVar_ &, const util::Config &,
                   PostProcessor<State_> post = PostProcessor<State_>() );

  virtual void runTLM(const CtrlInc_ &, PostProcessorTL<Increment_> &,
                      PostProcessor<Increment_> post = PostProcessor<Increment_>() )
                      const =0;
  virtual void runADJ(CtrlInc_ &, PostProcessorAD<Increment_> &,
                      PostProcessor<Increment_> post = PostProcessor<Increment_>() )
                      const =0;
  virtual void zeroAD(CtrlInc_ &) const =0;

  void addIncrement(CtrlVar_ &, const CtrlInc_ &,
                    PostProcessor<Increment_> post = PostProcessor<Increment_>() ) const;
  void resetLinearization();

/// Compute cost function gradient at first guess (without Jb).
  void computeGradientFG(CtrlInc_ &) const;

/// Access \f$ J_b\f$
  const Jb_ & jb() const {return *jb_;}
/// Access terms of the cost function other than \f$ J_b\f$
  const CostBase_ & jterm(const unsigned ii) const {return jterms_[ii];}
  unsigned nterms() const {return jterms_.size();}

 protected:
  void setupTerms(const util::Config &);
  const ModelConfig_ & getModel() const {return model_;}
  const LinearModel_ & getTLM(const unsigned isub = 0) const {return tlm_[isub];}

 private:
  virtual void runNL(const CtrlVar_ &, PostProcessor<State_>&) const =0;
  virtual void addIncr(CtrlVar_ &, const CtrlInc_ &,
                       PostProcessor<Increment_>&) const =0;

  virtual CostJbState<MODEL>  * newJb(const util::Config &, const Geometry_ &) const =0;
  virtual CostJo<MODEL>       * newJo(const util::Config &) const =0;
  virtual CostTermBase<MODEL> * newJc(const util::Config &, const Geometry_ &) const =0;

// Data members
  const ModelConfig_ & model_;
  boost::scoped_ptr<Jb_> jb_;
  boost::ptr_vector<CostBase_> jterms_;
  boost::ptr_vector<LinearModel_> tlm_;
};

// -----------------------------------------------------------------------------

/// Cost Function Factory
template <typename MODEL>
class CostFactory {
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
 public:
  static CostFunction<MODEL> * create(const util::Config &, const ModelConfig_ &);
  virtual ~CostFactory() { getMakers().clear(); }

 protected:
  explicit CostFactory(const std::string &);
 private:
  virtual CostFunction<MODEL> * make(const util::Config &, const ModelConfig_ &) =0;
  static std::map < std::string, CostFactory<MODEL> * > & getMakers() {
    static std::map < std::string, CostFactory<MODEL> * > makers_;
    return makers_;
  }
};

template<class MODEL, class FCT>
class CostMaker : public CostFactory<MODEL> {
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
 private:
  virtual CostFunction<MODEL> * make(const util::Config & config,
                                     const ModelConfig_ & model)
    {return new FCT(config, model);}
 public:
  explicit CostMaker(const std::string & name) : CostFactory<MODEL>(name) {}
};

// =============================================================================

//  Factory
// -----------------------------------------------------------------------------

template <typename MODEL>
CostFactory<MODEL>::CostFactory(const std::string & name) {
  if (getMakers().find(name) != getMakers().end()) {
    LOG(Error) << name << " already registered in cost function factory.";
    ABORT("Element already registered in CostFactory.");
  }
  getMakers()[name] = this;
}

// -----------------------------------------------------------------------------

template <typename MODEL>
CostFunction<MODEL>* CostFactory<MODEL>::create(const util::Config & config,
                                                const ModelConfig_ & model) {
  std::string id = config.getData("cost_type");
  LOG(Trace) << "Variational Assimilation Type=" << id;
  typename std::map<std::string, CostFactory<MODEL>*>::iterator j = getMakers().find(id);
  if (j == getMakers().end()) {
    LOG(Error) << id << " does not exist in cost function factory.";
    ABORT("Element does not exist in CostFactory.");
  }
  return (*j).second->make(config, model);
}

// -----------------------------------------------------------------------------
//  Cost Function
// -----------------------------------------------------------------------------

template<typename MODEL>
CostFunction<MODEL>::CostFunction(const ModelConfig_ & model)
  : model_(model), jb_(), jterms_(), tlm_()
{
  LOG(Trace) << "CostFunction:created";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFunction<MODEL>::setupTerms(const util::Config & config) {
// Jb
  const util::Config jbConf(config, "Jb");
  jb_.reset(new Jb_(this->newJb(jbConf, model_.resolution()),
                    jbConf, model_.resolution()));

// Jo
  unsigned njo = config.getElementSize("Jo");
  for (unsigned jj = 0; jj < njo; ++jj) {
    const util::Config joConf(config, "Jo", jj);
    CostJo<MODEL> * jo = this->newJo(joConf);
    jterms_.push_back(jo);
  }

// Other constraints
  unsigned njc = config.getElementSize("Jc");
  for (unsigned jj = 0; jj < njc; ++jj) {
    const util::Config jcConf(config, "Jc", jj);
    CostTermBase<MODEL> * jc = this->newJc(jcConf, model_.resolution());
    jterms_.push_back(jc);
  }
  LOG(Trace) << "CostFunction: terms setup";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostFunction<MODEL>::evaluate(const CtrlVar_ & fguess,
                                     const util::Config & config,
                                     PostProcessor<State_> post) const {
// Setup terms of cost function
  PostProcessor<State_> pp(post);
  JqTerm_ * jq = jb_->initialize(fguess);
  pp.enrollProcessor(jq);
  for (unsigned jj = 0; jj < jterms_.size(); ++jj) {
    pp.enrollProcessor(jterms_[jj].initialize(fguess));
  }

// Run NL model
  this->runNL(fguess, pp);

// Cost function value
  const util::Config diagnostic(config, "diagnostics", true);
  double zzz = jb_->finalize(jq);
  for (unsigned jj = 0; jj < jterms_.size(); ++jj) {
    zzz += jterms_[jj].finalize(diagnostic);
  }
  LOGS(Info, Test) << "CostFunction: Nonlinear J = " << zzz;
  return zzz;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
double CostFunction<MODEL>::linearize(const CtrlVar_ & fguess,
                                      const util::Config & innerConf,
                                      PostProcessor<State_> post) {
// Read inner loop configuration
  const util::Config resConf(innerConf, "resolution");
  const util::Config lowConf(innerConf, "lrmodel");
  const util::Config tlmConf(innerConf, "tlmodel");
  const util::Config diagnostic(innerConf, "diagnostics", true);
  const Geometry_ lowres(resConf);

// Setup terms of cost function
  PostProcessor<State_> pp(post);
  JqTerm_ * jq = jb_->initializeTraj(fguess, lowres);
  pp.enrollProcessor(jq);
  for (unsigned jj = 0; jj < jterms_.size(); ++jj) {
    pp.enrollProcessor(jterms_[jj].initializeTraj(fguess, lowres, innerConf));
  }

// Setup trajectory
  TrajSaver<MODEL> * modtraj =
    new TrajSaver<MODEL>(innerConf, lowres, tlmConf, lowConf, fguess.modVar());
  pp.enrollProcessor(modtraj);

// Run NL model
  this->runNL(fguess, pp);

// Setup linear model
  ASSERT(tlm_.empty());
  tlm_.transfer(tlm_.end(), *modtraj->releaseTLM());

// Cost function value
  double zzz = jb_->finalizeTraj(jq);
  for (unsigned jj = 0; jj < jterms_.size(); ++jj) {
    zzz += jterms_[jj].finalizeTraj(diagnostic);
  }
  LOGS(Info, Test) << "CostFunction: Nonlinear J = " << zzz;
  return zzz;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFunction<MODEL>::computeGradientFG(CtrlInc_ & grad) const {
  PostProcessor<Increment_> pp;
  PostProcessorAD<Increment_> costad;
  this->zeroAD(grad);

  for (unsigned jj = 0; jj < jterms_.size(); ++jj) {
    boost::shared_ptr<const GeneralizedDepartures> tmp(jterms_[jj].newGradientFG());
    costad.enrollProcessor(jterms_[jj].setupAD(tmp, grad));
  }

  this->runADJ(grad, costad, pp);
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFunction<MODEL>::addIncrement(CtrlVar_ & xx, const CtrlInc_ & dx,
                                       PostProcessor<Increment_> post) const {
  LOG(Info) << "CostFunction::addIncrement: First guess:" << xx;
  LOG(Info) << "CostFunction::addIncrement: Increment:" << dx;

  xx.obsVar() += dx.obsVar();
  xx.modVar() += dx.modVar();
  this->addIncr(xx, dx, post);

  LOGS(Info, Test) << "CostFunction::addIncrement: Analysis:" << xx;
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void CostFunction<MODEL>::resetLinearization() {
  for (unsigned jj = 0; jj < jterms_.size(); ++jj) {
    jterms_[jj].resetLinearization();
  }
  tlm_.clear();
}

// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_ASSIMILATION_COSTFUNCTION_H_
