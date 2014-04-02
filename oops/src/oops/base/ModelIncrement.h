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

#ifndef OOPS_BASE_MODELINCREMENT_H_
#define OOPS_BASE_MODELINCREMENT_H_

#include <string>

#include "logger/Logger.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/asser1.h"
#include "util/dot_product.h"

namespace oops {

/// ModelIncrement Class: Difference between two states
/*!
 *  Some fields that are present in a State may not be present in
 *  an Increment_. The ModelIncrement contains everything that is needed by
 *  the tangent-linear and adjoint models, and has methods to propagate
 *  itself using these models.
 * 
 * The ModelIncrement class inherits from the model dependent IncrementBase
 * class and adds the TL/AD model functionality to it.
 * The minimum required interface for the IncrementBase class is:
 * ~~~~~~~~~~~~~~~~~~~~{.cc}
 * class IncrementBase {
 *  public:
 * 
 * // Constructor, destructor
 *   IncrementBase(const oops::Geometry &, const oops::Variables &, const util::DateTime &);
 *   IncrementBase(const IncrementBase &);
 *   virtual ~IncrementBase();
 * 
 * // Basic operators
 *   void diff(const StateBase &, const StateBase &);
 *   IncrementBase & operator =(const IncrementBase &);
 *   IncrementBase & operator+=(const IncrementBase &);
 *   IncrementBase & operator-=(const IncrementBase &);
 *   IncrementBase & operator*=(const double &);
 *   void zero(const util::Duration &);
 *   void axpy(const double &, const IncrementBase &);
 *   double dot_product_with(const IncrementBase &) const;
 * 
 * // Interpolate to observation location
 *   void interpolateTL(const Locations &, LocalModelValues &) const;
 *   void interpolateAD(const Locations &, const LocalModelValues &);
 * 
 * // I/O and diagnostics
 *   void read(const util::Config &);
 *   void write(const util::Config &) const;
 *   const util::DateTime validTime() const;
 * 
 *  protected:
 *   void initTL(const LinearModel_ &);
 *   void initAD(const LinearModel_ &);
 *   void stepTL(const LinearModel_ &, const ModelAuxIncr_ &);
 *   void stepAD(const LinearModel_ &, ModelAuxIncr_ &);
 * };
 * ~~~~~~~~~~~~~~~~~~~~
 *
 * The resulting public interface of the ModelIncrement class, including inherited methods,
 * will be the following:
 * ~~~~~~~~~~~~~~~~~~~~{.cc}
 * // Constructor, destructor   
 *   ModelIncrement(const IncrementBase &, const LinearModel_ &);
 *   ModelIncrement(const LinearModel_ &, const util::DateTime &);
 *   virtual ~ModelIncrement();
 * 
 * // Basic operators
 *   void diff(const StateBase &, const StateBase &);
 *   ModelIncrement & operator =(const ModelIncrement &);
 *   ModelIncrement & operator+=(const ModelIncrement &);
 *   ModelIncrement & operator-=(const ModelIncrement &);
 *   ModelIncrement & operator*=(const double &);
 *   void zero(const util::Duration &);
 *   void axpy(const double &, const ModelIncrement &);
 *   double dot_product_with(const ModelIncrement &) const;
 * 
 * // Run forecast
 *   void forecastTL(const ModelAuxIncr_ &, const util::DateTime &,
 *                   PostProcessor<IncrementBase> &, PostProcessorTL<IncrementBase> &);
 *   void forecastAD(ModelAuxIncr_ &, const util::DateTime &,
 *                   PostProcessor<IncrementBase> &, PostProcessorAD<IncrementBase> &);
 * 
 * // Interpolate to observation location
 *   void interpolateTL(const Locations &, LocalModelValues &) const;
 *   void interpolateAD(const Locations &, const LocalModelValues &);
 * 
 * // I/O and diagnostics
 *   void read(const util::Config &);
 *   void write(const util::Config &) const;
 *   const util::DateTime validTime() const;
 * ~~~~~~~~~~~~~~~~~~~~
 *
 * The other (protected) methods inherited from MODEL::Increment will not
 * be visible by OOPS.
 */

// -----------------------------------------------------------------------------

template <typename MODEL> class ModelIncrement: public MODEL::Increment,
                  private util::ObjectCounter<ModelIncrement<MODEL> > {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::LinearModel           LinearModel_;
  typedef typename MODEL::ModelAuxIncrement     ModelAuxIncr_;

 public:
  static const std::string classname() {return "ModelIncrement";}

  ModelIncrement(const Increment_ &, const LinearModel_ &);
  ModelIncrement(const LinearModel_ &, const util::DateTime &);
  ~ModelIncrement();

/// Run the tangent linear forecast
  void forecastTL(const ModelAuxIncr_ &, const util::Duration &,
                  PostProcessor<Increment_> post = PostProcessor<Increment_>(),
                  PostProcessorTL<Increment_> cost = PostProcessorTL<Increment_>());

/// Run the adjoint forecast
  void forecastAD(ModelAuxIncr_ &, const util::Duration &,
                  PostProcessor<Increment_> post = PostProcessor<Increment_>(),
                  PostProcessorAD<Increment_> cost = PostProcessorTL<Increment_>());
 private:
  const LinearModel_ & tlm_;
};

// =============================================================================

/// Constructor, destructor
// -----------------------------------------------------------------------------
template<typename MODEL>
ModelIncrement<MODEL>::ModelIncrement(const Increment_ & dx, const LinearModel_ & tlm)
  : MODEL::Increment(tlm.resolution(), tlm.variables(), dx.validTime()), tlm_(tlm)
{
  Increment_::operator=(dx);
  LOG(Trace) << "ModelIncrement created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ModelIncrement<MODEL>::ModelIncrement(const LinearModel_ & tlm, const util::DateTime & tt)
  : MODEL::Increment(tlm.resolution(), tlm.variables(), tt), tlm_(tlm)
{
  LOG(Trace) << "ModelIncrement created.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ModelIncrement<MODEL>::~ModelIncrement() {
  LOG(Trace) << "ModelIncrement destructed";
}
// -----------------------------------------------------------------------------
/// Run forecast TL and AD
// -----------------------------------------------------------------------------
template<typename MODEL>
void ModelIncrement<MODEL>::forecastTL(const ModelAuxIncr_ & mctl,
                                       const util::Duration & len,
                                       PostProcessor<Increment_> post,
                                       PostProcessorTL<Increment_> cost) {
  const util::DateTime end(this->validTime() + len);
  LOG(Trace) << "ModelIncrement:forecastTL: Starting TL, time is " << this->validTime();
  this->initTL(tlm_);
  post.initialize(this->validTime(), end, tlm_.timestep());
  cost.initializeTL(this->validTime(), end, tlm_.timestep());
  LOG(Info) << "Start TL" << *this;
  post.process(*this);
  cost.processTL(*this);
  while (this->validTime() < end) {
    this->stepTL(tlm_, mctl);
    post.process(*this);
    cost.processTL(*this);
  }
  ASSERT(this->validTime() == end);
  post.finalize();
  cost.finalizeTL();
  LOG(Trace) << "ModelIncrement:forecastTL: Finished TL, time is " << this->validTime();
  LOG(Info) << "End TL" << *this;
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ModelIncrement<MODEL>::forecastAD(ModelAuxIncr_ & mctl,
                                       const util::Duration & len,
                                       PostProcessor<Increment_> post,
                                       PostProcessorAD<Increment_> cost) {
  const util::DateTime bgn(this->validTime() - len);
  LOG(Trace) << "ModelIncrement:forecastAD: Starting AD, time is " << this->validTime();
  LOG(Trace) << "ModelIncrement:forecastAD: will stop at " << bgn;
  LOG(Trace) << "ModelIncrement:forecastAD: time step " << tlm_.timestep();
  LOG(Info) << "Start AD" << *this;
  post.initialize(bgn, this->validTime(), tlm_.timestep());
  cost.initializeAD(bgn, this->validTime(), tlm_.timestep());
  while (this->validTime() > bgn) {
    post.process(*this);
    cost.processAD(*this);
    this->stepAD(tlm_, mctl);
  }
  post.process(*this);
  cost.processAD(*this);
  this->initAD(tlm_);
  ASSERT(this->validTime() == bgn);
  post.finalize();
  cost.finalizeAD();
  LOG(Trace) << "ModelIncrement:forecastAD: Finished AD, time is " << this->validTime();
  LOG(Info) << "End AD" << *this;
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_MODELINCREMENT_H_
