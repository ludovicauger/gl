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

#ifndef OOPS_BASE_MODELSTATE_H_
#define OOPS_BASE_MODELSTATE_H_

#include <string>

#include "logger/Logger.h"
#include "oops/base/PostProcessor.h"
#include "util/Config.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/ObjectCounter.h"
#include "util/asser1.h"

namespace oops {

/// Encapsulates the model state.
/*!
 * The ModelState class inherits from the model dependent State_ class
 * and makes the forecast method available.
 *
 * The minimum required interface for the State_ class is:
 * ~~~~~~~~~~~~~~~~~~~~{.cc}
 * class State_ {
 *  public:
 * 
 * // Constructor, destructor
 *   State_(const Geometry_ &, const oops::Variables &, const util::DateTime &);
 *   State_(const Geometry_ &, const util::Config &);
 *   State_(const State_ &);
 *   virtual ~State_();
 *   State_ & operator=(const State_ &);
 * 
 * // Interpolate to observation location
 *   void interpolate(const Locations &, LocalModelValues &) const;
 * 
 * // Interactions with Increment
 *   State_ & operator+=(const IncrementBase &);
 * 
 * // I/O and diagnostics
 *   void read(const util::Config &);
 *   void write(const util::Config &) const;
 *   const util::DateTime validTime() const;
 * 
 *  protected:
 *    void init(const ModelConfig_ &);
 *    void step(const ModelConfig_ &, const ModelAuxCtrl_ &);
 * };
 * ~~~~~~~~~~~~~~~~~~~~
 *
 * The resulting public interface of the ModelState class, including
 * inherited methods, will be the following:
 * ~~~~~~~~~~~~~~~~~~~~{.cc}
 * // Constructor, destructor   
 *   ModelState(const Geometry_ &, const ModelConfig_ &, const util::Config &);
 *   ModelState(const State_ &, const ModelConfig_ &);
 *   ~ModelState();
 * 
 *   ModelState & operator=(const ModelState &);
 *   ModelState & operator+=(const Increment &);
 * 
 * // Run forecast
 *   void forecast(const ModelAuxCtrl_ &, const util::DateTime &, PostProcessor<State_> &);
 * 
 * // Interpolate to observation location
 *   void interpolate(const Locations &, LocalModelValues &) const;
 * 
 * // I/O and diagnostics
 *   void read(const util::Config &);
 *   void write(const util::Config &) const;
 *   const util::DateTime validTime() const;
 * ~~~~~~~~~~~~~~~~~~~~
 *
 * The other (protected) methods inherited from MODEL::State will not
 * be visible by OOPS.
 */

// -----------------------------------------------------------------------------
template <typename MODEL> class ModelState: public MODEL::State,
              private util::ObjectCounter<ModelState<MODEL> > {
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
  ModelState(const ModelConfig_ &, const util::Config &);
  ModelState(const State_ &, const ModelConfig_ &);
  ~ModelState();

/// Run a forecast
  void forecast(const ModelAuxCtrl_ &, const util::Duration &,
                PostProcessor<State_> &);

  static const std::string classname() {return "ModelState";}
 private:
  const ModelConfig_ & model_;
};

// =============================================================================

template<typename MODEL>
ModelState<MODEL>::ModelState(const ModelConfig_ & model, const util::Config & file)
  : State_(model.resolution(), model.variables(), util::DateTime()), model_(model)
{
  this->read(file);
  LOG(Trace) << "ModelState:ModelState created and read in.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ModelState<MODEL>::ModelState(const State_ & xx, const ModelConfig_ & model)
  : State_(model.resolution(), model.variables(), xx.validTime()), model_(model)
{
  State_::operator=(xx);
  LOG(Trace) << "ModelState:ModelState created from State_.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
ModelState<MODEL>::~ModelState() {
  LOG(Trace) << "ModelState:ModelState destructed.";
}
// -----------------------------------------------------------------------------
template<typename MODEL>
void ModelState<MODEL>::forecast(const ModelAuxCtrl_ & mctl, const util::Duration & len,
                                 PostProcessor<State_> & post) {
  const util::DateTime end(this->validTime() + len);
  LOG(Info) << "ModelState:forecast: Starting forecast, time is " << this->validTime();
  LOG(Info) << "Start NL" << *this;
  this->init(model_);
  post.initialize(*this, end, model_.timestep());
  while (this->validTime() < end) {
    this->step(model_, mctl);
    post.process(*this);
  }
  ASSERT(this->validTime() == end);
  post.finalize(*this);
  LOG(Info) << "ModelState:forecast: Finished forecast, time is " << this->validTime();
  LOG(Info) << "End NL" << *this;
}
// -----------------------------------------------------------------------------

}  // namespace oops

#endif  // OOPS_BASE_MODELSTATE_H_
