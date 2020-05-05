/*
 * (C) Copyright 2009-2016 ECMWF.
 * 
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0. 
 * In applying this licence, ECMWF does not waive the privileges and immunities 
 * granted to it by virtue of its status as an intergovernmental organisation nor
 * does it submit to any jurisdiction.
 */

#ifndef OOPS_BASE_ENSEMBLE_H_
#define OOPS_BASE_ENSEMBLE_H_

#include <string>

#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/scoped_ptr.hpp>

#include "eckit/config/LocalConfiguration.h"
#include "util/Logger.h"
#include "oops/base/Accumulator.h"
#include "oops/interface/Geometry.h"
#include "oops/interface/Increment.h"
#include "oops/interface/State.h"
#include "oops/interface/Variables.h"
#include "util/DateTime.h"
#include "util/Duration.h"
#include "util/abor1_cpp.h"
#include "util/dot_product.h"
// TODO MPI: #include "util/MPIWrapper.h"

namespace oops {

// -----------------------------------------------------------------------------

/// Ensemble

template<typename MODEL> class Ensemble {
  typedef Geometry<MODEL>            Geometry_;
  typedef State<MODEL>               State_;
  typedef Increment<MODEL>           Increment_;
  typedef Variables<MODEL>           Variables_;

public:
/// Constructor
  Ensemble(const util::DateTime&, const eckit::Configuration&,
      bool distributed = false);

  Ensemble(const Ensemble &);

/// Destructor
  virtual ~Ensemble() {
  }

  /// Accessors
  unsigned int size() const {
    return rank_;
  }
  Increment_ & operator[](const int ii) {
    return (*ensemblePerturbs_)[ii];
  }
  const Increment_ & operator[](const int ii) const {
    return (*ensemblePerturbs_)[ii];
  }

  void linearize(const State_ &, const Geometry_ &);
  void build(const State_&, const Geometry_ &);
  void read();
  void to_perturbations();
  void to_perturbations(int nb_sub_ens);

  const Variables_ & controlVariables() const {
    return vars_;
  }

  /* TODO MPI: boost::mpi::packed_oarchive & pack() {
    ASSERT(is_distributed_);
    return *arch_;
  }*/

private:
  const eckit::LocalConfiguration config_;
  const util::DateTime validTime_;
  const Variables_ vars_;
  int rank_;
  double infl_;
  boost::scoped_ptr<boost::ptr_vector<Increment_> > ensemblePerturbs_;

  bool is_distributed_;
  // TODO MPI: boost::scoped_ptr<boost::mpi::packed_oarchive> arch_;
};

// ====================================================================================

template<typename MODEL>
Ensemble<MODEL>::Ensemble(const util::DateTime & validTime,
    const eckit::Configuration & conf, bool distributed) :
    config_(conf), validTime_(validTime), vars_(conf), rank_(
        conf.getInt("members")), infl_(conf.getDouble("inflation")), ensemblePerturbs_(
        0), is_distributed_(distributed) {
  Log::trace() << "Ensemble:contructor done";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
Ensemble<MODEL>::Ensemble(const Ensemble& other) :
    validTime_(other.validTime_), config_(other.config_), rank_(other.rank_), infl_(
        other.infl_), is_distributed_(false), vars_(other.vars_)/*, TODO MPI: arch_(0)*/ {

  boost::ptr_vector<Increment_>* ensemble = new boost::ptr_vector<Increment_>();
  for (unsigned int m = 0; m < rank_; ++m) {
    Increment_ * dx = new Increment_((*other.ensemblePerturbs_)[m]);
    ensemble->push_back(dx);
  }
  ensemblePerturbs_.reset(ensemble);

  Log::trace() << "Ensemble:contructor done";
}

// -----------------------------------------------------------------------------

template<typename MODEL>
void Ensemble<MODEL>::linearize(const State_ & xb, const Geometry_ & resol) {
  ASSERT(xb.validTime() == validTime_);
  build(xb, resol);
  read();
  to_perturbations(0);
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void Ensemble<MODEL>::build(const State_& xb, const Geometry_ & resol) {
  boost::ptr_vector<Increment_>* ensemble = new boost::ptr_vector<Increment_>();

  /* Build objects for storing Ensemble datas */
  int size = rank_;
  if (is_distributed_)
    size = 2;

  for (unsigned int m = 0; m < size; ++m) {
    Increment_ * dx = new Increment_(resol, vars_, validTime_);
    dx->zero();
    /* TODO MPI: if (is_distributed_ && (m == 0)) {
      dx->accumul(1.0, xb);
    }*/
    ensemble->push_back(dx);
  }

  ensemblePerturbs_.reset(ensemble);

}

// -----------------------------------------------------------------------------
template<typename MODEL>
void Ensemble<MODEL>::read() {
  if (is_distributed_)
    return;

  std::vector < eckit::LocalConfiguration > confs;
  config_.get("state", confs);
  ASSERT(confs.size() == rank_);

  for (unsigned int jm = 0; jm < rank_; ++jm) {
    (*ensemblePerturbs_)[jm].read(confs[jm]);
  }
}

// -----------------------------------------------------------------------------
template<typename MODEL>
void Ensemble<MODEL>::to_perturbations() {
	double zz;
	double r = 1.0 / sqrt(((double) rank_ - 1.0));
	double invrank = 1.0 / ((double) rank_);

	/* Update datas */
	Increment_ sum((*ensemblePerturbs_)[0]);
	sum *= invrank;

	for (unsigned m = 1; m < rank_; ++m) {
		sum.axpy(invrank, (*ensemblePerturbs_)[m]);
	}

	Log::info() << "Ensemble.to_perturbations with inflation :" << infl_;
	r *= infl_;
	for (unsigned m = 0; m < rank_; ++m) {
		(*ensemblePerturbs_)[m] -= sum;
		(*ensemblePerturbs_)[m] *= r;
	}
}
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
template<typename MODEL>
void Ensemble<MODEL>::to_perturbations(int nb_sub_ensemble) {
	double zz;
	int sub_rank = rank_/nb_sub_ensemble;
	double inv_sub_rank = 1.0 / ((double) sub_rank);
	double r = 1.0 / sqrt(((double) rank_ - 1.0));

	Log::info() << "Ensemble.to_perturbations with inflation :" << infl_;
	r *= infl_;

	/* Update datas */
	for (unsigned p = 0; p < nb_sub_ensemble; ++p) {
	  Log::info() << "Ensemble.to_perturbations, remove ensemble mean for sub_ensemble # :" << p+1;

		Increment_ sum((*ensemblePerturbs_)[p*sub_rank]);
		sum *= inv_sub_rank;

		for (unsigned m = 1; m < sub_rank; ++m) {
			sum.axpy(inv_sub_rank, (*ensemblePerturbs_)[p*sub_rank+m]);
		}

		for (unsigned m = 0; m < sub_rank; ++m) {
			(*ensemblePerturbs_)[p*sub_rank+m] -= sum;
			(*ensemblePerturbs_)[p*sub_rank+m] *= r;
		}
	}
}
// -----------------------------------------------------------------------------

}// namespace oops

#endif  // OOPS_BASE_ENSEMBLE_H_
