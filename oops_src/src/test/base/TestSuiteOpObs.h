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

#ifndef OOPS_TEST_SUITE_OP_OBS_H_
#define OOPS_TEST_SUITE_OP_OBS_H_

#include <iostream>
#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(traj_model) {
  BOOST_TEST_MESSAGE(
      "[MSG] Test observation operator with trajectory calculation");

  util::Duration tstep("PT1H");
  boost::shared_ptr<Observer_> pp(
      new Observer_(obspace(), hop(), yobs(), obias(), tstep));
  oops::PostProcessor<State_> post;
  post.enrollProcessor(pp);

  State_ xstart(state());
  getModel().forecast(xstart,getModelErr(), length(), post);
  boost::shared_ptr<Observations_> yequ(pp->release());

  Departures_ ydep((*yequ) - yobs());
  ydep.save("fg_depar@body");

  boost::scoped_ptr<Departures_> ygrad(R().inverseMultiply(ydep));
  const double zjo = 0.5 * dot_product(ydep, *ygrad);
  obspace().printJo(ydep, *ygrad);

  std::ostringstream oss;
  oss << std::setprecision(20) << "[MSG] nbObs= " << ydep.numberOfObs() << " Jo = " << zjo;
  BOOST_TEST_MESSAGE(oss.str());
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(traj_file) {
  BOOST_TEST_MESSAGE(
      "[MSG] Test observation operator with trajectory files");

  // Setup Trajectory
  std::vector<eckit::LocalConfiguration> tslots;
  const eckit::LocalConfiguration trajConf(getConfig(), "trajectory");
  trajConf.get("state", tslots);
  int nslots = tslots.size();
  State4D_ traj(trajConf, getResolution(), getModel());

  util::Duration tstep(length());
  if ( nslots > 1 ) tstep /= (nslots-1);

  // Call H
  boost::shared_ptr<Observer_> pp(
      new Observer_(obspace(), hop(), yobs(), obias(), tstep));
  oops::PostProcessor<State_> post;
  post.enrollProcessor(pp);

  post.initialize(traj[0], end(), tstep);
  for (int jsub = 1; jsub < nslots; ++jsub) {
    post.process(traj[jsub]);
  }
  post.finalize(traj[0]);

  // Get departure and save
  boost::shared_ptr<Observations_> yequ(pp->release());
  Departures_ ydep((*yequ) - yobs());
  ydep.save("fg_depar@body");

  boost::scoped_ptr<Departures_> ygrad(R().inverseMultiply(ydep));
  const double zjo = 0.5 * dot_product(ydep, *ygrad);
  obspace().printJo(ydep, *ygrad);

  std::ostringstream oss;
  oss << std::setprecision(20) << "[MSG] nbObs= " << ydep.numberOfObs() << " Jo = " << zjo;
  BOOST_TEST_MESSAGE(oss.str());
}

}

#endif
