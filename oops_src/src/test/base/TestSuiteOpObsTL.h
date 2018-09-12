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

#ifndef OOPS_TEST_SUITE_OP_OBS_TL_H_
#define OOPS_TEST_SUITE_OP_OBS_TL_H_

#include <iostream>
#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(traj_from_model) {
  BOOST_TEST_MESSAGE(
      "[MSG] Test Tangent linear observation operator with model trajectory");

  Increment_ dx(increment());
  randomize (dx);

  boost::shared_ptr<Observations_> H_x = Hmult(state(), true);
  boost::shared_ptr<Departures_> H_dx = Hmult(dx);

  double eps = getConfig().getDouble("tl_lambda_start");
  for (int lambda = 1; lambda <= getConfig().getInt("tl_nb_tests"); lambda++) {
    eps /= 10.0;

    Departures_ eps_H_dx(*H_dx);
    eps_H_dx *= eps;

    Increment_ eps_dx(dx);
    eps_dx *= eps;

    State_ x_plus_eps_dx(state());
    x_plus_eps_dx += eps_dx;
    boost::shared_ptr<Observations_> H_x_plus_eps_dx = Hmult(x_plus_eps_dx);

    Departures_ ratio( (*H_x_plus_eps_dx) - (*H_x));
    ratio /= eps_H_dx;

    std::stringstream col;
    col << "obs_diags_1@update_" << lambda;
    ratio.save(col.str());

    if ( ratio.numberOfObs() == 1 ) {
      double scal_ratio = sqrt(dot_product(ratio, ratio));
      std::ostringstream oss;
      oss << std::setprecision(20) << "[MSG]    epsilon=" << eps << " ( Hnl(x+eps.dx) - Hnl(x) ) / eps.Htl(dx) = " << scal_ratio;
      BOOST_TEST_MESSAGE(oss.str());
    }
  }

  std::ostringstream oss;
  oss << "[MSG] Check in ODB files ( Hnl(x+eps.dx) - Hnl(x) ) / eps.Htl(dx) stored in obs_diags_1@update_*";
  BOOST_TEST_MESSAGE(oss.str());
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(traj_from_file) {
  BOOST_TEST_MESSAGE(
      "[MSG] Test Tangent linear observation operator using a trajectory from files");

  State_ xx(state());
  Increment_ dx(increment());
  randomize (dx);

  boost::shared_ptr<Observations_> H_x = Hmult3D(xx, true);
  boost::shared_ptr<Departures_> H_dx = Hmult3D(dx);

  double eps = getConfig().getDouble("tl_lambda_start");
  for (int lambda = 1; lambda <= getConfig().getInt("tl_nb_tests"); lambda++) {
    eps /= 10.0;

    Departures_ eps_H_dx(*H_dx);
    eps_H_dx *= eps;

    Increment_ eps_dx(dx);
    eps_dx *= eps;

    State_ x_plus_eps_dx(xx);
    x_plus_eps_dx += eps_dx;
    boost::shared_ptr<Observations_> H_x_plus_eps_dx = Hmult3D(x_plus_eps_dx);
    Departures_ ratio( (*H_x_plus_eps_dx) - (*H_x));
    ratio /= eps_H_dx;

    std::stringstream col;
    col << "obs_diags_1@update_" << lambda;
    ratio.save(col.str());

    if ( ratio.numberOfObs() == 1 ) {
      double scal_ratio = sqrt(dot_product(ratio, ratio));
      std::ostringstream oss;
      oss << std::setprecision(20) << "[MSG]    epsilon=" << eps << " ( Hnl(x+eps.dx) - Hnl(x) ) / eps.Htl(dx) = " << scal_ratio;
      BOOST_TEST_MESSAGE(oss.str());
    }
  }

  std::ostringstream oss;
  oss << "[MSG] Check in ODB files ( Hnl(x+eps.dx) - Hnl(x) ) / eps.Htl(dx) stored in obs_diags_1@update_*";
  BOOST_TEST_MESSAGE(oss.str());
}

}

#endif
