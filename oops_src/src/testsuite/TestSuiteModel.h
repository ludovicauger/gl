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

#ifndef OOPS_TEST_SUITE_MODEL_TLAD_H_
#define OOPS_TEST_SUITE_MODEL_TLAD_H_

#include <iostream>
#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>
#include <cmath>

#include "util/Logger.h"
#include "util/Duration.h"
#include "util/dot_product.h"

#include "oops/base/StateWriter.h"

namespace test {

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_adjoint) {
  std::ostringstream oss;
  BOOST_TEST_MESSAGE(
      "Test model adjoint ");

  State_ xx(state());
  propagate(xx, true);

  // Call tl
  Increment_ dx1(increment());
  randomize (dx1);

  Increment_ Mdx1(dx1);
  propagate (Mdx1);

  // Call ad
  Increment_ dx2(increment());
  randomize (dx2);
  Increment_ Mtdx2(dx2);
  propagate_ad (Mtdx2);

  // Check result
  double dx1Mtdx2 = dot_product(dx1, Mtdx2);
  double Mdx1dx2 = dot_product(Mdx1, dx2);
  double s = (dx1Mtdx2 - Mdx1dx2) / (dx1Mtdx2 + Mdx1dx2) * 2.0;

  oss << std::setprecision(20) << "<dx1,Mtdx2> = " << dx1Mtdx2 << " <Mdx1,dx2> = " << Mdx1dx2 << " diff = " << (dx1Mtdx2-Mdx1dx2);
  BOOST_TEST_MESSAGE(oss.str());

  BOOST_CHECK_SMALL( std::abs(s), 1.0e-10 );
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_tl) {
  BOOST_TEST_MESSAGE(
      "Test tangent linear model");

  State_ Mx(state());
  State_ Mx_plus_dx(state());
  Increment_ dx(increment());
  randomize (dx);

  Mx_plus_dx += dx;
  propagate(Mx,true);
  Mx.write(Config_(getConfig(), "Mx"));

  propagate (Mx_plus_dx);
  Mx_plus_dx.write(Config_(getConfig(), "Mx_plus_dx"));

  propagate (dx);
  Mx += dx;
  Mx.write(Config_(getConfig(), "Mx_plus_Mdx"));
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_model_direct) {
  BOOST_TEST_MESSAGE(
      "Test direct model");
  std::ostringstream oss;
  boost::scoped_ptr<Accumulator_> dx(
      new Accumulator_(getResolution(), getLinearVariables(), start()));
  State_ Mx(state());

  propagate (Mx);
  dx->accumul( 1.0, state());
  dx->accumul(-1.0, Mx);
  double dxdx = dot_product(*dx, *dx);

  oss << std::setprecision(20) << "||Mx-x|| = " << dxdx;
  oss << "||Mx|| = " << Mx;
  BOOST_TEST_MESSAGE(oss.str());

  // Report result
  checkResult(dxdx, "expected_diff");
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_external_dfi) {
  BOOST_TEST_MESSAGE(
      "Test external dfi");
  std::ostringstream oss;
  boost::scoped_ptr<Accumulator_> dx(
      new Accumulator_(getResolution(), getLinearVariables(), start()));
  State_ Mx(state());
  dx->accumul( 1.0, Mx);

  //  Setup DFI
  PostProcessor_ pp;
  const eckit::LocalConfiguration dfiConf(getConfig(), "dfi");
  const util::Duration dfispan(dfiConf.getString("filter_span"));
  const util::DateTime dfitime(start() + dfispan / 2);
  boost::shared_ptr<WeightedMean_> pdfi(
      new WeightedMean_(dfitime, dfispan, getResolution(), dfiConf));
  pp.enrollProcessor(pdfi);

  //  Run DFI forecast
  getModel().forecast(Mx, getModelErr(), dfispan, pp);
  boost::scoped_ptr<State_> xdfi(pdfi->releaseMean());

  // Report result
  dx->accumul(-1.0, *xdfi);
  double dxdx = dot_product(*dx, *dx);

  oss << std::setprecision(20) << "||Mx-x|| = " << dxdx;
  oss << "||Mx|| = " << Mx;
  BOOST_TEST_MESSAGE(oss.str());
  checkResult(dxdx, "expected_diff");
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_tl_with_increment) {
  BOOST_TEST_MESSAGE(
      "Test tangent linear model with increment");
  oops::PostProcessor<Increment_> post;
  PostProcessorTL_ cost;
  ModelAuxIncrement_ modaux(getResolution(), getConfig());
  const eckit::LocalConfiguration anaConfig(getConfig(), "analysis");
  const eckit::LocalConfiguration outputConfig(getConfig(), "output");
  State_ stp(state());
  State_ ana(state());
  Increment_ dx(increment());

  ana.read(anaConfig);
  dx.diff(ana,stp);

  propagate(stp,true);
  post.enrollProcessor(new oops::StateWriter<Increment_>(outputConfig));
  getTLM().forecastTL(dx, modaux, length(), post, cost);
}

// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(test_tl_with_locorr) {
  BOOST_TEST_MESSAGE(
      "Test tangent linear model with correlation from localization matrix");
  oops::PostProcessor<Increment_> post;
  PostProcessorTL_ cost;
  ModelAuxIncrement_ modaux(getResolution(), getConfig());
  const eckit::LocalConfiguration outputConfig(getConfig(), "output");
  Increment_ dx(increment());
  State_ stp(state());
  const Config_ dirac(getConfig(), "dirac");
  dx.read(dirac);

  const Config_ conf(getConfig(), "localization");
  Localization_ loc(getResolution(), conf);
  loc.multiply(dx);

  propagate(stp,true);
  post.enrollProcessor(new oops::StateWriter<Increment_>(outputConfig));
  getTLM().forecastTL(dx, modaux, length(), post, cost);
}

}

#endif
