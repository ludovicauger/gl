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

#ifndef TEST_BASE_MODELINCREMENT_H_
#define TEST_BASE_MODELINCREMENT_H_

#include <iostream>
#include <string>
#include <cmath>

#include <boost/ptr_container/ptr_vector.hpp>
#include <boost/test/unit_test.hpp>
#include <boost/test/floating_point_comparison.hpp>

#include "oops/base/ModelIncrement.h"
#include "oops/base/ModelSpaceCovarianceBase.h"
#include "oops/base/ModelState.h"
#include "oops/base/PostProcessor.h"
#include "oops/base/PostProcessorTL.h"
#include "oops/base/PostProcessorAD.h"
#include "oops/base/TrajSaver.h"
#include "test/TestEnvironment.h"
#include "util/dot_product.h"
#include "util/Config.h"

namespace test {

// -----------------------------------------------------------------------------

// A singleton - so we don't re-make States for every test

template <typename MODEL> class TestModelIncrementMaker {
  typedef typename MODEL::Geometry              Geometry_;
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::LinearModel           LinearModel_;
  typedef typename MODEL::ModelAuxControl       ModelAuxCtrl_;
  typedef typename MODEL::ModelAuxIncrement     ModelAuxIncr_;
  typedef typename MODEL::ModelConfiguration    ModelConfig_;
  typedef typename MODEL::State                 State_;

 public:
  static TestModelIncrementMaker<MODEL>& getInstance() {
    static TestModelIncrementMaker<MODEL> theTestModelIncrementMaker;
    return theTestModelIncrementMaker;
  }

  const oops::ModelIncrement<MODEL> * increment() const {return dx_;}
  const oops::ModelSpaceCovarianceBase<MODEL> * covariance() const {return B_;}
  const Increment_ * ibase() const {return dxb_;}
  const LinearModel_ * tlm() const {return tlm_;}
  const util::Duration testLength() const {return testLength_;}
  const ModelAuxIncr_ & moderr() const {return *moderr_;}

 private:
  TestModelIncrementMaker<MODEL>() {
    const util::Config * config_ = TestEnvironment<MODEL>::getInstance().config();

//  Setup a state
    const util::Config resolConfig(*config_, "resolution");
    const Geometry_ resol(resolConfig);
    const util::Config modelConfig(*config_, "model");
    const ModelConfig_ model(resol, modelConfig);
    const util::Config bgConfig(*config_, "state");
    oops::ModelState<MODEL> * xx = new oops::ModelState<MODEL>(model, bgConfig);
    ModelAuxCtrl_ modbias(modelConfig, resol);

//  Setup an Increment_
    const util::Config covar(*config_, "Covariance");
    B_ = oops::CovarianceFactory<MODEL>::create(covar, resol);
    B_->linearize(*xx, resol);
    dxb_ = B_->newIncrement();

//  Setup a model error increment
    moderr_ = new ModelAuxIncr_(false);  // Temporary YT

//  Setup a TLM
    testLength_ = util::Duration(config_->getData("window_length"));
    const util::Config tlConf(*config_, "tlmodel");
    oops::PostProcessor<State_> pp;
    oops::TrajSaver<MODEL> * modtraj = new oops::TrajSaver<MODEL>(tlConf, resol,
                                                   tlConf, modelConfig, modbias);
    pp.enrollProcessor(modtraj);
    xx->forecast(modbias, testLength_, pp);
    boost::ptr_vector<LinearModel_> tmp;
    tmp.transfer(tmp.end(), *modtraj->releaseTLM());
    tlm_ = tmp.release(tmp.begin()).release();

//  Setup a ModelIncrement
    dx_ = new oops::ModelIncrement<MODEL>(*dxb_, *tlm_);
  }

  ~TestModelIncrementMaker<MODEL>() {
    delete dxb_;
    delete B_;
    delete tlm_;
    delete dx_;
  }

  TestModelIncrementMaker<MODEL>(TestModelIncrementMaker<MODEL> const &);
  void operator=(TestModelIncrementMaker<MODEL> const &);

  Increment_ * dxb_;
  oops::ModelSpaceCovarianceBase<MODEL> * B_;
  LinearModel_ * tlm_;
  oops::ModelIncrement<MODEL> * dx_;
  util::Duration testLength_;
  ModelAuxIncr_ * moderr_;
};

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementConstructFromBase() {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::LinearModel           LinearModel_;

  const TestModelIncrementMaker<MODEL>& theTest
    = TestModelIncrementMaker<MODEL>::getInstance();
  const Increment_ * dxb = theTest.ibase();
  const LinearModel_ * tlm = theTest.tlm();
  oops::ModelIncrement<MODEL> * dx = new oops::ModelIncrement<MODEL>(*dxb, *tlm);
  BOOST_CHECK(dot_product(*dx, *dx) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementCopyConstructor() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// Copy the Increment_ - copyFields=true
  oops::ModelIncrement<MODEL> cc(bb);
  BOOST_CHECK(dot_product(cc, cc) > 0.0);

// Check that the copy is equal to the original
  cc -= bb;
  BOOST_CHECK(dot_product(cc, cc) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementTriangle() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);
  oops::ModelIncrement<MODEL> cc(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(cc);

// test triangle inequality
  double dotbb = dot_product(bb, bb);
  BOOST_CHECK(dotbb > 0.0);

  double dotcc = dot_product(cc, cc);
  BOOST_CHECK(dotcc > 0.0);

  oops::ModelIncrement<MODEL> dd(bb);
  dd += cc;
  double dotdd =  dot_product(dd, dd);
  BOOST_CHECK(std::sqrt(dotdd) < std::sqrt(dotbb) + std::sqrt(dotcc));
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementOpMinusEq() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test -=
  oops::ModelIncrement<MODEL> cc(bb);
  cc -= bb;
  BOOST_CHECK(dot_product(cc, cc) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementOpPlusEq() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test *= and +=
  oops::ModelIncrement<MODEL> cc(bb);
  cc *= 2.0;
  oops::ModelIncrement<MODEL> dd(bb);
  dd += bb;

  cc -= dd;
  BOOST_CHECK_SMALL(dot_product(cc, cc), 1e-6);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementDotProduct() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test symmetry of dot product
  oops::ModelIncrement<MODEL> cc(bb);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(cc);
  BOOST_CHECK_CLOSE(dot_product(bb, cc), dot_product(cc, bb), 1e-4);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementZero() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);

// test zero
  bb.zero();
  BOOST_CHECK(dot_product(bb, bb) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementAxpy() {
  const oops::ModelIncrement<MODEL> * aa
    = TestModelIncrementMaker<MODEL>::getInstance().increment();
  oops::ModelIncrement<MODEL> bb(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(bb);
  oops::ModelIncrement<MODEL> cc(*aa);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(cc);

// test axpy
  oops::ModelIncrement<MODEL> dd(cc);
  dd.axpy(2.0, bb);

  oops::ModelIncrement<MODEL> ee(cc);
  ee += bb;
  ee += bb;

  ee -= dd;
  BOOST_CHECK_SMALL(dot_product(ee, ee), 1e-6);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementTlmZero() {
  typedef typename MODEL::Increment             Increment_;
  const TestModelIncrementMaker<MODEL>& theTest
    = TestModelIncrementMaker<MODEL>::getInstance();
  oops::ModelIncrement<MODEL> dx(*theTest.increment());

  oops::PostProcessor<Increment_> pp;
  oops::PostProcessorTL<Increment_> cc;

// test TL run from zero
  dx.zero();
  dx.forecastTL(theTest.moderr(), theTest.testLength(), pp, cc);

  BOOST_CHECK(dot_product(dx, dx) == 0.0);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementTlmLinear() {
  typedef typename MODEL::Increment             Increment_;
  const TestModelIncrementMaker<MODEL>& theTest
    = TestModelIncrementMaker<MODEL>::getInstance();

  oops::PostProcessor<Increment_> pp;
  oops::PostProcessorTL<Increment_> cc;
  const double zz = 314.15;

  oops::ModelIncrement<MODEL> dx(*theTest.increment());
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(dx);
  oops::ModelIncrement<MODEL> dy(dx);

  dx.forecastTL(theTest.moderr(), theTest.testLength(), pp, cc);

  dy *= zz;
  dy.forecastTL(theTest.moderr(), theTest.testLength(), pp, cc);

  dy.axpy(-zz, dx);
  BOOST_CHECK_SMALL(dot_product(dy, dy), 1e-10);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void testModelIncrementTlmAdj() {
  typedef typename MODEL::Increment             Increment_;
  typedef typename MODEL::ModelAuxIncrement     ModelAuxIncr_;
  const TestModelIncrementMaker<MODEL>& theTest
    = TestModelIncrementMaker<MODEL>::getInstance();

  oops::PostProcessor<Increment_> pp;
  oops::PostProcessorTL<Increment_> pptl;
  oops::PostProcessorAD<Increment_> ppad;

  oops::ModelIncrement<MODEL> dx(*theTest.increment());
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(dx);
  oops::ModelIncrement<MODEL> dy(dx);

  dx.forecastTL(theTest.moderr(), theTest.testLength(), pp, pptl);

  oops::ModelIncrement<MODEL> dz(dx);
  TestModelIncrementMaker<MODEL>::getInstance().covariance()->randomize(dx);
  const double zend = dot_product(dx, dz);

  ModelAuxIncr_ zerr(theTest.moderr());
  dx.forecastAD(zerr, theTest.testLength(), pp, ppad);

  const double zbgn = dot_product(dx, dy);
  BOOST_CHECK_SMALL(zbgn-zend, 1e-10);
}

// -----------------------------------------------------------------------------

template <typename MODEL> void initTestSuiteModelIncrement() {
  boost::unit_test::test_suite * ts = BOOST_TEST_SUITE("test_model_increment");

  ts->add(BOOST_TEST_CASE(&testModelIncrementConstructFromBase<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementCopyConstructor<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementTriangle<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementOpMinusEq<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementOpPlusEq<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementDotProduct<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementZero<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementAxpy<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementTlmZero<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementTlmLinear<MODEL>));
  ts->add(BOOST_TEST_CASE(&testModelIncrementTlmAdj<MODEL>));

  boost::unit_test::framework::master_test_suite().add(ts);
}

// -----------------------------------------------------------------------------

}  // namespace test

#endif  // TEST_BASE_MODELINCREMENT_H_
