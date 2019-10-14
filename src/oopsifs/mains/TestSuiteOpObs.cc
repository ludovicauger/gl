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

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE IFS_TEST_OP_OBS

#include <iostream>
#include <iomanip>
#include <cmath>
#include "util/Logger.h"

#include <boost/scoped_ptr.hpp>
#include <boost/test/unit_test.hpp>
#include "oops/runs/Run.h"
#include "ifs/IfsTraits.h"
#include "ifs/instantiateCovarFactory.h"
#include "ifs/instantiateObsErrorFactory.h"
#include "ifs/RunIFS.h"

#include "test/base/TestSuiteOpObsFixture.h"

namespace ifs {

/*!
 *  TestEnv initializes the test suite for the Ifs model as an OOPS application
 */
class TestEnv: public RunIFS {
public:
  TestEnv() :
      RunIFS((const int) boost::unit_test::framework::master_test_suite().argc,
          (const char**) boost::unit_test::framework::master_test_suite().argv) {
    TestEnv::fixture_.reset(new test::TestSuiteOpObsFixture<ifs::IfsTraits>() );
    setup(config());
  }

  virtual ~TestEnv() {
    TestEnv::fixture_.reset(0);
  }

  static boost::scoped_ptr<test::TestSuiteOpObsFixture<ifs::IfsTraits> > fixture_;

private:

  // Initialize datas for the whole test suite
  void setup(const eckit::Configuration & fullConfig) {
    instantiateCovarFactory();
    instantiateObsErrorFactory();
    TestEnv::fixture_->setup(fullConfig);
  }

};
}

boost::scoped_ptr<test::TestSuiteOpObsFixture<ifs::IfsTraits> > ifs::TestEnv::fixture_;
namespace test {

  test::TestSuiteOpObsFixture<ifs::IfsTraits> &  getGlobalFixture() {
    return *ifs::TestEnv::fixture_;
  }
}

// -----------------------------------------------------------------------------


typedef ifs::TestEnv TestEnv_;
BOOST_GLOBAL_FIXTURE (TestEnv_);

/*!
 *  Run the generic tests for the Ifs model
 */

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(h_nl, test::TestSuiteOpObsFixture<ifs::IfsTraits>)
#include "test/base/TestSuiteOpObs.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(tl_ad, test::TestSuiteOpObsFixture<ifs::IfsTraits>)
#include "test/base/TestSuiteOpObsTLAD.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------

// -----------------------------------------------------------------------------
BOOST_FIXTURE_TEST_SUITE(tl, test::TestSuiteOpObsFixture<ifs::IfsTraits>)
#include "test/base/TestSuiteOpObsTL.h"
BOOST_AUTO_TEST_SUITE_END()
// -----------------------------------------------------------------------------
