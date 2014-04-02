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

#include "model/ErrorCovariance3D.h"
#include "model/IfsTraits.h"
#include "oops/base/Geometry.h"
#include "test/TestEnvironment.h"
#include "util/Config.h"

#include <boost/test/unit_test.hpp>

namespace {

class ErrorCovariance3DFixture {
 public:
  ErrorCovariance3DFixture() {}
  ~ErrorCovariance3DFixture() {}
};

BOOST_FIXTURE_TEST_SUITE(ifs_3d_error_covariance_tests, ErrorCovariance3DFixture)

// -----------------------------------------------------------------------------

  BOOST_AUTO_TEST_CASE(test_construct_destruct) {
    test::TestEnvironment<ifs::IfsTraits> &
      testEnv = test::TestEnvironment<ifs::IfsTraits>::getInstance();
    const util::Config globalConf(*testEnv.config());
    util::Config emptyConf(globalConf, util::ConfigEmpty());
    util::Config resolConf(globalConf, "geometry");
    const oops::Geometry resol(resolConf);

    // create two instances
    ifs::ErrorCovariance3D * bp1 =
                        new ifs::ErrorCovariance3D(resol, emptyConf);
    BOOST_CHECK(bp1);

    ifs::ErrorCovariance3D * bp2 =
                        new ifs::ErrorCovariance3D(resol, emptyConf);
    BOOST_CHECK(bp2);

    // delete them in the order they were created
    delete bp1;
    delete bp2;
  }

// -----------------------------------------------------------------------------

BOOST_AUTO_TEST_SUITE_END()

}  // anonymous namespace
