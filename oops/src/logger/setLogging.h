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

#ifndef LOGGER_SETLOGGING_H_
#define LOGGER_SETLOGGING_H_

namespace util {
  class Config;
}

namespace logger {
/// Function to set which message categories will be logged.

void setLogging(const util::Config &);

}  // namespace util

#endif  // LOGGER_SETLOGGING_H_
