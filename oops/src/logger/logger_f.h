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

#ifndef LOGGER_LOGGER_F_H_
#define LOGGER_LOGGER_F_H_

namespace logger {

// -----------------------------------------------------------------------------
// Fortran-callable interface to Logger.
// -----------------------------------------------------------------------------

  extern "C" {
    void logger_f(const char[], const int &);
    int logger_lookup_f(const char[]);
  }

}  // namespace
#endif  // LOGGER_LOGGER_F_H_
