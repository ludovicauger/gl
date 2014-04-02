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

#ifndef IFS_MODEL_OBSVEC_H_
#define IFS_MODEL_OBSVEC_H_

#include "model/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace ifs {

/// ObsVector class to handle vectors in observation space.

class ObsVector : private util::ObjectCounter<ObsVector> {
 public:
  static const std::string classname() {return "ifs::ObsVector";}

  ObsVector();
  ObsVector(const ObsVector &, const bool copy = true);
  ~ObsVector();

  ObsVector & operator= (const ObsVector &);
  ObsVector & operator*= (const double &);
  ObsVector & operator+= (const ObsVector &);
  ObsVector & operator-= (const ObsVector &);
  ObsVector & operator*= (const ObsVector &);
  ObsVector & operator/= (const ObsVector &);

  void zero();
  void axpy(const double &, const ObsVector &);
  void invert();
  void random();
  double dot_product_with(const ObsVector &) const;

  void minMaxAvg(double &, double &, double &) const;
  int nobs() const;

  F90ovec ** toFortran() {return &f90ovec_;}
  const F90ovec * const * toFortran() const {return &f90ovec_;}

 private:
  F90ovec * f90ovec_;
};

}  // namespace ifs

#endif  // IFS_MODEL_OBSVEC_H_
