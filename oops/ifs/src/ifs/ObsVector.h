#ifndef IFS_OBSVEC_H_
#define IFS_OBSVEC_H_

#include "ifs/IfsFortran.h"
#include "util/ObjectCounter.h"

namespace ifs {
  class ObsSpaceODB;

/// ObsVector class to handle vectors in observation space.

class ObsVector : private util::ObjectCounter<ObsVector> {
 public:
  static const std::string classname() {return "ifs::ObsVector";}

  explicit ObsVector(const ObsSpaceODB &);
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
  double rms() const;

  unsigned int size() const;

  F90ovec ** toFortran() {return &f90ovec_;}
  const F90ovec * const * toFortran() const {return &f90ovec_;}

  friend std::ostream & operator<< (std::ostream & os, const ObsVector & ov) {
    ov.print(os); return os;
  }

// I/O
  void read(const std::string &);
  void save(const std::string &) const;

 private:
  void print(std::ostream &) const;

  F90ovec * f90ovec_;
  const ObsSpaceODB & odb_;
};

}  // namespace ifs

#endif  // IFS_OBSVEC_H_
