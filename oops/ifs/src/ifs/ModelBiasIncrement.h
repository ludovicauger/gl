#ifndef IFS_MODELBIASINCREMENT_H_
#define IFS_MODELBIASINCREMENT_H_

#include <iostream>

namespace eckit {
  class Configuration;
}

namespace ifs {
  class ModelBias;
  class ModelBiasCovariance;
  class GeometryIFS;

// -----------------------------------------------------------------------------

class ModelBiasIncrement {
 public:
/// Constructor, destructor
  ModelBiasIncrement(const GeometryIFS &, const eckit::Configuration &) {}
  ModelBiasIncrement(const ModelBiasIncrement &, const bool) {}
  ModelBiasIncrement(const ModelBiasIncrement &, const eckit::Configuration &) {}
  ~ModelBiasIncrement() {}

/// Linear algebra operators
  void diff(const ModelBias &, const ModelBias &) {}
  void zero() {}
  ModelBiasIncrement & operator=(const ModelBiasIncrement &) {return *this;}
  ModelBiasIncrement & operator+=(const ModelBiasIncrement &) {return *this;}
  ModelBiasIncrement & operator-=(const ModelBiasIncrement &) {return *this;}
  ModelBiasIncrement & operator*=(const double) {return *this;}
  void axpy(const double, const ModelBiasIncrement &) {}
  double dot_product_with(const ModelBiasIncrement &) const {return 0.0;}

/// I/O and diagnostics
  void read(const eckit::Configuration &) {}
  void write(const eckit::Configuration &) const {}
  double norm() const {return 0.0;}
  friend std::ostream & operator<< (std::ostream & os, const ModelBiasIncrement & inc) {
    inc.print(os); return os;
  }

// Copy constructor should not be needed. Problem with the Cray compiler???
  ModelBiasIncrement(const ModelBiasIncrement &) {}
// Copy constructor should not be needed. Problem with the Cray compiler???

 private:
  void print(std::ostream &) const {}
};

// -----------------------------------------------------------------------------

}  // namespace ifs

#endif  // IFS_MODELBIASINCREMENT_H_
