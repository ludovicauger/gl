
#include "ifs/GomData.h"

#include <iostream>

#include "ifs/FieldsIFS.h"
#include "ifs/IfsFortran.h"
#include "ifs/IncrementIFS.h"
#include "ifs/ObsSpaceODB.h"
#include "ifs/StateIFS.h"
#include "ifs/VariablesIFS.h"
#include "util/DateTime.h"

namespace ifs {

// -----------------------------------------------------------------------------

GomData::GomData(const ObsSpaceODB & odb, const VariablesIFS & var,
                 const IncrementIFS & dx)
  : goms_(0), odb_(odb), var_(var)
{
  ifs_gom_create_f90(goms_, odb_.toFortran(), var_.toFortran(), dx.toFortran());
}

// -----------------------------------------------------------------------------

GomData::GomData(const ObsSpaceODB & odb, const VariablesIFS & var,
                 const StateIFS & xx)
  : goms_(0), odb_(odb), var_(var)
{
  ifs_gom_create_f90(goms_, odb_.toFortran(), var_.toFortran(), xx.toFortran());
}

// -----------------------------------------------------------------------------

GomData::~GomData() {
  ifs_gom_delete_f90(goms_);
}

// -----------------------------------------------------------------------------

void GomData::zero() {
  ifs_gom_zero_f90(goms_);
}

// -----------------------------------------------------------------------------
void GomData::randomize() {
  ifs_gom_random_f90(goms_);
}

// -----------------------------------------------------------------------------

double GomData::dot_product_with(const GomData & other) const {
  double zz;
  ifs_gom_dotprod_f90(goms_, other.toFortran(), zz);
  return zz;
}

// -----------------------------------------------------------------------------

void GomData::print(std::ostream &) const {
// Need something here
}

// -----------------------------------------------------------------------------

}   // namespace ifs
