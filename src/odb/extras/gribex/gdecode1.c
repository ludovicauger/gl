#include "gdecode.h"
#include "gdecode1.h"

fortint IG1NUMB(gribProduct ** grib) {
  if( ecmwfLocalDefinition1Present((*grib)) )
    return g1_1_number( (*grib) );
  else
    return -999999;
}

fortdouble RG1NUMB(gribProduct ** grib) {
  return (fortdouble) IG1NUMB(grib);
}

fortint IG1TOTL(gribProduct ** grib) {
  if( ecmwfLocalDefinition1Present((*grib)) )
    return g1_1_total( (*grib) );
  else
    return -999999;
}

fortdouble RG1TOTL(gribProduct ** grib) {
  return (fortdouble) IG1TOTL(grib);
}

