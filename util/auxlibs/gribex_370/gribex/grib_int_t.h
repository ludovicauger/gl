#ifndef GRIB_INT_T_H
#define GRIB_INT_T_H

#ifdef INTEGER_IS_INT
typedef int grib_int_t;
#else
typedef long grib_int_t;
#endif
typedef long * JPointer;
typedef long long grib_int_64_t;

typedef double grib_real_t;

typedef unsigned char grib_octet_t;
typedef const char grib_string_t;

#endif /* End of GRIB_INT_T_H */
