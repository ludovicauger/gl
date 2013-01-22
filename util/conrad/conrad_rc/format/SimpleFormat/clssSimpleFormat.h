
#ifndef i_H
#define _H

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <stdarg.h>
#include <math.h>
#include <iostream>
#include <string>


template < class MYTYPE >
class       clssSimpleFormat
{
public:

#pragma pack(push)
#pragma pack(1) 

struct header_st {
    int iwmo;
    double radar_longitude;
    double radar_latitude;
    double radar_ground_hieght;
    double radar_tower_hieght;
    double radar_w_lengh;
    double radar_beamwidth;
    float    radar_sensibility;
    float    radar_constant;
    double radar_PRF;
    double radar_puls_width;
  //--- Start time_
    int start_time_year;
    int start_time_month;
    int start_time_day;
    int start_time_hour;
    int start_time_minute;
    int start_time_second;
  //--- End time
    int end_time_year;
    int end_time_month;
    int end_time_day;
    int end_time_hour;
    int end_time_minute;
    int end_time_second;
    int number_of_sweeps;
} header;

struct data_code_st {
    float          minval;
    float          maxval;
    float          slope;
    float          offset;
    MYTYPE         mincode;
    MYTYPE         maxcode;
    MYTYPE         no_data_val;
} DBZ_code, VEL_code;

    int          *bytes_in_sweep;

struct sweep_st {
    double azimuth_min   ;
    double azimuth_max   ;
    double azimuth_step  ;
    int    number_of_rays;
    double R_min         ;
    double R_max         ;
    double R_step        ;
    int    number_of_bins;
    double elevation     ;
    int    refl_data;
    int    vel_data;
    int    size;
    int    DBZ_available;
    int    VEL_available;
    MYTYPE *DBZ_data;
    MYTYPE *VEL_data;
} *sweep;

   MYTYPE ***data;  // isweep, itype, data

#pragma pack(pop)

int Read(const char * fn);
void Write(const char * fn);

void PrintHeader();
void PrintCode();

void PrintSweeps();

};


#endif
