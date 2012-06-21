// == POSTODB.ddl ==

// 
// === Global $-variables ===
//

#include "mdi.h"
#include "obstype.h"
#include "varno.h"
#include "sensor.h"

SET $maxchan = 20;

CREATE TYPE channel_presence_t AS (
  chan[1:$maxchan] bit1,
);

CREATE TYPE pressure_presence_t AS (
  pmsl bit1,
  p1000hpa bit1,
  p925hpa bit1,
  p850hpa bit1,
  p700hpa bit1,
  p500hpa bit1,
  p400hpa bit1,
  p300hpa bit1,
  p250hpa bit1,
  p200hpa bit1,
  p150hpa bit1,
  p100hpa bit1,
  p70hpa bit1,
  p50hpa bit1,
  p30hpa bit1,
  p20hpa bit1,
  p10hpa bit1,
  p5hpa bit1,
  p2hpa bit1,
);

CREATE TYPE ozone_pressure_presence_t AS (
  p12hpa bit1,
  p99hpa bit1,
  p198hpa bit1,
  p396hpa bit1,
  p792hpa bit1,
  p1583hpa bit1,
);

CREATE TYPE day_t AS (
  day1 bit1,
  day2 bit1,
  day3 bit1,
  day4 bit1,
  day5 bit1,
  day6 bit1,
  day7 bit1,
  day8 bit1,
  day9 bit1,
  day10 bit1,
  day11 bit1,
  day12 bit1,
  day13 bit1,
  day14 bit1,
  day15 bit1,
  day16 bit1,
  day17 bit1,
  day18 bit1,
  day19 bit1,
  day20 bit1,
  day21 bit1,
  day22 bit1,
  day23 bit1,
  day24 bit1,
  day25 bit1,
  day26 bit1,
  day27 bit1,
  day28 bit1,
  day29 bit1,
  day30 bit1,
  day31 bit1,
);


CREATE TABLE desc AS (
grpname string,   // Satellite sensor mnemonic ('HIRS','MSU', ..., 'VTPR1', 'METEOSAT')

utc uchar,
month uchar,
year ushort,

day_mask day_t,

varname string,   // variable mnemonic ('T','U','V','TB','PS','Z','Q', ...)
varno ushort ,    // VARIABLE NUMBER

obstype short ,  // OBSERVATION TYPE
codetype short , // CODE TYPE
sensor short ,   // SATELLITE SENSOR NUMBER

total_numobs uint,

grid_type uchar,
inc_degrees real8,
inc_km real8,

min_press_chan pk9int,
max_press_chan pk9int,

total_min_obsvalue pk9real,
total_max_obsvalue pk9real,

pressure_mask pressure_presence_t,
channel_mask channel_presence_t,
ozone_pressure_mask ozone_pressure_presence_t,

hdr @LINK,
);

CREATE TABLE hdr AS ( 
boxid pk9int, // Must be the first entry

modoro real4, // Model orography; must be the second entry

lat real4 , // LATITUDE (mid box), degrees -90 .. +90
lon real4 , // LONGITUDE (mid box), degrees -180 .. +180

body @LINK , 
);


CREATE TABLE body AS (
numobs pk9int,

press pk9int , // pressure (in hPa) or channel or $mdi for surface pressures

obsvalue pk9real , // OBSERVED VARIABLE (average)

biascorr pk9real,

fg_depar pk9real , // OBSERVED MINUS FIRST GUESS VALUE (average)
sumsq_fg_depar pk9real ,

an_depar pk9real , // OBSERVED MINUS ANALYSED VALUE (average)
sumsq_an_depar pk9real ,

fg_error  pk9real, // FIRST GUESS ERROR (average)
obs_error pk9real, // OBSERVATION ERROR (average)
);
