MODULE parconst


#include "tsmbkind.h"

USE PARCMA, ONLY : JPXTSL

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

INTEGER_M, parameter :: MAXFILENAME_LEN = 255
INTEGER_M, parameter :: MIN_MSGLEN = 1024
INTEGER_M, parameter :: MAXTIME_SLOTS = JPXTSL
INTEGER_M, parameter :: MAXFILES = 100
INTEGER_M, parameter :: min_obstype =  1
!     integer, parameter :: max_obstype = 10
!--   The following is more portable; taken from parcma.h
!     integer, parameter :: max_obstype = JPMXOTP
INTEGER_M, parameter :: min_obstype_bufr =   1
INTEGER_M, parameter :: max_obstype_bufr = 255
INTEGER_M, parameter :: thousand        =      1000
INTEGER_M, parameter :: ten_thousand    =     10000
INTEGER_M, parameter :: one_million     =   1000000
INTEGER_M, parameter :: hundred_million = 100000000
INTEGER_M, parameter :: jp_bignum       = 2147483647 ! 2^31 - 1
INTEGER_M, parameter :: MAXWT           = 512
INTEGER_M, parameter :: MAXWTMETH       = 199
!--   integer, parameter :: DEFWTMETHOD     = 100
INTEGER_M, parameter :: DEFWTMETHOD     = 0
!     integer, parameter :: max_ddrs        = 2
INTEGER_M, parameter :: NW_lat = 1
INTEGER_M, parameter :: NW_lon = 2
INTEGER_M, parameter :: SE_lat = 3
INTEGER_M, parameter :: SE_lon = 4

END MODULE parconst
