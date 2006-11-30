MODULE parconst


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARCMA, ONLY : JPXTSL

IMPLICIT NONE


!..   Belongs to OBSORT
!     (Sami Saarinen 22/9/1997)

INTEGER(KIND=JPIM), parameter :: MAXFILENAME_LEN = 255
INTEGER(KIND=JPIM), parameter :: MIN_MSGLEN = 1024
INTEGER(KIND=JPIM), parameter :: MAXTIME_SLOTS = JPXTSL
INTEGER(KIND=JPIM), parameter :: MAXFILES = 100
INTEGER(KIND=JPIM), parameter :: min_obstype =  1
!     integer, parameter :: max_obstype = 10
!--   The following is more portable; taken from parcma.h
!     integer, parameter :: max_obstype = JPMXOTP
INTEGER(KIND=JPIM), parameter :: min_obstype_bufr =   1
INTEGER(KIND=JPIM), parameter :: max_obstype_bufr = 255
INTEGER(KIND=JPIM), parameter :: thousand        =      1000
INTEGER(KIND=JPIM), parameter :: ten_thousand    =     10000
INTEGER(KIND=JPIM), parameter :: one_million     =   1000000
INTEGER(KIND=JPIM), parameter :: hundred_million = 100000000
INTEGER(KIND=JPIM), parameter :: jp_bignum       = 2147483647 ! 2^31 - 1
INTEGER(KIND=JPIM), parameter :: MAXWT           = 512
INTEGER(KIND=JPIM), parameter :: MAXWTMETH       = 999
!--   integer, parameter :: DEFWTMETHOD     = 100
INTEGER(KIND=JPIM), parameter :: DEFWTMETHOD     = 0
!     integer, parameter :: max_ddrs        = 2
INTEGER(KIND=JPIM), parameter :: NW_lat = 1
INTEGER(KIND=JPIM), parameter :: NW_lon = 2
INTEGER(KIND=JPIM), parameter :: SE_lat = 3
INTEGER(KIND=JPIM), parameter :: SE_lon = 4

END MODULE parconst
