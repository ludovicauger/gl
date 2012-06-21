      MODULE parconst

      implicit none

c..   Belongs to OBSORT
c     (Sami Saarinen 22/9/1997)

      integer, parameter :: MAXFILENAME_LEN = 255
      integer, parameter :: MIN_MSGLEN = 1024
      integer, parameter :: MAXTIME_SLOTS = 25
      integer, parameter :: MAXFILES = 100
      integer, parameter :: min_obstype =  1
c     integer, parameter :: max_obstype = 10
c--   The following is more portable; taken from parcma.h
c     integer, parameter :: max_obstype = JPMXOTP
      integer, parameter :: min_obstype_bufr =   1
      integer, parameter :: max_obstype_bufr = 255
      integer, parameter :: thousand        =      1000
      integer, parameter :: ten_thousand    =     10000
      integer, parameter :: one_million     =   1000000
      integer, parameter :: hundred_million = 100000000
      integer, parameter :: jp_bignum       = 2147483647 ! 2^31 - 1
      integer, parameter :: MAXWT           = 512
      integer, parameter :: MAXWTMETH       = 199
c--   integer, parameter :: DEFWTMETHOD     = 100
      integer, parameter :: DEFWTMETHOD     = 0
c     integer, parameter :: max_ddrs        = 2
      integer, parameter :: NW_lat = 1
      integer, parameter :: NW_lon = 2
      integer, parameter :: SE_lat = 3
      integer, parameter :: SE_lon = 4

      END MODULE parconst
