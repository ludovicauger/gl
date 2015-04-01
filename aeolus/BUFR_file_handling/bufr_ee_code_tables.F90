module bufr_ee_code_tables
  !  #[ Documentation
  !
  ! a module to define code and flag tables used by the ADM
  ! Aeolus BUFR templates (L1B, L2B and L2C)
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 06-Aug-2009 J. de Kloe  Initial version
  ! 11-Aug-2009 J. de Kloe  Added some L2B specific flag tables
  !
  !  #]
  !  #[ Parameter definitions (code tables)
  implicit none

  integer, parameter :: BCODE_SATID      =  600 ! or 48 ADM?
  integer, parameter :: BCODE_INSTRUMENT =  130 ! ALADIN
  integer, parameter :: BCODE_CENTRE     =   98 ! ECMWF or: 97 ESA?
  integer, parameter :: BCODE_SUBCENTRE  =    0 ! L2B processing facility or: 98 ECMWF? 

  ! significance data section
  ! this code table defines what data section the following descroptors
  ! are describing.
  integer, parameter :: BCODE_DATA_HEA =    0 ! header
  integer, parameter :: BCODE_DATA_GEO =    1 ! geolocation
  integer, parameter :: BCODE_DATA_PCD =    2 ! product confidence
  integer, parameter :: BCODE_DATA_GWD =    3 ! ground wind detection
  integer, parameter :: BCODE_DATA_MEA =    4 ! measurement
  integer, parameter :: BCODE_DATA_US  =    5 ! useful signal
  integer, parameter :: BCODE_DATA_WV  =    6 ! wind velocity
  integer, parameter :: BCODE_DATA_CC  =    7 ! calibration and characterization
  integer, parameter :: BCODE_DATA_AMD =    8 ! auxiliary meteorological data

  ! significance position
  integer, parameter :: BCODE_POS_START_BIN    =    0 ! start point height bin
  integer, parameter :: BCODE_POS_END_BIN      =    1 ! end point height bin
  integer, parameter :: BCODE_POS_BOTTOM_BIN   =    2 ! bottom height bin
  integer, parameter :: BCODE_POS_TOP_BIN      =    3 ! top height bin
  integer, parameter :: BCODE_POS_CENTROID_BIN =    4 ! centroid height bin
  integer, parameter :: BCODE_POS_LOS_GEOID    =    5 ! intersection LOS Geoid

  ! significance time
  integer, parameter :: BCODE_TIME_VALID_START  =   0 ! start validity
  integer, parameter :: BCODE_TIME_VALID_END    =   1 ! end validity
  integer, parameter :: BCODE_TIME_LEAP_SECOND  =   2 ! occurence leap second
  integer, parameter :: BCODE_TIME_STATE_VECTOR =   3 ! state vector
  integer, parameter :: BCODE_TIME_SENSE_START  =  19 ! sensing start
  integer, parameter :: BCODE_TIME_SENSE_STOP   =  20 ! sensing stop

  integer, parameter :: BCODE_TIME_SCAN_START   =  28 ! sensing start
  integer, parameter :: BCODE_TIME_SCAN_STOP    =  29 ! sensing stop

  integer, parameter :: BCODE_TIME_DIFFERENCE   =   2 ! UTC-SAT_CLOCK

  ! receiver channel
  integer, parameter :: BCODE_CHANNEL_MIE       =   0 ! mie
  integer, parameter :: BCODE_CHANNEL_RAY       =   1 ! rayleigh
  integer, parameter :: BCODE_CHANNEL_RAY_A     =   2 ! rayleigh A
  integer, parameter :: BCODE_CHANNEL_RAY_B     =   3 ! rayleigh B

  ! significance statistics
  integer, parameter :: BCODE_STATISTIC_STDEV   =  10 ! stdev

  ! ADM L2B bin classification flag
  integer, parameter :: L2B_CLASS_CLEAR             =   0 ! no bits set
  integer, parameter :: L2B_CLASS_CLOUD_ABOVE       =   1 ! bit 0 set
  integer, parameter :: L2B_CLASS_CLOUD             =   2 ! bit 1 set
  integer, parameter :: L2B_CLASS_MAYBE_CLOUD       =   4 ! bit 2 set
  integer, parameter :: L2B_CLASS_AEROSOL           =   8 ! bit 3 set
  integer, parameter :: L2B_CLASS_PRECIPITATION     =  16 ! bit 4 set
  integer, parameter :: L2B_CLASS_NO_EXTINCTION     =  32 ! bit 5 set
  integer, parameter :: L2B_CLASS_UNKNOWN_SCATTERER =  64 ! bit 6 set
  integer, parameter :: L2B_CLASS_BROKEN_CLOUDS     = 128 ! bit 7 set

  ! ADM L2B wind validity code
  integer, parameter :: L2B_WIND_VALID      = 0
  integer, parameter :: L2B_WIND_INVALID    = 1

  ! ADM L2B background flag
  integer, parameter :: L2B_NO_BACKGROUND   = 0 ! no bits set
  integer, parameter :: L2B_HIGH_BACKGROUND = 1 ! bit 0 set

  !  #]
end module bufr_ee_code_tables
