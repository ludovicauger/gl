module bufr_ee_code_tables
  !  #[ Documentation
  !
  ! a module to define code and flag tables used by the ADM
  ! Aeolus BUFR templates (L1B, L2B and L2C)
  !
  ! NOTE: these will be defined in table C, but since this generating,
  ! and reading of this table is not yet implemented, we use these
  ! hardcoded constants for now.
  !
  ! Written by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 06-Aug-2009 J. de Kloe  Initial version
  ! 11-Aug-2009 J. de Kloe  Added some L2B specific flag tables
  ! 11-Jun-2015 J. de Kloe  update to changed template
  ! 06-Aug-2015 J. de Kloe  update to changed template
  !
  !  #]
  !  #[ Parameter definitions (code tables)
  implicit none

  ! from CODE TABLE 001007 (satellite id)
  integer, parameter :: BCODE_SATID      =  600 ! or 48 ADM?
  ! from CODE TABLE 002019 (instrument id sat. instruments)
  integer, parameter :: BCODE_INSTRUMENT =  130 ! ALADIN
  ! from CODE TABLE 001033 (originating center; see also below)
  integer, parameter :: BCODE_CENTRE     =   98 ! ECMWF
  ! from CODE TABLE 001034 (originating subcenter)
  integer, parameter :: BCODE_SUBCENTRE  =    0 ! L2B processing facility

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

  ! receiver channel [CODE TABLE 005237]
  integer, parameter :: BCODE_CHANNEL_MIE       =   0 ! mie
  integer, parameter :: BCODE_CHANNEL_RAY       =   1 ! rayleigh
  ! the tables for the current L2B template only reserve 2 bits for
  ! this descriptor, so the next 2 cannot be used
  ! (but we probably will not need them anyway, unless we decide
  !  to activate L1B encoding again)
  integer, parameter :: BCODE_CHANNEL_RAY_A     =   2 ! rayleigh A
  integer, parameter :: BCODE_CHANNEL_RAY_B     =   3 ! rayleigh B

  ! significance statistics
  integer, parameter :: BCODE_STATISTIC_STDEV   =  10 ! stdev

  ! id of originating/generating center: CODE TABLE 001033
  ! items used from this table (only 3 out of 234 possibilities):
  integer, parameter :: ORIG_CENTRE_KNMI  = 33
  integer, parameter :: ORIG_CENTRE_ESA   = 97
  integer, parameter :: ORIG_CENTRE_ECMWF = 98

  ! id of originating/generating subcenter: CODE TABLE 001034
  ! items used from this table (only 1 out of 178 possibilities):
  integer, parameter :: ORIG_SUBCENTRE_KNMI  = 33
  
  ! ADM L2B bin classification flag [CODE TABLE 040036]
  ! (we may decide to only use clear/cloud from this one)
  integer, parameter :: L2B_CLASS_CLEAR             =   0 ! no bits set
  integer, parameter :: L2B_CLASS_CLOUD             =   1 ! bit 0 set
  ! the next definitions are not (yet) part of our WMO template proposal
  integer, parameter :: L2B_CLASS_CLOUD_ABOVE       =   2 ! bit 1 set
  integer, parameter :: L2B_CLASS_MAYBE_CLOUD       =   4 ! bit 2 set
  integer, parameter :: L2B_CLASS_AEROSOL           =   8 ! bit 3 set
  integer, parameter :: L2B_CLASS_PRECIPITATION     =  16 ! bit 4 set
  integer, parameter :: L2B_CLASS_NO_EXTINCTION     =  32 ! bit 5 set
  integer, parameter :: L2B_CLASS_UNKNOWN_SCATTERER =  64 ! bit 6 set
  integer, parameter :: L2B_CLASS_BROKEN_CLOUDS     = 128 ! bit 7 set

  ! ADM L2B wind validity code [CODE TABLE 025187]
  integer, parameter :: L2B_WIND_VALID      = 0
  integer, parameter :: L2B_WIND_INVALID    = 1

  ! ADM L2B background flag [no longer used]
  !integer, parameter :: L2B_NO_BACKGROUND   = 0 ! no bits set
  !integer, parameter :: L2B_HIGH_BACKGROUND = 1 ! bit 0 set

  ! ADM L2B Coordinate significance [CODE TABLE 008091]
  integer, parameter :: L2B_COORD_SAT_COORD     = 0 !  Satellite coordinates
  integer, parameter :: L2B_COORD_OBS_COORD     = 1 !  Observations coordinates
  integer, parameter :: L2B_COORD_START_OF_OBS  = 2 !  Start of observation
  integer, parameter :: L2B_COORD_END_OF_OBS    = 3 !  End of observation
  integer, parameter :: L2B_COORD_HCOG_OF_OBS   = 4 !  Centre of gravity of obs.
  integer, parameter :: L2B_COORD_VCOG_OF_OBS   = 5 !  Vertical CoG of obs.
  integer, parameter :: L2B_COORD_TOP_OF_OBS    = 6 !  Top of the observation
  integer, parameter :: L2B_COORD_BOTTOM_OF_OBS = 7 !  Bottom of the observation
  ! 8-254    Reserved
  integer, parameter :: L2B_COORD_Missing       = 255 ! Missing value
  
  !  #]
end module bufr_ee_code_tables
