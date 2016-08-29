MODULE MOD_GRID_SCREEN

USE PARKIND1, ONLY: JPIM, JPRB

INTEGER (KIND=JPIM), PARAMETER :: IOUNIT = 5  ! STDIN unit number

INTEGER (KIND=JPIM)            :: KDLEN  = 3           ! magic number for BUFR
INTEGER (KIND=JPIM), PARAMETER :: KDLEN_GPSRO    = 500 ! magic number for GPSRO BUFR  (sbh, 21-10-2010)
INTEGER (KIND=JPIM), PARAMETER :: KGPSRO_BSTYPE  = 250 ! magic number for GPSRO BUFR SUB TYPE (sbh, 21-10-2010)
INTEGER (KIND=JPIM), PARAMETER :: KGPSRO_NUM     = 38  ! Another magic number for GPSRO replication (sbh, 21-10-2010)

INTEGER (KIND=JPIM), PARAMETER :: BUFR_EOF = -1 ! end of file error in bufr routines
  
INTEGER (KIND=JPIM), PARAMETER :: IYEARMOD = 1000000
INTEGER (KIND=JPIM), PARAMETER :: IMONTHMOD = 10000
INTEGER (KIND=JPIM), PARAMETER :: IDAYMOD = 100

INTEGER (KIND=JPIM), PARAMETER :: IINSTLEN = 300 ! max expected length of BUFR filename or string array

INTEGER (KIND=JPIM), PARAMETER :: ISEARCH  = 1 ! modes of SCANBUFR operation
INTEGER (KIND=JPIM), PARAMETER :: ICOPY    = 2 ! modes of SCANBUFR operation

TYPE YLOC_INFO   ! Where to find geolocation info for an observation in the BUFR file 
  INTEGER (KIND=JPIM) :: LAT, LON, YR, MON, DAY, HR, MIN, SEC     
END TYPE 

TYPE YGEO   ! Geolocation info 
  REAL    (KIND=JPRB) :: ZLAT, ZLON
  INTEGER (KIND=JPIM) :: IYEAR, IMONTH, IDAY, IHOUR, IMINUTE, ISECOND      
END TYPE 

END MODULE 
