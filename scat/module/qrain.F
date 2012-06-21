
      MODULE QRAIN

!     QuikSCAT Rain Flag information

!     PARAMETERS :
!     noribitsmax   maximum # of orbits of rain info to store
      INTEGER, PARAMETER :: norbitsmax=15

!     OTHERS :
!     AER_Tb_rainflag:
      INTEGER, ALLOCATABLE :: AER_Tb_rainflag(:,:,:)
!     AER_Tb_atten:
      REAL   , ALLOCATABLE :: AER_Tb_atten(:,:,:)
!     AER_rain used flag:
      LOGICAL              :: LAER_RAIN

!     Options for rain flag
      INTEGER, PARAMETER :: IFLAG_JPL         = 0
      INTEGER, PARAMETER :: IFLAG_JPLSTRICT   = 1
      INTEGER, PARAMETER :: IFLAG_KNMI        = 2
      INTEGER, PARAMETER :: IFLAG_ECMWF       = 3 
      INTEGER            :: IRAIN_FLAG

!     JPL MP_rain_index limit:
      REAL    :: XMP_RAIN_LIMIT

!     JPL NOF_Rain_Index limit:
      INTEGER :: NOF_RAIN_LIMIT

!     JPL Tb related limits:
!     (to be defined later)

!     Counters 
!     NUMBER OF 50KM WIND VECTOR CELLS...
!     NRAIN50       FLAGGED FOR RAIN
!     NORAIN50      NOT FLAGGED FOR RAIN
!     NOCEANR50     FLAGGED FOR RAIN OVER OCEAN
!     NOCEAN50      NOT FLAGGED FOR RAIN OVER OCEAN
      INTEGER :: NRAIN50, NORAIN50, NOCEANR50, NOCEAN50

!     NUMBER OF 25KM WIND VECTOR CELLS...
!     NRAIN         FLAGGED FOR RAIN
!     NORAIN        NOT FLAGGED FOR RAIN
!     NLAND         FLAGGED FOR LAND
!     NRANGE        FLAGGED FOR OUT-OF-RANGE TB
!     NICE          FLAGGED FOR ICE
!     NMISS         FLAGGED FOR MISSING DATA (TBV=0=TBH)
!     NVONLY        FLAGGED FOR MISSING H POL
      INTEGER :: NORAIN, NRAIN, NLAND, NRANGE, NICE, NMISS, NVONLY

      END MODULE QRAIN
