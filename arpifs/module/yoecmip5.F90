MODULE YOECMIP5

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*     *YOECMIP5* CMIP5-RECOMMENDED FORCING
!     ------------------------------------------------------------------

!     Shuting Yang  EC-Earth 9/02/2010 (after YOEOZOC)
!     Hans Hersbach  9/08/2010 , to be used for AMIP runs as well

!     ----------------------------------------------------------------

INTEGER(KIND=JPIM),PARAMETER :: NLON1=72
INTEGER(KIND=JPIM),PARAMETER :: NLAT1=37
INTEGER(KIND=JPIM),PARAMETER :: NLV1=24
INTEGER(KIND=JPIM),PARAMETER :: NMONTH1=14

! NRCP   21st CENTURY RCP FOR CMIP5 (1=RCP 3-PD, 2=RCP 4.5, 3=RCP 6.0, 4=RCP 8.5)
INTEGER(KIND=JPIM) :: NRCP

! Ozone
LOGICAL :: LEO3VAR

REAL(KIND=JPRB) :: RSINC1(NLAT1)
REAL(KIND=JPRB) :: ROZT1(NLON1,NLAT1,0:NLV1+1)
REAL(KIND=JPRB) :: RPROC1(0:NLV1+1)
REAL(KIND=JPRB) :: RLATCLI(NLAT1)
REAL(KIND=JPRB) :: RLONCLI(NLON1)

CHARACTER (LEN = 260) ::  CO3DATADIR
CHARACTER (LEN =  40) ::  CO3DATAFIL

! Greenhouse Gases
LOGICAL :: LGHGCMIP5
CHARACTER (LEN = 260) ::  GHGDATADIR

! Aerosols

END MODULE YOECMIP5
