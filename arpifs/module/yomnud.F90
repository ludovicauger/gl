MODULE YOMNUD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------

! LNUDG  : USE OF NUDGING TERMS

! LNUDTE : nudging switch for temperature (altitude)
! LNUDSH : nudging switch for specific humidity (altitude)
! LNUDDI : nudging switch for divergence (altitude)
! LNUDVO : nudging switch for vorticity (altitude)
! LNUDSV : nudging switch for scalar variables (altitude)
! LNUDLP : nudging switch for log(surf pressure)
! LNUDST : nudging switch for surface temperature
! LNUDSM : nudging switch for surface moisture
! LNUDRM : nudging switch for root moisture
! LNUDSD : nudging switch for snow depth

! NFNUDG : number of analysis time steps in memory
! NTNUDG : first vertical level where nudging is active

! XNUDTE : nudging coefficient for temperature (altitude)
! XNUDSH : nudging coefficient for specific humidity (altitude)
! XNUDDI : nudging coefficient for divergence (altitude)
! XNUDVO : nudging coefficient for vorticity (altitude)
! XNUDSV : nudging coefficient for scalar variables (altitude)
! XNUDLP : nudging coefficient for log(surf pressure)
! XNUDST : nudging coefficient for surface temperature
! XNUDSM : nudging coefficient for surface moisture
! XNUDRM : nudging coefficient for root moisture
! XNUDSD : nudging coefficient for snow depth

INTEGER(KIND=JPIM) :: NFNUDG
INTEGER(KIND=JPIM) :: NTNUDG
LOGICAL :: LNUDG
LOGICAL :: LNUDDI
LOGICAL :: LNUDLP
LOGICAL :: LNUDRM
LOGICAL :: LNUDSD
LOGICAL :: LNUDSH
LOGICAL :: LNUDSM
LOGICAL :: LNUDST
LOGICAL :: LNUDSV
LOGICAL :: LNUDTE
LOGICAL :: LNUDVO
REAL(KIND=JPRB) :: XNUDDI
REAL(KIND=JPRB) :: XNUDLP
REAL(KIND=JPRB) :: XNUDRM
REAL(KIND=JPRB) :: XNUDSD
REAL(KIND=JPRB) :: XNUDSH
REAL(KIND=JPRB) :: XNUDSM
REAL(KIND=JPRB) :: XNUDST
REAL(KIND=JPRB) :: XNUDSV
REAL(KIND=JPRB) :: XNUDTE
REAL(KIND=JPRB) :: XNUDVO
END MODULE YOMNUD
