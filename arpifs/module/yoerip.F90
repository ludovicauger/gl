MODULE YOERIP

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Real time related variables for ECMWF radiation: updated UPDTIER and UPDTIM

!     RCODECM: COSINE OF THE DECLINATION
!     RSIDECM:   SINE OF THE DECLINATION

!     RCOVSRM: COSINE OF TRUE SOLAR TIME
!     RSIVSRM:   SINE OF TRUE SOLAR TIME

TYPE :: TERIP
REAL(KIND=JPRB) :: RCODECM
REAL(KIND=JPRB) :: RSIDECM
REAL(KIND=JPRB) :: RCOVSRM
REAL(KIND=JPRB) :: RSIVSRM
END TYPE TERIP

TYPE(TERIP), POINTER :: YRERIP => NULL()

!     ------------------------------------------------------------------
END MODULE YOERIP
