 SUBROUTINE CHEM_MOCAGE &
 &    (YGFL,KIDIA  , KFDIA , KLON, KLEV ,  &
 &     PTSTEP ,PDELP, PRS1, PRSF1, PTP,PALB, PCSZA,  PCEN ,PTENC) 

!**   DESCRIPTION 
!     ----------
!
!   MOCAGE routine for IFS chemistry 
!
!
!
!**   INTERFACE.
!     ----------
!          *CHEM_MOCAGE* IS CALLED FROM *CHEM_MAIN*.

! INPUTS:
! -------
! KIDIA :  Start of Array  
! KFDIA :  End  of Array 
! KLON  :  Length of Arrays 
! KLEV  :  Number of Levels
! PTSTEP:  Time step in seconds 
! PDELP(KLON,KLEV)             : PRESSURE DELTA in PRESSURE UNITES      (Pa)
! PRS1(KLON,0:KLEV)            : HALF-LEVEL PRESSURE           (Pa)
! PRSF1(KLON,KLEV)             : FULL-LEVEL PRESSURE           (Pa)
! PTP(KLON,KLEV)               : FULL-LEVEL TEMPERATURE (W. DYN.TEND.) (K)
! PALB(KLON)                   : Surface albedo
! PCSZA(KLON)                  : COS of Solar Zenit Angle
! PCEN(KLON,KLEV,NCHEM)        : CONCENTRATION OF TRACERS           (kg/kg)
! PTENC(KLON,KLEV,NCHEM)       : TOTAL TENDENCY OF CONCENTRATION OF TRACERS BEFORE(kg/kg s-1)


! OUTPUTS:
! -------
! PTENC  (KLON,KLEV,NCHEM)     : TENDENCY OF CONCENTRATION OF TRACERS including chemistry(kg/kg s-1)
!
! LOCAL:
! -------
!
! ZCON(KLON,KLEV,NCHEM)        : CONCENTRATION OF TRACERS           (kg/kg)
! ZTENC(KLON,KLEV,NCHEM)       : TOTAL TENDENCY OF CONCENTRATION OF TRACERS BEFORE(kg/kg s-1)
!
!     AUTHOR.
!     -------
!        JOHANNES FLEMMING  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2009-07-22




USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : TYPE_GFLD

IMPLICIT NONE

!-----------------------------------------------------------------------
!*       0.1  ARGUMENTS
!             ---------

TYPE(TYPE_GFLD)   ,INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA , KFDIA , KLON , KLEV
REAL(KIND=JPRB),INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB),INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRSF1(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PRS1(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN)    :: PTP(KLON,KLEV)   
REAL(KIND=JPRB),INTENT(OUT)   :: PTENC(KLON,KLEV,YGFL%NCHEM)
REAL(KIND=JPRB),INTENT(IN)    :: PCEN(KLON,KLEV,YGFL%NCHEM) 
REAL(KIND=JPRB),INTENT(IN)    :: PCSZA(KLON)                  
REAL(KIND=JPRB),INTENT(IN)    :: PALB(KLON)                   


! * LOCAL 
REAL(KIND=JPRB)    :: ZHOOK_HANDLE


!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
#include "abor1.intfb.h"

! chemistry scheme name - this will later alsoe come from external input

IF (LHOOK) CALL DR_HOOK('CHEM_MOCAGE',0,ZHOOK_HANDLE )
ASSOCIATE(NCHEM=>YGFL%NCHEM)
  CALL ABOR1('CHEM_MOCAGE: How did we get here?')

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CHEM_MOCAGE',1,ZHOOK_HANDLE )
END SUBROUTINE CHEM_MOCAGE 
