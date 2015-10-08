SUBROUTINE WRTSV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YD_PVEIG,KEIG,YDVARBC)

!**** *WRTSV*

!     Purpose.
!     --------
!           Write a SV file in FA format.

!**   Interface.
!     ----------
!        *CALL* *WRTSV*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ???                                                

!     Author.
!     -------
!        Thierry Bergot :                   *Meteo France / CNRM GMME*

!     Modifications.
!     --------------
!        Original   : 98-02    
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ, LTWGRA
USE YOMSP    , ONLY : SPA3
USE CONTROL_VECTORS
USE VARBC_CLASS,ONLY: CLASS_VARBC

IMPLICIT NONE

!     ------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)        :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVEIG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEIG 
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

REAL(KIND=JPRB) :: ZNORM
INTEGER(KIND=JPIM) :: IDUM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cain.intfb.h"
#include "scaas.intfb.h"
#include "stepo.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRTSV',0,ZHOOK_HANDLE)
IDUM=-999
WRITE(NULOUT,'('' >> Sub WRTSV <<'')')
WRITE(NULOUT,*) "wrtsv : ecriture en fic ARPEGE"
CALL SCAAS(IDUM,YD_PVEIG,YD_PVEIG,ZNORM)
WRITE(NULOUT,*) "wrtsv : norme initiale = ",ZNORM
CALL CAIN(YDGEOMETRY,YDFIELDS%YRGFL,YD_PVEIG,YDVARBC)
LTWLCZ=.TRUE.
LTWGRA=.FALSE.
NSIM4D=KEIG
CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,"A00000000", SPA3,YDVARBC)
LTWLCZ=.FALSE.

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRTSV',1,ZHOOK_HANDLE)
END SUBROUTINE WRTSV
