SUBROUTINE EWRTSV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_PVEIG,KEIG)

!**** *EWRTSV*

!     Purpose.
!     --------
!           Write a SV file in FAld format.

!**   Interface.
!     ----------
!        *CALL* *EWRTSV*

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
!        Claude Fischer :                   *Meteo France / CNRM GMAP*
!         after routine WRTSV (CY18T3)

!     Modifications.
!     --------------
!        Original   : 98-05-13
!        Modified 02-03-13 by C. Fischer: merge ecain* into cain*
!        Modified 03-04-07 by C. Fischer: adapt to control_vector
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ, LTWGRA
USE CONTROL_VECTORS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)        :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
TYPE(MODEL)    ,INTENT(INOUT)      :: YDMODEL
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVEIG
INTEGER(KIND=JPIM),INTENT(IN)      :: KEIG 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZNORM
INTEGER(KIND=JPIM) :: IDUM

LOGICAL :: LLTWGRA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "scaas.intfb.h"
#include "stepo.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRTSV',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IDUM=-999
WRITE(NULOUT,'('' >> Sub EWRTSV <<'')')
WRITE(NULOUT,*) "EWRTSV : ecriture en fic ALADIN"
CALL SCAAS(IDUM,YD_PVEIG,YD_PVEIG,ZNORM)
WRITE(NULOUT,*) "EWRTSV : norme initiale = ",ZNORM
CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YD_PVEIG)
LTWLCZ=.TRUE.
LLTWGRA=LTWGRA
LTWGRA=.FALSE.
NSIM4D=KEIG
CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,"A00000000")
LTWLCZ=.FALSE.

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRTSV',1,ZHOOK_HANDLE)
END SUBROUTINE EWRTSV
