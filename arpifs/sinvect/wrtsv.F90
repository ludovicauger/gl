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
!        A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!        O. Marsden    August 2016 Removed use of SPA3
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMVAR   , ONLY : NSIM4D, LTWLCZ, LTWGRA
USE CONTROL_VECTORS
USE VARBC_CLASS,ONLY: CLASS_VARBC

IMPLICIT NONE

!     ------------------------------------------------------------------

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to STEPO
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVEIG 
INTEGER(KIND=JPIM)  ,INTENT(IN)    :: KEIG 
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC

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
CALL CAIN(YDGEOMETRY,YDFIELDS,YD_PVEIG,YDVARBC)
LTWLCZ=.TRUE.
LTWGRA=.FALSE.
NSIM4D=KEIG
CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,"A00000000", YDVARBC)
LTWLCZ=.FALSE.

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRTSV',1,ZHOOK_HANDLE)
END SUBROUTINE WRTSV
