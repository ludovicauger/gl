SUBROUTINE EUVSPE(PSPVOR,PSPDIV,PU,PV,KFLSUR,KFIELD,PSPU,PSPV)

!**** *EUVSPE - Compute spectral vorticity and divergence from physical
!                space u and v.

!     Purpose.
!     --------
!     Compute vorticity and divergence from u and v.

!**   Interface.
!     ----------
!        *CALL* *EUVSPE(PSPVOR,PSPDIV,PU,PV,KFLSUR,KFIELD)

!        Explicit arguments :
!        --------------------
!           PSPVOR             : vorticity (output)
!           PSPDIV             : divergence (output)
!           PU                 : u velocity (input)
!           PV                 : v velocity (input)
!           KFLSUR             : first dimension of spectral arrays (input)
!           KFIELD             : Number of fields (input)
!           PSPU               : spectral U (output)
!           PSPV               : spectral V (output)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.  EDIR_TRANS - direct transform (TRANS library)
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE about spectral transforms.

!     Author.
!     -------
!        Mariano Hortal AEMET

!     Modifications.
!     --------------
!        Original : 10-04-26 Based on UVSPE
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY :     NSPEC2   
USE YOMCT0   , ONLY :    NPRTRV
USE YOMLUN   , ONLY : NULERR
USE YOMGEM   , ONLY : NGPTOT
USE YOMMP    , ONLY : MYSETV, MYPROC

IMPLICIT NONE

!     DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELD 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPVOR(KFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDIV(KFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(NGPTOT,KFIELD) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(NGPTOT,KFIELD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPU(KFLSUR*NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPV(KFLSUR*NSPEC2) 

REAL(KIND=JPRB) :: ZUV(NGPTOT,2*KFIELD,1)

INTEGER(KIND=JPIM) :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER(KIND=JPIM) :: INUMLF(NPRTRV),IVSETUV(KFIELD)
INTEGER(KIND=JPIM) :: JROCB,JLEV,JSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "edir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!*    INITIALISATION

IF (LHOOK) CALL DR_HOOK('EUVSPE',0,ZHOOK_HANDLE)
ILF = 0
IF( KFIELD == 1 )THEN
  IVSETUV(1) = NPRTRV
  IF(NPRTRV == MYSETV) THEN
    ILF = 1
  ENDIF
  IGF = 1
ELSE
  IFLDPP = KFIELD/NPRTRV
  IREST = KFIELD-IFLDPP*NPRTRV
  DO JROCB=1,NPRTRV
    IF( JROCB <= IREST )THEN
      INUMLF(JROCB) = IFLDPP+1
    ELSE
      INUMLF(JROCB) = IFLDPP
    ENDIF
  ENDDO
  ILF = INUMLF(MYSETV)
  ISTG = 1
  DO JROCB=1,NPRTRV
    IVSETUV(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
    ISTG = ISTG+INUMLF(JROCB)
  ENDDO
  IGF = ISTG-1
ENDIF

ZUV(:,1:KFIELD,1) = PU(:,:)
ZUV(:,KFIELD+1:2*KFIELD,1) = PV(:,:)
CALL EDIR_TRANS(PSPVOR=PSPVOR(1:ILF,:),PSPDIV=PSPDIV(1:ILF,:),&
 & KVSETUV=IVSETUV(1:IGF),KPROMA=NGPTOT,PGP=ZUV,PMEANU=PSPU,PMEANV=PSPV)  

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EUVSPE',1,ZHOOK_HANDLE)
END SUBROUTINE EUVSPE
