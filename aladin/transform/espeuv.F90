SUBROUTINE ESPEUV(YDGEOMETRY,PETPSI,PDIKHI,PSPUB,PSPVB,PU,PV,KFLSUR,KFIELD,KINP)

!**** *ESPEUV - Transform from spectral fields to winds in physical space - DM
!               ALADIN version.

!     Purpose.
!     --------

!     Compute wind from vorticity/divergence or streamfunction/
!     velocity potential.

!**   Interface.
!     ----------
!        *CALL* *ESPEUV(..)

!        Explicit arguments :
!        --------------------
!           PETPSI           : vorticity/stream function (input)
!           PDIKHI           : divergence/vel.pot.       (input)
!           PSPUB            : mean of u velocity        (input)
!           PSPVB            : mean of v velocity        (input)
!           PU               : u velocity                (output)
!           PV               : v velocity                (output)
!           KFLSUR           : first dimension of spectral arrays (input)
!           KFIELD           : Number of fields                   (input)
!           KINP             : KINP=1 - input vor/div             (input)
!                            : KINP=2 - input psi/kai

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals. EINV_TRANS - inverse transform (TRANS lib)
!     ----------

!     Reference.
!     ----------
!        Documentation ARPEGE

!     Author.
!     -------
!        K. Yessad (CNRM/GMAP), after SPEUV.
!        (but this routine has probably existed in the past)

!     Modifications.
!     --------------
!        Original : Oct 2005
!        A. Bogatchev 14-04-2013 MYSETV => YOMMP0
!      B. Bochenek (Apr 2015): Phasing: update
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYSETV, NPRTRV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PETPSI(KFLSUR,YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIKHI(KFLSUR,YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPUB(KFIELD) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPVB(KFIELD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU(YDGEOMETRY%YRGEM%NGPTOT,KFIELD) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PV(YDGEOMETRY%YRGEM%NGPTOT,KFIELD) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KINP 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZETPSI(KFLSUR,YDGEOMETRY%YRDIM%NSPEC2),ZDIKHI(KFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZUV(YDGEOMETRY%YRGEM%NGPTOT,2*KFIELD,1)

INTEGER(KIND=JPIM) :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER(KIND=JPIM) :: INUMLF(NPRTRV),IVSETUV(KFIELD)
INTEGER(KIND=JPIM) :: JROCB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_trans.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPEUV',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NRESOL=>YDGEOMETRY%YRDIM%NRESOL )

!     ------------------------------------------------------------------

!  INITIALISATION

ILF = 0
IF( KFIELD == 1 )THEN
  IVSETUV(1) = NPRTRV
  IF(NPRTRV == MYSETV) THEN
    ILF = 1
  ENDIF
  IGF = 1
ELSE
  IFLDPP=KFIELD/NPRTRV
  IREST=KFIELD-IFLDPP*NPRTRV
  DO JROCB=1,NPRTRV
    IF( JROCB <= IREST )THEN
      INUMLF(JROCB)=IFLDPP+1
    ELSE
      INUMLF(JROCB)=IFLDPP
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

!     PREPARE THE FIELDS AND RESOLVE EQ OF POISSON

IF (KINP == 1) THEN

  !    INPUT VORTICITY/DIVERGENCE.

  ZETPSI(1:ILF,1:NSPEC2)=PETPSI(1:ILF,1:NSPEC2)
  ZDIKHI(1:ILF,1:NSPEC2)=PDIKHI(1:ILF,1:NSPEC2)

ELSEIF(KINP == 2) THEN

  !    INPUT STREAMFUNCTION/VELOCITY POTENTIAL.

  WRITE(NULOUT,*) ' KINP=2 NOT YET CODED IN ESPEUV '
  CALL ABOR1(' ESPEUV : INVALID KINP ')

ELSE
  WRITE(NULOUT,*) ' PB KINP IN ESPEUV ',KINP
  CALL ABOR1(' ESPEUV : INVALID KINP ')
ENDIF

CALL EINV_TRANS(PSPVOR=ZETPSI(1:ILF,:),PSPDIV=ZDIKHI(1:ILF,:),&
 & KRESOL=NRESOL,KPROMA=NGPTOT,KVSETUV=IVSETUV(1:IGF), &
 & PGP=ZUV,PMEANU=PSPUB,PMEANV=PSPVB)

PU(1:NGPTOT,1:KFIELD) = ZUV(1:NGPTOT,1:KFIELD,1)
PV(1:NGPTOT,1:KFIELD) = ZUV(1:NGPTOT,KFIELD+1:2*KFIELD,1)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPEUV',1,ZHOOK_HANDLE)
END SUBROUTINE ESPEUV
