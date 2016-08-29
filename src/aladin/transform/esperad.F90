SUBROUTINE ESPERAD(YDGEOMETRY,KFLSUR,KFIELD,PSPEC,PREEL)

!**** *ESPERAD* -Inverse transform to Grid-point space - adjoint

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *ESPERAD(...)

!        Explicit arguments :
!        --------------------
!           KFLSUR   : first dimension of PSPEC
!           KFIELD   : number of fields to be transformed
!           PSPEC    : spectral input array
!           PREEL    : grid point output array

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        EINV_TRANSAD - adjoint of inverse transform (TRANS lib)

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!      Andras Horanyi CNRM/GMAP/EXT
!      Original : 95-08-11

!     Modifications.
!     --------------
!      C. Fischer 01-03-20 recoded routine w/r to the TA24 transform package
!                          (hopefully not a poisoned gift for Dominik)
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A.Bogatchev 15-04-2-2013 MYSETV => YOMMP0
!      B. Bochenek (Apr 2015): Phasing: update
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : MYSETV, NPRTRV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELD 
REAL(KIND=JPRB),INTENT(OUT)      :: PSPEC(KFLSUR,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB),INTENT(IN)       :: PREEL(YDGEOMETRY%YRGEM%NGPTOT,KFIELD,1)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER(KIND=JPIM) :: INUMLF(NPRTRV),IVSETSC(KFIELD)
INTEGER(KIND=JPIM) :: JROCB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_transad.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPERAD',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT, NRESOL=>YDGEOMETRY%YRDIM%NRESOL )
!     ------------------------------------------------------------------

!  INITIALISATION
ILF = 0
IF( KFIELD == 1 )THEN
  IVSETSC(1) = NPRTRV
  IF(NPRTRV == MYSETV) THEN
    ILF = 1
  ENDIF
  ISTG=2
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
    IVSETSC(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
    ISTG = ISTG+INUMLF(JROCB)
  ENDDO
ENDIF
IGF = ISTG-1

CALL EINV_TRANSAD(PSPSCALAR=PSPEC(1:ILF,:),KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF),&
 & PGP=PREEL)  

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPERAD',1,ZHOOK_HANDLE)
END SUBROUTINE ESPERAD

