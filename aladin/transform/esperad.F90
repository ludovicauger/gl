SUBROUTINE ESPERAD(KFLSUR,KFIELD,PSPEC,PREEL)

!**** *ESPERAD* -Inverse transform to Grid-point space - adjoint

!     Purpose.
!     --------
!     Transform from Spectral space to grid-point space.

!**   Interface.
!     ----------
!        *CALL* *ESPERAD((KFLSUR,KFIELD,PSPEC,PREEL)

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
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-13 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on ESPEREESM)
!        Modified : 98-07-22 P. Le Moigne (use NDSUR1 for extra longitudes)
!        C. Fischer 01-03-20 recoded routine w/r to the TA24 transform package
!                            (hopefully not a poisoned gift for Dominik)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2 
USE YOMCT0   , ONLY : NPRTRV
USE YOMGEM   , ONLY : NGPTOT
USE YOMMP    , ONLY : MYSETV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KFLSUR


REAL_B :: PSPEC(KFLSUR,NSPEC2)
REAL_B :: PREEL(NGPTOT,KFIELD,1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER_M :: INUMLF(NPRTRV),IVSETSC(KFIELD)
INTEGER_M :: JROCB

!     LOCAL LOGICAL SCALARS


INTERFACE
#include "einv_transad.h"
END INTERFACE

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

CALL EINV_TRANSAD(PSPSCALAR=PSPEC(1:ILF,:),KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF),&
 &PGP=PREEL)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ESPERAD

