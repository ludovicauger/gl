SUBROUTINE GPPREF(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PALPH,PRESH,PRESF)

!**** *GPPREF* - Computes full level pressure

!     Purpose.
!     --------
!           Computes pressures at half and full model levels.

!**   Interface.
!     ----------
!        *CALL* *GPPREF(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH,PRESF)

!        Explicit arguments :
!        --------------------
!                              KPROMA :  dimensioning
!                              KSTART :  start of work
!                              KPROF  :  depth of work
!                              KFLEV     : vert. dimensioning
!                              PALPH (KPROMA,KFLEV)  - COEFF OF THE HYDROST
!                              PRESH(KPROMA,0:KFLEV) - HALF LEVEL PRESSURE
!                              PRESF(KPROMA,KFLEV)   - FULL LEVEL PRESSURE
!                              PVAH(KFLEV),PVBH(KFLEV)- vertical coordinate
!        Implicit arguments :  NONE.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!                                PHk*ln(PHk) - PHk-1*ln(PHk-1)
!     Full level P: ln(PFk) = [ ------------------------------- - 1. ]
!                                        PHk - PHk-1


!     which simplifies to:  PFk = Pk+1/2 * exp(-ALPHA)

!     In case of NDLNPR=1 it becomes even simpler (no need of LAPRXP any
!     more in principle !) :
!                           PFk = Pk+1/2 * (1.-ALPHA) except at the top
!     level :
!                           PF1 = P1.5 / (2+Cv/R)

!     Author.
!     -------
!        Erik Andersson, Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-11-23
!        Modified : 95-01-31 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : LAPRXPK
USE YOMDYN   , ONLY : NDLNPR
USE YOMCST   , ONLY : RD       ,RCVD
USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VDELB   ,VETAH,  VDELA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



REAL_B :: PRESH(KPROMA,0:KFLEV)
REAL_B :: PRESF(KPROMA,KFLEV)
REAL_B :: PVAH(0:KFLEV),PVBH(0:KFLEV)
REAL_B :: PALPH (KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIRST, JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZMUL, ZTOPPRES

!     LOCAL REAL ARRAYS
REAL_B :: ZPRESF(KPROMA,KFLEV+1),ZDELP(KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       0.    Level to begin normal computations
!              ----------------------------------

! This is introduced to allow the use of GPPREF without the implicit
! assumption that the top level input for pressure is 0 hPa.
! This restriction is only necessary in the case of use of NDLNPR=1.

IF (NDLNPR == 1) THEN
  ZTOPPRES=0.1_JPRB
  IF(PRESH(KSTART,0) <= ZTOPPRES)THEN
    IFIRST=2
  ELSE
    IFIRST=1
    DO JLON=KSTART,KPROF
      IF(PRESH(JLON,0) <= ZTOPPRES)THEN
        IFIRST=2
        GOTO 11
      ENDIF
    ENDDO
    11 CONTINUE
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       2.    COMPUTES FULL LEVEL PRESSURES.
!              ------------------------------

IF (.NOT.LAPRXPK) THEN
  IF (NDLNPR == 0) THEN
    DO JLEV=1,KFLEV
      DO JLON=KSTART,KPROF
        PRESF(JLON,JLEV)=EXP(-PALPH(JLON,JLEV))*PRESH(JLON,JLEV)
      ENDDO
    ENDDO
  ELSEIF (NDLNPR == 1) THEN
    DO JLEV=IFIRST,KFLEV
      DO JLON=KSTART,KPROF
        PRESF(JLON,JLEV)=(_ONE_-PALPH(JLON,JLEV))*PRESH(JLON,JLEV)
      ENDDO
    ENDDO
    ZMUL=_ONE_/(_TWO_+RCVD/RD)
    DO JLEV=1,IFIRST-1
      DO JLON=KSTART,KPROF
        PRESF(JLON,JLEV)=PRESH(JLON,JLEV)*ZMUL
      ENDDO
    ENDDO
  ENDIF
ELSE
  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      ZDELP(KSTART:KPROF,JLEV)=(VDELB(JLEV)*PRESH(KSTART:KPROF,KFLEV) +&
        &VDELA(JLEV))/(VETAH(JLEV)-VETAH(JLEV-1))
    ENDDO
    CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZDELP,ZPRESF,0)
    DO JLEV=1,KFLEV
      PRESF(KSTART:KPROF,JLEV)=ZPRESF(KSTART:KPROF,JLEV)
    ENDDO
  ELSE
    DO JLEV=1,KFLEV
      DO JLON=KSTART,KPROF
        PRESF(JLON,JLEV)=(PRESH(JLON,JLEV-1)+PRESH(JLON,JLEV))*_HALF_
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPREF
