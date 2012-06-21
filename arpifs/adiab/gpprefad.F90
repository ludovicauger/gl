SUBROUTINE GPPREFAD(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,&
                   &PALPH,PRESH,PRESF,&
                   &PALPH5,PRESH5,PRESF5)

!**** *GPPREFAD* - Computes half and full level pressure, adjoint

!     Purpose.
!     --------
!           Computes pressures at full model levels - adjoint.

!**   Interface.
!     ----------
!        *CALL* *GPPREFAD(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH
!                       ,PALPH,PRESH,PRESF
!                       ,PALPH5,PRESH5,PRESF5)

!        Explicit arguments :
!        --------------------
!                              KPROMA    : DIMENSIONING
!                              KSTART    : START OF THE PACKET.
!                              KPROF     : DEPTH OF WORK
!                              KFLEV     : VERT. DIMENSIONING
!                              PRESH(KPROMA,0:KFLEV) - HALF LEVEL PRESSURE
!                              PRESF(KPROMA,KFLEV)   - FULL LEVEL PRESSURE
!                              PVAH(KFLEV),PVBH(KFLEV)- VERTICAL COORDINATE
!                              PALPH (KPROMA,KFLEV)  - COEFF OF THE HYDROST
!                              PRESH(KPROF,0:KFLEV) - HALF LEVEL PRESSURE
!                              PRESF(KPROF,KFLEV)   - FULL LEVEL PRESSURE

!                              PALPH5(KPROMA,KFLEV)  - COEFF OF THE HYDROST
!                              PRESH5(KPROMA,0:KFLEV)- HALF LEVEL PRESSURE
!                              PRESF5(KPROMA,KFLEV)  - FULL LEVEL PRESSURE

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation
!                                PHk*ln(PHk) - PHk-1*ln(PHk-1)
!     Full level P: ln(PFk) = [ ------------------------------- - 1. ]
!                                        PHk - PHk-1

!     which simplifies to:  PFk = Pk+1/2 * exp(-ALPHA)

!     In case of NDLNPR=1 it becomes even simpler (no need of LAPRXP any
!     more in principle !) :
!                           PFk = Pk+1/2 * (1.-ALPHA) except at the top
!     level :
!                           PF1 = P1.5 / (2+Cv/R)

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Erik Andersson and Jean-Noel THEPAUT

!     Modifications.
!     --------------
!        Original : 92-11-23
!        Modified : 95-01-31 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!        Modified : 2000-12 by Agathe Untch: vertical finite element scheme
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LAPRXPK
USE YOMDYN   , ONLY : NDLNPR
USE YOMCST   , ONLY : RD       ,RCVD
USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VAF      ,VBF

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



REAL_B :: PALPH (KPROMA,KFLEV)
REAL_B :: PRESH(KPROMA,0:KFLEV)
REAL_B :: PRESF(KPROMA,KFLEV)
REAL_B :: PVAH(0:KFLEV),PVBH(0:KFLEV)

REAL_B :: PALPH5(KPROMA,KFLEV)
REAL_B :: PRESH5(KPROMA,0:KFLEV)
REAL_B :: PRESF5(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIRST, JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZMUL, ZTOPPRES


!     ------------------------------------------------------------------

!*       0.    Level to begin normal computations
!              ----------------------------------

! This is introduced to allow the use of GPPREFAD without the implicit
! assumption that the top level input for pressure is 0 hPa.
! This restriction is only necessary in the case of use of NDLNPR=1.

IF (NDLNPR == 1) THEN
  ZTOPPRES=0.1_JPRB
  IF(PRESH5(KSTART,0) <= ZTOPPRES)THEN
    IFIRST=2
  ELSE
    IFIRST=1
    DO JLON=KSTART,KPROF
      IF(PRESH5(JLON,0) <= ZTOPPRES)THEN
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
    DO JLEV=KFLEV,1,-1
      DO JLON=KSTART,KPROF
        PRESH(JLON,JLEV)=PRESH(JLON,JLEV)&
         &+EXP(-PALPH5(JLON,JLEV))*PRESF(JLON,JLEV)
        PALPH(JLON,JLEV)=PALPH(JLON,JLEV)&
         &-EXP(-PALPH5(JLON,JLEV))*PRESH5(JLON,JLEV)&
         &*PRESF(JLON,JLEV)
        PRESF(JLON,JLEV)=_ZERO_
      ENDDO
    ENDDO
  ELSEIF (NDLNPR == 1) THEN
    ZMUL=_ONE_/(_TWO_+RCVD/RD)
    DO JLEV=1,IFIRST-1
      DO JLON=KSTART,KPROF
        PRESH(JLON,JLEV)=PRESH(JLON,JLEV)+ZMUL*PRESF(JLON,JLEV)
        PRESF(JLON,JLEV)=_ZERO_
      ENDDO
    ENDDO
    DO JLEV=KFLEV,IFIRST,-1
      DO JLON=KSTART,KPROF
        PRESH(JLON,JLEV)=PRESH(JLON,JLEV)&
         &+(_ONE_-PALPH5(JLON,JLEV))*PRESF(JLON,JLEV)
        PALPH(JLON,JLEV)=PALPH(JLON,JLEV)-PRESH5(JLON,JLEV)*PRESF(JLON,JLEV)
        PRESF(JLON,JLEV)=_ZERO_
      ENDDO
    ENDDO
  ENDIF
ELSE
  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      PRESH(KSTART:KPROF,KFLEV)=PRESH(KSTART:KPROF,KFLEV)&
       &+VBF(JLEV)*PRESF(KSTART:KPROF,JLEV)
      PRESF(KSTART:KPROF,JLEV)=_ZERO_
    ENDDO
  ELSE
    DO JLEV=KFLEV,1,-1
      DO JLON=KSTART,KPROF
        PRESH(JLON,JLEV-1)=PRESH(JLON,JLEV-1)+_HALF_*PRESF(JLON,JLEV)
        PRESH(JLON,JLEV)=PRESH(JLON,JLEV)+_HALF_*PRESF(JLON,JLEV)
        PRESF(JLON,JLEV)=_ZERO_
      ENDDO
    ENDDO
  ENDIF
ENDIF
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPREFAD
