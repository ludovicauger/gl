SUBROUTINE GPPREAD(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,&
                   &PRESH,PRESF,&
                   &PRESH5,PRESF5)

!**** *GPPREAD* - Computes half and full level pressure, adjoint

!     Purpose.
!     --------
!           Computes pressures at half and full model levels - adjoint.

!**   Interface.
!     ----------
!        *CALL* *GPPREAD(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH
!                       ,PRESH,PRESF
!                       ,PRESH5,PRESF5)

!        Explicit arguments :
!        --------------------
!                              KPROMA    : DIMENSIONING
!                              KSTART    : START OF THE PACKET.
!                              KPROF     : DEPTH OF WORK
!                              KFLEV     : VERT. DIMENSIONING
!                              PRESH(KPROMA,0:KFLEV) - HALF LEVEL PRESSURE
!                              PRESF(KPROMA,KFLEV)   - FULL LEVEL PRESSURE
!                              PVAH(KFLEV),PVBH(KFLEV)- VERTICAL COORDINATE
!                              PRESH(KPROF,0:KFLEV) - HALF LEVEL PRESSURE
!                              PRESF(KPROF,KFLEV)   - FULL LEVEL PRESSURE

!                              PRESH5(KPROMA,0:KFLEV)- HALF LEVEL PRESSURE
!                              PRESF5(KPROMA,KFLEV)  - FULL LEVEL PRESSURE

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation
!     Half level P:     PHk = Ak + Bk * Ps

!                                PHk*ln(PHk) - PHk-1*ln(PHk-1)
!     Full level P: ln(PFk) = [ ------------------------------- - 1. ]
!                                        PHk - PHk-1


!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : 89-12-12
!        J.N Thepaut: 92-04-08 . loop indexes (IO scheme)
!     Erik Andersson  920326: Altered computation of full level pressure
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LAPRXPK


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



REAL_B :: PRESH(KPROMA,0:KFLEV)
REAL_B :: PRESF(KPROMA,KFLEV)
REAL_B :: PVAH(0:KFLEV),PVBH(0:KFLEV)
REAL_B :: ZLNPH(KPROMA,0:KFLEV)

REAL_B :: PRESH5(KPROMA,0:KFLEV)
REAL_B :: PRESF5(KPROMA,KFLEV)
REAL_B :: ZLNPH5(KPROMA,0:KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON

!     LOCAL REAL SCALARS
REAL_B :: ZLNPF, ZLNPF5


IF (.NOT.LAPRXPK) THEN
  DO JLEV=0,KFLEV
    DO JLON=KSTART,KPROF
      ZLNPH5(JLON,JLEV)=LOG(MAX(PRESH5(JLON,JLEV),0.1_JPRB))
    ENDDO
  ENDDO

  DO JLEV=0,KFLEV
    DO JLON=KSTART,KPROF
      ZLNPH(JLON,JLEV)=_ZERO_
    ENDDO
  ENDDO
ENDIF
!     ------------------------------------------------------------------

!*       2.    COMPUTES FULL LEVEL PRESSURES.
!              ------------------------------

IF (.NOT.LAPRXPK) THEN
  DO JLEV=KFLEV,1,-1
    DO JLON=KSTART,KPROF
      ZLNPF5=(PRESH5(JLON,JLEV)*ZLNPH5(JLON,JLEV)&
       &-PRESH5(JLON,JLEV-1)*ZLNPH5(JLON,JLEV-1))&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))&
       &-_ONE_

      ZLNPF=_ZERO_
      ZLNPF=ZLNPF+EXP(ZLNPF5)*PRESF(JLON,JLEV)

      PRESH(JLON,JLEV)=PRESH(JLON,JLEV)&
       &+(ZLNPH5(JLON,JLEV)&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))&
       &-(PRESH5(JLON,JLEV)*ZLNPH5(JLON,JLEV)&
       &-PRESH5(JLON,JLEV-1)*ZLNPH5(JLON,JLEV-1))&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))**2)*ZLNPF

      ZLNPH(JLON,JLEV)=ZLNPH(JLON,JLEV)&
       &+PRESH5(JLON,JLEV)&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))*ZLNPF

      PRESH(JLON,JLEV-1)=PRESH(JLON,JLEV-1)&
       &+(-ZLNPH5(JLON,JLEV-1)&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))&
       &+(PRESH5(JLON,JLEV)*ZLNPH5(JLON,JLEV)&
       &-PRESH5(JLON,JLEV-1)*ZLNPH5(JLON,JLEV-1))&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))**2)*ZLNPF

      ZLNPH(JLON,JLEV-1)=ZLNPH(JLON,JLEV-1)&
       &-PRESH5(JLON,JLEV-1)&
       &/(PRESH5(JLON,JLEV)-PRESH5(JLON,JLEV-1))*ZLNPF

      PRESF(JLON,JLEV)=_ZERO_
    ENDDO
  ENDDO

  DO JLEV=0,KFLEV
    DO JLON=KSTART,KPROF
      IF(PRESH5(JLON,JLEV) >= 0.1_JPRB) THEN
        PRESH(JLON,JLEV)=PRESH(JLON,JLEV)+ZLNPH(JLON,JLEV)/PRESH5(JLON,JLEV)
      ELSE
        PRESH(JLON,JLEV)=PRESH(JLON,JLEV)+_ZERO_
      ENDIF
    ENDDO
  ENDDO

ELSE
  DO JLEV=KFLEV,1,-1
    DO JLON=KSTART,KPROF
      PRESH(JLON,JLEV-1)=PRESH(JLON,JLEV-1)+_HALF_*PRESF(JLON,JLEV)
      PRESH(JLON,JLEV)=PRESH(JLON,JLEV)+_HALF_*PRESF(JLON,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PRESSURES.
!              ------------------------------


DO JLEV=0,KFLEV-1
  DO JLON=KSTART,KPROF
    PRESH(JLON,KFLEV)=PRESH(JLON,KFLEV)+PVBH(JLEV)*PRESH(JLON,JLEV)
    PRESH(JLON,JLEV)=_ZERO_
  ENDDO
ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPREAD
