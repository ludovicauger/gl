SUBROUTINE MVTENDAD(PVOR,PDIV,PT,PSP)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFTHER   ,NTPEC2
USE YOMSPTT  , ONLY : SPTVOR   ,SPTDIV   ,SPTT     ,SPTSP
USE YOMLAP   , ONLY : NATM0
USE YOMMP    , ONLY : MYSETW   ,NPROCM

#ifdef DOC

!**** *MVTENDAD* - COPYING SPECTRAL TENDENCIES WHEN NTMAX > NSMAX .

!     PURPOSE.   TO COPY SPECTRAL TENDENCIES IN CASE OF STRETCHING
!     --------    (USED IN NONLINEAR NORMAL MODE INITIALIZATION)

!**   INTERFACE.
!     ----------
!        *CALL* *MVTENDAD(PVOR,PDIV,PT,PSP)*

!        EXPLICIT ARGUMENTS :  PVOR : ARRAY RECEIVING SPTVOR
!        --------------------  PDIV : ..... ......... SPTDIV
!                              PT   : ..... ......... SPTT
!                              PSP  : ..... ......... SPTSP

!        IMPLICIT ARGUMENTS :  YOMSPT (SPTVOR,SPTDIV,SPTT,SPTSP)
!        --------------------  (spectral tendencies)

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        D. Giard  * METEO-FRANCE *

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-04-05
!        D. GIARD : 93-05-13  tendencies up to NSMAX+1 for vor,div
!      L. ISAKSEN : 95-06-06  Reordering of spectral arrays
!      L. ISAKSEN : 96-02-20  NFLEV --> NFLEVL, cleaning
!***********************************************************************
#endif

IMPLICIT NONE


REAL_B :: PVOR(NFLEVL,NTPEC2), PDIV(NFLEVL,NTPEC2), PT(NFLEVL,NTPEC2)
REAL_B :: PSP(NTPEC2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, JK


!*  3. Reset vorticity and divergence for n<=NSMAX+1 , m<=NSMAX
!      (Nothing to do)

!*  2. From m=0 to NTMAX and n=m to NTMAX

DO J=1,NTPEC2
  SPTSP(J)= SPTSP(J) + PSP(J)
  PSP(J)= _ZERO_
ENDDO
DO JK=1,NFLEVL
  DO J=1,NTPEC2
    SPTVOR(JK,J)= SPTVOR(JK,J) + PVOR(JK,J)
    PVOR(JK,J)= _ZERO_
    SPTDIV(JK,J)= SPTDIV(JK,J) + PDIV(JK,J)
    PDIV(JK,J)= _ZERO_
    IF (NFTHER >= 1) THEN
      SPTT(JK,J)= SPTT(JK,J) + PT(JK,J)
      PT(JK,J)= _ZERO_
    ENDIF
  ENDDO
ENDDO

!*  1. vor=div=0 for m=n=0

IF (MYSETW == NPROCM(0)) THEN
  DO JK=1,NFLEVL
    SPTVOR(JK,NATM0(0))=_ZERO_
    SPTDIV(JK,NATM0(0))=_ZERO_
  ENDDO
ENDIF

RETURN
END SUBROUTINE MVTENDAD
