SUBROUTINE PRLE2AD(KM,PLEPO)

!**** *PRLE2AD* - Prepare Legendre polonomials for direct transform.

!     Purpose.
!     --------
!        Copy the the Legendre polynomials for
!     specific zonal wavenumber M to work arrays. Multiply by
!     Gaussian weights for use in direct transforms.

!**   Interface.
!     ----------
!        CALL PRLE2AD(KM,PLEPO)

!        Explicit arguments :  KM - zonal wavenumber
!        -------------------   PLEPO - Legendre polonomial for zonal
!                                      wavenumber KM

!        Implicit arguments :  Common YOMLEG
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-27
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-04-05 D. Giard - NSMAX,NPM --> NTMAX,NPMT
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGNH    ,NTMAX    ,NLED1    ,NLED3
USE YOMLEG   , ONLY : RPNM     ,RW       ,NPMT
USE YOMGEM   , ONLY : NDGLU


IMPLICIT NONE



!     DUMMY INTEGER SCALARS
INTEGER_M :: KM


REAL_B :: PLEPO(NLED3,0:NLED1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IC, ICOUNT, ILEN, IREC, ISL, JGL, JN


!     ------------------------------------------------------------------

!*       1.    COPY LEGENDRE POLONOMIALS, MULTIPLY BY GAUSSIAN WEIGHTS.
!              --------------------------------------------------------

ISL=NDGNH-NDGLU(KM)+1
ISL=MAX(ISL,1)

DO JN=1,NTMAX-KM+2
  DO JGL=ISL,NDGNH
    PLEPO(JN,JGL)=RPNM(JGL,NPMT(KM)+JN)*RW(JGL)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRLE2AD


