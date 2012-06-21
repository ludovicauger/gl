SUBROUTINE PRLE2AD(KM,PLEPO,PLPBUF)

!**** *PRLE2AD* - Prepare Legendre polonomials for direct transform.

!     Purpose.
!     --------
!        Copy the the Legendre polynomials for
!     specific zonal wavenumber M to work arrays. Multiply by
!     Gaussian weights for use in direct transforms.

!**   Interface.
!     ----------
!        CALL PRLE2AD(KM,PLEPO,PLPBUF)

!        Explicit arguments :  KM - zonal wavenumber
!        -------------------   PLEPO - Legendre polonomial for zonal
!                                      wavenumber KM
!                              PLPBUF - IO buffer

!        Implicit arguments :  Common YOMLEG
!        --------------------

!     Method.
!     -------

!     Externals.   MIOREAD - read routine from MIO package
!     ----------   MIODONE - MIO package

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
USE YOMCT0   , ONLY : LIOLPOL
USE YOMLEG   , ONLY : RPNM     ,RW       ,NPMT
USE YOMIOS   , ONLY : NIOLPOL  ,NBLIOLP  ,NIOBFLP
USE YOMGEM   , ONLY : NDGLU


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIODONE



!     DUMMY INTEGER SCALARS
INTEGER_M :: KM


REAL_B :: PLEPO(NLED3,0:NLED1)
REAL_B :: PLPBUF(NBLIOLP,NIOBFLP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IC, ICOUNT, ILEN, IREC, ISL, JGL, JN


!     ------------------------------------------------------------------

!*       1.    COPY LEGENDRE POLONOMIALS, MULTIPLY BY GAUSSIAN WEIGHTS.
!              --------------------------------------------------------

ISL=NDGNH-NDGLU(KM)+1
ISL=MAX(ISL,1)
IF(.NOT.LIOLPOL) THEN

  DO JN=1,NTMAX-KM+2
    DO JGL=ISL,NDGNH
      PLEPO(JN,JGL)=RPNM(JGL,NPMT(KM)+JN)*RW(JGL)
    ENDDO
  ENDDO

!     ------------------------------------------------------------------

!*       2.       READ LEGENDRE POLONOMIALS, MULTIPLY BY GAUSSIAN WEIGHTS.
!                 --------------------------------------------------------

ELSE
  ILEN=0
  IBUF=0
  IREC=KM+1
  CALL MIOREAD(NIOLPOL,IREC,ILEN,IBUF,'WAIT')

!*       2.1      COPY INTO WORK SPACE.

  IC=0
  DO JN=1,NTMAX-KM+2
    DO JGL=ISL,NDGNH
      IC=IC+1
      PLEPO(JN,JGL)=PLPBUF(IC,IBUF)*RW(JGL)
    ENDDO
  ENDDO
  ICOUNT = MIODONE(NIOLPOL,IREC)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRLE2AD


