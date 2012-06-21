SUBROUTINE PRLE1(KM,PLEPO)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGNH    ,NSMAX    ,NTMAX    ,NLEI3    ,NLEI4
USE YOMLEG   , ONLY : RPNM     ,NPMS
USE YOMGEM   , ONLY : NDGLU

#ifdef DOC

!**** *PRLE1* - Prepare Legendre polonomials for inverse tranform.

!     Purpose.
!     --------
!        Copy the the Legendre polynomials for
!     specific zonal wavenumber KM to work arrays.

!**   Interface.
!     ----------
!        CALL PRLE1(...)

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
!        Modified : 91-03-01 Mats Hamrud - Introduction of IO-scheme
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-03-19 D. Giard - NPM --> NPMS
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MIODONE


INTEGER_M, INTENT(IN) :: KM
REAL_B, INTENT(OUT) :: PLEPO(0:NLEI3,NLEI4)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBUF, IC, ICOUNT, ILEN, IREC, ISL, JGL, JN


!     ------------------------------------------------------------------

!*       1.       COPY LEGENDRE POLONOMIALS.
!                 --------------------------

ISL = MAX(NDGNH-NDGLU(KM)+1,1)

DO JN=1,NSMAX-KM+2
  DO JGL=ISL,NDGNH
    PLEPO(JGL,JN) = RPNM(JGL,NPMS(KM)+JN)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRLE1
