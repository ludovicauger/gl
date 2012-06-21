SUBROUTINE BALAD(LDADD,PNOR,KFIELD,KSMAX,KASN0,KSEFRE,PVOR,PZ)

!**** *BALAD*  - Selfadjoint linear balance equation

!     Purpose.
!     --------
!           vorticity to equivalent perturbation height conversion

!**   Interface.
!     ----------
!        *CALL* *BALAD(LDADD,PNOR,KFIELD,KSMAX,KASN0,KSEFRE,PVOR:input,
!                      PZ:output)

!     Explicit arguments :
!     --------------------
!      Input:
!        LDADD switch : true if operator is additive,
!                       false if PZ is overwritten
!        PNOR normalization factor of PZ (1 for Phi, 1/RG for height)
!        KFIELD number of fields to process
!        KSMAX truncation n of spectral arrays
!        KASN0(0:KSMAX) index of spectral array coeff (n,m=0) for each n
!        KSEFRE dimension of spectral arrays=(ksmax+1)*(ksmax+1)
!        PVOR(KFIELD,KSEFRE) input vorticity fields
!        PZ(KFIELD,KSEFRE) equivalent height perturbations in geostrophic
!                      framework including beta effect

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Solve linear balance equation in spectral space
!       to convert vorticity into geopotential.
!       WARNING: the mean height PZ(KASN0(0)) is set to zero regardless
!          of LDADD. One should set it to 5560m for z500 field.
!          (In the adjoint, the mean vorticity gradient is always zero.)
!       Method. See Rochas,la Meteorologie, V-17-1971,p.32
!       solve lapin.div(f.grad.lapin.dzeta)=phi
!       using normalized spectral functions, expressions for
!       lapin,muYmn,dYmn/dmu,f in spectral coordinates,
!       spheric div-> 2romega.mu.dzeta+2romega(1-mu2)dpsi/dmu=lapphi
!       Nota Bene : the discretisation is such that the operator is
!        self adjoint and invertible (though it is ill-conditioned)

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        Rochas,la Meteorologie, V-17-1971,p.32 (in French).
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-03-27 Francois Bouttier
!        Modified : 93-12-21 F.Bouttier coherence SUSPECB for stretching
!                   94-09-05 F.Bouttier for compatibility with stretched
!                          3DVAR (designed to replace FLTLBAL/FLTLBALAD)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : ROMEGA   ,RA


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KSEFRE
INTEGER_M :: KSMAX


LOGICAL LDADD
REAL_B :: PNOR
REAL_B :: PVOR(KFIELD,KSEFRE),PZ(KFIELD,KSEFRE)
INTEGER_M :: KASN0(0:KSMAX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, IN1, IN2, JF, JM, JN, JNM

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZCC

!     -----------------------------------------------------------------

!*    1. SOLVE LINEAR BALANCE EQUATION.
!        ------------------------------

ZCC=-_TWO_*ROMEGA*RA**2*PNOR
DO JF=1,KFIELD
  IF(.NOT.LDADD)THEN
    DO JNM=1,KSEFRE
      PZ(JF,JNM)=_ZERO_
    ENDDO
  ENDIF
!       The mean is always zero
  PZ(JF,KASN0(0))=_ZERO_
  DO JM=(1-KSMAX),KSMAX-1
    IN1=MAX(1,ABS(JM))
    IF (2*((KSMAX-IN1)/2) == (KSMAX-IN1)) THEN
!          Last coefficient is not computed (to ensure bijectivity)
      IN2=KSMAX-1
    ELSE
      IN2=KSMAX
    ENDIF
!        first line of matrix
    IN=IN1
    ZB=SQRT(REAL((IN+1+JM)*(IN+1-JM),JPRB)/REAL((2*IN+3)*(2*IN+1),JPRB))*&
     &(_ONE_-_ONE_/REAL(IN+1,JPRB))
    PZ(JF,KASN0(IN)+JM)=PZ(JF,KASN0(IN)+JM)&
     &+ZCC/(IN*(IN+1))*ZB*PVOR(JF,KASN0(IN+1)+JM)
!        central lines of tridiagonal matrix
    IF (IN1+1 < IN2-1) THEN
      DO JN=IN1+1,IN2-1
        IN=JN
        ZA=SQRT(REAL((IN+JM)*(IN-JM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
         &(_ONE_+_ONE_/REAL(IN,JPRB))
        ZB=SQRT(REAL((IN+1+JM)*(IN+1-JM),JPRB)&
         &/REAL((2*IN+3)*(2*IN+1),JPRB))&
         &*(_ONE_-_ONE_/REAL(IN+1,JPRB))
        PZ(JF,KASN0(IN)+JM)=PZ(JF,KASN0(IN)+JM)+ZCC/(IN*(IN+1))*&
         &(ZA*PVOR(JF,KASN0(IN-1)+JM)+ZB*PVOR(JF,KASN0(IN+1)+JM))
      ENDDO
    ENDIF
!        last line of matrix (drop high order term)
    IN=IN2
    ZA=SQRT(REAL((IN+JM)*(IN-JM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
     &(_ONE_+_ONE_/REAL(IN,JPRB))
    PZ(JF,KASN0(IN)+JM)=PZ(JF,KASN0(IN)+JM)&
     &+ZCC/(IN*(IN+1))*ZA*PVOR(JF,KASN0(IN-1)+JM)
  ENDDO
ENDDO
RETURN
END SUBROUTINE BALAD
