SUBROUTINE BALADIN(PZ,PVOR)

!**** *BALADIN*  - Selfadjoint inverse balance (use with care !)

!     Purpose.
!     --------
!           Algebraic inverse of BALAD: height to vorticity conversion

!**   Interface.
!     ----------
!        *CALL* *BALADIN(PZ:input,PVOR:output)

!     Explicit arguments :
!     --------------------
!        PZ(NSEFRE) equivalent height perturbation
!        PVOR(NSEFRE) output vorticity field

!     Implicit arguments :
!     --------------------
!        None

!     Method.
!     -------
!       Method. Solve BALAD linear system for each m
!       using recurrence relations for tridiagonal matrices
!       inversibility is ensured in KBAL by restriction to
!       systems of even order (so that upward and downward recurrences
!       do not collide).

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation
!        See BALAD

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-03-30 Francois Bouttier
!        Modified : 93-12-21 F.Bouttier coherence SUSPECB for stretching
!        Modified : 95-06-06 L.Isaksen : Reordering of spectral arrays
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSMAX    ,NSEFRE
USE YOMLAP   , ONLY : NASN0
USE YOMCST   , ONLY : ROMEGA   ,RA       ,RG


IMPLICIT NONE

REAL_B :: PVOR(NSEFRE),PZ(NSEFRE)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, IN1, IN2, J1, JJ, JM

!     LOCAL REAL SCALARS
REAL_B :: ZA, ZB, ZCC

!     -----------------------------------------------------------------
!*          SOLVE LINEAR BALANCE EQUATION.
DO J1=1,NSEFRE
  PVOR(J1)=_ZERO_
ENDDO
ZCC=-_TWO_*ROMEGA*RA**2/RG
DO JM=(1-NSMAX),NSMAX-1
  IN1=MAX(1,ABS(JM))
  IF (2*((NSMAX-IN1)/2) == (NSMAX-IN1)) THEN
    IN2=NSMAX-1
  ELSE
    IN2=NSMAX
  ENDIF
!     we assume that IN2-IN1 is an odd number
!        second line of matrix
  IN=IN1
  ZB=SQRT(REAL((IN+1+JM)*(IN+1-JM),JPRB)/REAL((2*IN+3)*(2*IN+1),JPRB))*&
   &(_ONE_-_ONE_/REAL(IN+1,JPRB))
  PVOR(NASN0(IN+1)+JM)=IN*(IN+1)/ZCC/ZB*PZ(NASN0(IN)+JM)
!        penultimate line of matrix
  IN=IN2
  ZA=SQRT(REAL((IN+JM)*(IN-JM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
   &(_ONE_+_ONE_/REAL(IN,JPRB))
  PVOR(NASN0(IN-1)+JM)=IN*(IN+1)/ZCC/ZA*PZ(NASN0(IN)+JM)
!        double recurrence for the remainder
  IF (IN1+1 < IN2-1) THEN
    IF (2*((IN2-IN1-1)/2) /= (IN2-IN1-1))CALL ABOR1('ERROR IN KBALIN !')
    DO JJ=1,(IN2-IN1-1)/2
!      upward recurrence
      IN=IN1+2*JJ
      ZA=SQRT(REAL((IN+JM)*(IN-JM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
       &(_ONE_+_ONE_/REAL(IN,JPRB))
      ZB=SQRT(REAL((IN+1+JM)*(IN+1-JM),JPRB)&
       &/REAL((2*IN+3)*(2*IN+1),JPRB))&
       &*(_ONE_-_ONE_/REAL(IN+1,JPRB))
      PVOR(NASN0(IN+1)+JM)=-ZA/ZB*PVOR(NASN0(IN-1)+JM)+&
       &IN*(IN+1)/ZCC/ZB*PZ(NASN0(IN)+JM)
!      downward recurrence
      IN=IN2-2*JJ
      ZA=SQRT(REAL((IN+JM)*(IN-JM),JPRB)/REAL((2*IN+1)*(2*IN-1),JPRB))*&
       &(_ONE_+_ONE_/REAL(IN,JPRB))
      ZB=SQRT(REAL((IN+1+JM)*(IN+1-JM),JPRB)&
       &/REAL((2*IN+3)*(2*IN+1),JPRB))&
       &*(_ONE_-_ONE_/REAL(IN+1,JPRB))
      PVOR(NASN0(IN-1)+JM)=-ZB/ZA*PVOR(NASN0(IN+1)+JM)+&
       &IN*(IN+1)/ZCC/ZA*PZ(NASN0(IN)+JM)
    ENDDO
  ENDIF
!     ouf
ENDDO

RETURN
END SUBROUTINE BALADIN
