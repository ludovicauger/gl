SUBROUTINE STOCHADIATEN (KIDIA,KFDIA,KLON,KLEV,  ptsphy,&
                         &PTSL, PQSL, PT,     PQ,     PAP,&
                         &PTENUIN,PTENVIN,PTENTIN,PTENQIN,&
                         &PSTOPHU,PSTOPHV,PSTOPHT,PSTOPHQ,&
                         &PTENU  ,PTENV  ,PTENT  ,PTENQ  )

!**** *STOCHADIATEN * - Add stochastic diabatic perturbation

!     PURPOSE.
!     --------
!       Add stochastic diabatic perturbation

!**   INTERFACE.
!     ----------
!        *CALL* *STOCHADIATEN(...)*

!     INPUT ARGUMENTS.

!     KIDIA   : start of horizontal loop
!     KFDIA   : start of horizontal loop
!     KLON    : horizontal dimension
!     KLEV    : end of vertical loop and vertical dimension
!     PSTOPHx : random number for defining stochastic perturbation
!                  for U, V, T, and Q diabatic tendency.
!     PTENxIN : initial tendency OF U, V, T and Q 


!     OUTPUT ARGUMENTS.

!     PTENx   : tendency of U, V, T, and Q


!     EXTERNALS.  NONE
!     ---------  

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!     98-01-01 R Buizza-L Isaksen-M Miller

!     MODIFICATIONS.
!     --------------
!     98-06-01 R Buizza-C Jakob: supersaturation check

!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMSTOPH   , ONLY : AMAGSTOPH
USE YOMCST   , ONLY : RETV     ,RTT      ,RLSTT    ,RLVTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,&
            &RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOMSLPHY , ONLY : RSLWX

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON

!     DUMMY REAL SCALARS
REAL_B :: ptsphy



REAL_B,INTENT(IN),DIMENSION(KLON,KLEV) :: PT, PQ, PAP, PTSL, PQSL
REAL_B,INTENT(IN),DIMENSION(KLON,KLEV) :: PTENUIN, PTENVIN, PTENTIN,PTENQIN
REAL_B,INTENT(INOUT),DIMENSION(KLON,KLEV) :: PTENU, PTENV, PTENT,PTENQ
REAL_B,INTENT(IN),DIMENSION(KLON) :: PSTOPHU, PSTOPHV, PSTOPHT, PSTOPHQ

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZDZPQ, ZDZPT, ZDZPU, ZDZPV, ZQP1, ZQS, ZTP1


#include "fcttre.h"

!-----------------------------------------------------------------------

!     1.  ADD STOCHATIC PERTURBATION TO PHYSICS TENDENCY IF REQUIRED
!         (FOR EPS, if LSTOPH=.T., with LSTOPH defined in surand1.f)
!         ----------------------------------------------------------

!     The perturbation is defined as:  dp/p=1+a*(1-2*r)
!     where:
!     p  : tendency
!     dp : perturbed tendency
!     a  : perturbation amplitude (=AMAGSTOPH, set in surand1.F)
!     r  : random number, 0<r<1 (PSTOPHx, defined in surand2.F)

!     Thus, depending on a(=AMAGSTOPH), for random numbers selected
!     between 0 and 1, the relative size of the diabatic tendency 
!     perturbation can be:   (1-a) < dp/p < (1+a)

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZDZPU=PTENU(JL,JK)-PTENUIN(JL,JK)
    ZDZPV=PTENV(JL,JK)-PTENVIN(JL,JK)
    ZDZPT=PTENT(JL,JK)-PTENTIN(JL,JK)
    ZDZPQ=PTENQ(JL,JK)-PTENQIN(JL,JK)

    PTENU(JL,JK)=PTENUIN(JL,JK)+&
     &(_ONE_+AMAGSTOPH-_TWO_*AMAGSTOPH*PSTOPHU(JL))*ZDZPU
    PTENV(JL,JK)=PTENVIN(JL,JK)+&
     &(_ONE_+AMAGSTOPH-_TWO_*AMAGSTOPH*PSTOPHV(JL))*ZDZPV
    PTENT(JL,JK)=PTENTIN(JL,JK)+&
     &(_ONE_+AMAGSTOPH-_TWO_*AMAGSTOPH*PSTOPHT(JL))*ZDZPT
    PTENQ(JL,JK)=PTENQIN(JL,JK)+&
     &(_ONE_+AMAGSTOPH-_TWO_*AMAGSTOPH*PSTOPHQ(JL))*ZDZPQ

!     Supersaturation check

    ZTP1=PTSL(JL,JK)+RSLWX*PTENT(JL,JK)*PTSPHY
    ZQP1=PQSL(JL,JK)+RSLWX*PTENQ(JL,JK)*PTSPHY

    ZQS=FOEEWM(ZTP1)/PAP(JL,JK)
    ZQS=MIN(_HALF_,ZQS)
    ZQS=ZQS/(_ONE_-RETV*ZQS)

    IF (ZQP1 > ZQS) THEN
      PTENQ(JL,JK)=PTENQIN(JL,JK)+ZDZPQ
      PTENT(JL,JK)=PTENTIN(JL,JK)+ZDZPT
    ENDIF

  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE STOCHADIATEN
