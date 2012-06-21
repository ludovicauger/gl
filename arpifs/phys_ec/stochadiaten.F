      SUBROUTINE STOCHADIATEN (KIDIA,KFDIA,KLON,KLEV,  ptsphy,
     &                         PT,     PQ,     PAP,
     &                         PTENUIN,PTENVIN,PTENTIN,PTENQIN,
     &                         PSTOPHU,PSTOPHV,PSTOPHT,PSTOPHQ,
     &                         PTENU  ,PTENV  ,PTENT  ,PTENQ  )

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

      USE YOMSTOPH   , ONLY : AMAGSTOPH
      USE YOMCST   , ONLY : RETV     ,RTT   
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,
     &            RTICE    ,RTICECU

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN),DIMENSION(KLON,KLEV) :: PT, PQ, PAP
      REAL,INTENT(IN),DIMENSION(KLON,KLEV) :: PTENUIN, PTENVIN, PTENTIN,
     &      PTENQIN
      REAL,INTENT(INOUT),DIMENSION(KLON,KLEV) :: PTENU, PTENV, PTENT,
     &      PTENQ
      REAL,INTENT(IN),DIMENSION(KLON) :: PSTOPHU, PSTOPHV, PSTOPHT, 
     &      PSTOPHQ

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

          PTENU(JL,JK)=PTENUIN(JL,JK)+
     &                (1.+AMAGSTOPH-2.*AMAGSTOPH*PSTOPHU(JL))*ZDZPU
          PTENV(JL,JK)=PTENVIN(JL,JK)+
     &                (1.+AMAGSTOPH-2.*AMAGSTOPH*PSTOPHV(JL))*ZDZPV
          PTENT(JL,JK)=PTENTIN(JL,JK)+
     &                (1.+AMAGSTOPH-2.*AMAGSTOPH*PSTOPHT(JL))*ZDZPT
          PTENQ(JL,JK)=PTENQIN(JL,JK)+
     &                (1.+AMAGSTOPH-2.*AMAGSTOPH*PSTOPHQ(JL))*ZDZPQ

!     Supersaturation check

          ZTP1=PT(JL,JK)+PTENT(JL,JK)*PTSPHY
          ZQP1=PQ(JL,JK)+PTENQ(JL,JK)*PTSPHY

          ZQS=FOEEWM(ZTP1)/PAP(JL,JK)
          ZQS=MIN(0.5,ZQS)
          ZQS=ZQS/(1.-RETV*ZQS)

          IF (ZQP1.GT.ZQS) THEN
            PTENQ(JL,JK)=PTENQIN(JL,JK)+ZDZPQ
            PTENT(JL,JK)=PTENTIN(JL,JK)+ZDZPT
          ENDIF
          
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END
