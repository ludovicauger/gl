      SUBROUTINE STOCHADIATEN (KIDIA,KFDIA,KLON,KLEV,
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

!-----------------------------------------------------------------------

      USE YOMSTOPH   , ONLY : AMAGSTOPH

      IMPLICIT LOGICAL (L)

      REAL,INTENT(IN),DIMENSION(KLON,KLEV) :: PTENUIN, PTENVIN, PTENTIN,
     &      PTENQIN
      REAL,INTENT(INOUT),DIMENSION(KLON,KLEV) :: PTENU, PTENV, PTENT,
     &      PTENQ
      REAL,INTENT(IN),DIMENSION(KLON) :: PSTOPHU, PSTOPHV, PSTOPHT, 
     &      PSTOPHQ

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
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END
