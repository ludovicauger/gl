      SUBROUTINE SUGMRA(PSTRET,PSTRETEN,PSTRETEX,PNEXPDH,KDGL,PMU,PW
     &                 ,KCEX,KULOUT,PDGMRPC,PSTRETE)

#ifdef DOC

!**** *SUGMRA*   - Unified horizontal diffusion scheme.
!                  Approximation of (map factor)**r by a second order
!                  polynomial.

!     Purpose.    Approximation of (map factor)**r by a second order
!     --------    polynomial. Find the best value of derivative of this
!                 polynomial at contraction pole and the best value of
!                 this polynomial at stretching pole by a minimisation
!                 algorithm.
!                 Subroutine used for unified horizontal diffusion scheme
!                 if variable NOPGMR of namelist NAMCT0 is 2.

!                 c is the stretching coefficient.
!                 mu(lat) is the sinus of gaussian latitude.
!                 w(lat) is the gaussian weight.
!                 We compute optimal values of ce and d that minimize the
!                 following sum:

!                 TOTAL = Sum (lat = 1 to KDGL) w(lat) *
!                  ( (a2 mu(lat)**2 +a1 mu(lat) + a0) - (a+b mu(lat))**r )**2

!                 where a=c+(1/c); b=c-(1/c).

!                 a0, a1, a2 satisfy to:
!                 a2 + a1 + a0 = ce**r
!                 a2 - a1 + a0 = (1/c)**r
!                 -2*a2 + a1   = d

!**   Interface.
!     ----------
!        *CALL* *SUGMRA(PSTRET,PSTRETEN,PSTRETEX,PNEXPDH,KDGL,PMU,PW
!                      ,KCEX,KULOUT,PDGMRPC,PSTRETE)

!        Explicit arguments :
!        --------------------
!         PSTRET:      - stretching coefficient c.                  (input)
!         PSTRETEN:    - lower limit for researched optimal value   (input)
!                        of variable "ce".
!         PSTRETEX:    - upper limit for researched optimal value   (input)
!                        of variable "ce".
!         PNEXPDH:     - exponent r (> or equal 2 and not           (input)
!                        necessary integer).
!         KDGL:        - number of latitudes.                       (input)
!         PMU:         - array containing sinus of gaussian         (input)
!                        latitudes.
!         PW:          - array containing gaussian weights.         (input)
!         KCEX:        - KCEX+1 is the number of values of variable (input)
!                        "ce" to be tested for minimisation.
!         KULOUT:      - Output logical unit.                       (input)

!         PDGMRPC      - researched value of d.                     (output)
!         PSTRETE:     - researched value of "ce".                  (output)

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion.

!     Externals.
!     ----------
!        Calls SUGMRB and SUGMRC.
!        Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD: APRIL 1994.

!     Modifications.
!     --------------

!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)

!     INPUT:
      REAL PMU(KDGL)
      REAL PW (KDGL)
!     OUTPUT:
!     LOCAL:
      REAL ZT(0:KCEX)
      REAL ZDGMRPC(0:KCEX)

!      ----------------------------------------------------------------

!*       1.    COMPUTATION OF OPTIMAL VALUES OF "PDGMRPC" AND "PSTRETE".
!              CASE PNEXPDH=2 OR PSTRET=1. .
!              ---------------------------------------------------------


      IF ((PNEXPDH.EQ.2.).OR.(PSTRET.EQ.1.)) THEN

        PSTRETE=PSTRET
        PDGMRPC=1.-(1/PSTRET)**2

      ENDIF

!      ----------------------------------------------------------------

!*       2.    COMPUTATION OF OPTIMAL VALUES OF "PDGMRPC" AND "PSTRETE".
!              GENERAL CASE: 2 < PNEXPDH < 4 AND 1. < PSTRET < 6.
!              ---------------------------------------------------------


      IF ((PNEXPDH.GT.2.).AND.(PNEXPDH.LT.4.).AND.(PSTRET.LT.6.)
     &    .AND.(PSTRET.GT.1.)) THEN

        IF (ABS(PSTRETEX-PSTRETEN).LT.1.E-14) THEN

          PSTRETE=PSTRETEN
          CALL SUGMRC(PSTRET,PSTRETE,PNEXPDH,KDGL,PMU,PW,ZT1,ZT2)
          PDGMRPC=-2.*ZT1/ZT2
          PDGMRPC=MAX(0.,PDGMRPC)
          PDGMRPC=MIN(PSTRETE**PNEXPDH-(1./PSTRET)**PNEXPDH,PDGMRPC)

        ELSE

          DO JCE=0,KCEX
            ZSTRETE=PSTRETEN+REAL(JCE)*(PSTRETEX-PSTRETEN)/REAL(KCEX)
            CALL SUGMRC(PSTRET,ZSTRETE,PNEXPDH,KDGL,PMU,PW,ZT1,ZT2)
            ZDGMRPC(JCE)=-2.*ZT1/ZT2
            ZDGMRPC(JCE)=MAX(0.,ZDGMRPC(JCE))
            ZDGMRPC(JCE)
     &       =MIN(ZSTRETE**PNEXPDH-(1./PSTRET)**PNEXPDH,ZDGMRPC(JCE))
            CALL SUGMRB
     &       (PSTRET,ZSTRETE,PNEXPDH,ZDGMRPC(JCE),KDGL,PMU,PW,ZT(JCE))
          ENDDO

          ICE=ISMIN(KCEX+1,ZT(0),1)-1
          PDGMRPC=ZDGMRPC(ICE)
          PSTRETE=PSTRETEN+REAL(ICE)*(PSTRETEX-PSTRETEN)/REAL(KCEX)

        ENDIF

      ENDIF

!      ----------------------------------------------------------------

!*       3.    COMPUTATION OF OPTIMAL VALUES OF "PDGMRPC" AND "PSTRETE".
!              CASE: PNEXPDH >= 4 and PSTRET >1 OR
!                    PNEXPDH >  2 and PSTRET >= 6.
!              ---------------------------------------------------------


      IF (((PNEXPDH.GE.4.).AND.(PSTRET.GT.1.)).OR.
     &    ((PNEXPDH.GT.2.).AND.(PSTRET.GE.6.))) THEN

        IF (ABS(PSTRETEX-PSTRETEN).LT.1.E-14) THEN

          PSTRETE=PSTRETEN
          PDGMRPC=0.

        ELSE

          DO JCE=0,KCEX
            ZSTRETE=PSTRETEN+REAL(JCE)*(PSTRETEX-PSTRETEN)/REAL(KCEX)
            CALL SUGMRB(PSTRET,ZSTRETE,PNEXPDH,0.,KDGL,PMU,PW,ZT(JCE))
          ENDDO

          ICE=ISMIN(KCEX+1,ZT(0),1)-1
          PDGMRPC=0.
          PSTRETE=PSTRETEN+REAL(ICE)*(PSTRETEX-PSTRETEN)/REAL(KCEX)

        ENDIF

      ENDIF

!      ----------------------------------------------------------------

!*       4.    PRINT OF OPTIMAL VALUES OF "PDGMRPC" AND "PSTRETE".
!              ---------------------------------------------------


      WRITE(KULOUT,'(A,F10.5,A,F10.5)')
     & ' ROUTINE SUGMRA: RDGMRPC=',PDGMRPC,'; RSTRETE=',PSTRETE

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUGMRA


