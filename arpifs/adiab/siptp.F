      SUBROUTINE SIPTP(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!**** *SIPTP* - Counterpart of SITNU in nonhydrostatic

!     Purpose.
!     --------
!           Provide corrections of temperature, surface
!           pressure and nonhydrostatic perturbation from
!           3D divergence in semiimplicit

!**   Interface.
!     ----------
!        *CALL* *SIPTP(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PDH   : HORIZONTAL DIVERGENCE  - input
!        PDV   : VERTICAL   DIVERGENCE  - input
!        PRNH  : NONHYDROSTATIC PRESSURE DEPARTURE DEVIDED BY
!                REFERENCE PRESSURE     - output
!        PT    : TEMPERATURE            - output
!        PSP   : SURFACE PRESSURE       - output
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Arpege/Aladin Documentation

!     Author.
!     -------
!        Radmila Bubnova  *GMAP/COMPAS - stage MRE*

!     Modifications.
!     --------------
!        Original : 93-03-24
!        L. Isaksen 96-05-05  Adapted for Message Passing
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD
      USE YOMDYN   , ONLY : SITR

      IMPLICIT LOGICAL(L)
      REAL PDH (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PDV (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PRNH(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PT  (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PSP (KNLON)

!     ------------------------------------------------------------------

!*       1.    SITNU ON PDH TO GET PSP AND PART OF PRNH
!              ----------------------------------------

      ILEV = KLEV
      ILON = KLON
      INLON= KNLON

      CALL SITNU(ILEV,ILON,PDH,PRNH,PSP,INLON)

!     ------------------------------------------------------------------

!*       2.    FINISH PT AND PRNH CALCULATION.
!              -------------------------------

      DO JLEV = 1, NFLEVG
        DO JLON = 1, INLON
          IAD = 1 + (JLEV-1)*ILEV + (JLON-1)*ILON
          Z3DIVC = (PDH(IAD) + PDV(IAD))/RCVD
          PT(IAD) = RD*SITR*Z3DIVC
          PRNH(IAD) = RCPD*Z3DIVC - RCPD*PRNH(IAD)/(RD*SITR)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE SIPTP
