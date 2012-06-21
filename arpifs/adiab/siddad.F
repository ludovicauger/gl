      SUBROUTINE SIDDAD(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!**** * SIDDAD* - Provide 3D divergence increment in semi-implicit
!                 scheme for the case of nonhydrostatic dynamics -
!                 adjoint model

!     Purpose.
!     --------
!           Operators gamma, h, L.

!**   Interface.
!     ----------
!        *CALL* *SIDDAD(KLEV,KLON,PDH,PDV,PRNH,PT,PSP,KNLON)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PDH   : HORIZONTAL DIVERGENCE  - output
!        PDV   : VERTICAL   DIVERGENCE  - output
!        PRNH  : NONHYDROSTATIC PRESSURE DEPARTURE DEVIDED BY
!                REFERENCE PRESSURE     - input
!        PT    : TEMPERATURE            - input
!        PSP   : SURFACE PRESSURE       - input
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
!        Martin Charron   CNRM/GMAP - visiteur

!     Modifications.
!     --------------
!        Original : November 1998
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG
      USE YOMCST   , ONLY : RG       ,RD
      USE YOMDYN   , ONLY : SITR

      IMPLICIT LOGICAL(L)
      REAL PDH (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PDV (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PRNH(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PT  (1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL PSP (KNLON)

      REAL ZW3D(1+(NFLEVG-1)*KLEV+(KNLON-1)*KLON)
      REAL ZW2D(KNLON)
!     ------------------------------------------------------------------

      ILEV = KLEV
      ILON = KLON
      INLON= KNLON

      ZW3D=0.

      ZDIM = RG*RG/(RD*SITR)
      DO JLEV = NFLEVG,1,-1
        DO JLON = INLON,1,-1
          IAD  = 1+(JLEV-1)*ILEV+(JLON-1)*ILON
          ZW3D(IAD)=ZW3D(IAD)+ZDIM*PDV(IAD)
          PDV(IAD)=0.
        ENDDO
      ENDDO

      CALL SEVEAD(ILEV,ILON,PRNH,ZW3D,INLON)

      DO JLEV = NFLEVG,1,-1
        DO JLON = INLON,1,-1
          IAD  = 1+(JLEV-1)*ILEV+(JLON-1)*ILON
          ZW3D(IAD)=ZW3D(IAD)-SITR*PDH(IAD)
          PRNH(IAD)=PRNH(IAD)+RD*SITR*PDH(IAD)
        ENDDO
      ENDDO

      CALL SIGAMAD(ILEV,ILON,ZW3D,PRNH,ZW2D,INLON)

      DO JLON = 1, INLON
        ZW2D(JLON)  = 0.
      ENDDO

      CALL SIGAMAD(ILEV,ILON,PDH,PT,PSP,INLON)

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SIDDAD
