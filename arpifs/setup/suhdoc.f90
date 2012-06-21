      SUBROUTINE SUHDOC(KNSMAX,PSTRET,PEXPDH,PEXPDHU
     &                 ,PHDIRDIV,PHDIRVOR,PHDIRT,PHDIRQ,PHDIRSV
     &                 ,PHDIRSP,PHDIRPD,PHDIRVD
     &                 ,PHDURDIV,PHDURVOR,PHDURT,PHDURQ,PHDURSV
     &                 ,PHDURSP,PHDURPD,PHDURVD)

#ifdef DOC

!**** *SUHDOC*  - Default value of horizontal diffusion order and coefficients.

!     Purpose.
!     --------
!           Computes default value of horizontal diffusion order and 
!           coefficients.

!**   Interface.
!     ----------
!        *CALL* *SUHDOC( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!           KNSMAX:   - Truncation.
!           PSTRET:   - Stretching coefficient.

!        OUTPUT :
!         * Orders:
!           PEXPDH:   - Order for numerical component of horizontal diffusion.
!           PEXPDHU:  - Order for geographical component of horiz. diffusion.
!         * Coefficients for numerical component (NC) of horizontal diffusion
!           (HD).
!           PHDIRDIV: - E-folding time for divergence HD.
!           PHDIRVOR: - E-folding time for vorticity HD.
!           PHDIRT:   - E-folding time for temperature HD.
!           PHDIRQ:   - E-folding time for moisture HD.
!           PHDIRSV:  - E-folding time for passive scalars HD.
!           PHDIRSP:  - E-folding time for surface pressure HD.
!           PHDIRPD:  - E-folding time for rescaled non-hydrostatic
!                       pressure departure HD.
!           PHDIRVD:  - E-folding time for rescaled pseudo vertical 
!                       divergence HD.
!         * Coefficients for geographical component (GC) of horizontal diffusion
!           (HD).
!           PHDURDIV: - E-folding time for divergence HD.
!           PHDURVOR: - E-folding time for vorticity HD.
!           PHDURT:   - E-folding time for temperature HD.
!           PHDURQ:   - E-folding time for moisture HD.
!           PHDURSV:  - E-folding time for passive scalars HD.
!           PHDURSP:  - E-folding time for surface pressure HD.
!           PHDURPD:  - E-folding time for rescaled non-hydrostatic
!                       pressure departure HD.
!           PHDURVD:  - E-folding time for rescaled pseudo vertical
!                       divergence HD.

!        Implicit arguments :
!        --------------------
!        none.

!     Method.
!     -------
!        See documentation about horizontal diffusion scheme.

!     Externals.
!     ----------
!        none.
!        Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (METEO-FRANCE/CNRM/GMAP).

!     Modifications.
!     --------------
!        Original: APRIL 1996.
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL (L)

      INTEGER (KIND=8) :: IVAR=1

!        1. COMPUTATION OF ORDERS.
!        -------------------------

      ZEDH000=6.
      ZEDH079=6.
      ZEDH119=5.
      ZEDH149=4.

      ZNSMAX=REAL(KNSMAX)

      IF (KNSMAX.LE.79) THEN
        PEXPDH=6.
        PEXPDHU=6.
      ELSEIF (KNSMAX.GT.79.AND.KNSMAX.LT.119) THEN
        PEXPDH=ZEDH079+(ZEDH119-ZEDH079)*(ZNSMAX-79.)/(119.-79.)
        PEXPDH=0.1*REAL(NINT(10.*PEXPDH))
        PEXPDHU=PEXPDH
      ELSEIF (KNSMAX.EQ.119) THEN
        PEXPDH=5.
        PEXPDHU=5.
      ELSEIF (KNSMAX.GT.119.AND.KNSMAX.LT.149) THEN
        PEXPDH=ZEDH119+(ZEDH149-ZEDH119)*(ZNSMAX-119.)/(149.-119.)
        PEXPDH=0.1*REAL(NINT(10.*PEXPDH))
        PEXPDHU=PEXPDH
      ELSEIF (KNSMAX.GE.149) THEN
        PEXPDH=4.
        PEXPDHU=4.
      ENDIF

!        2. COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

      ZSHI=0.5*(1.+1./(PSTRET*PSTRET))
      ZSHU=0.5*(1.-1./(PSTRET*PSTRET))
      ZEDH000=6.
      ZI1=2.001206483
      ZAA=4.266428688E-09
      ZU1=2.021352482
      ZBB=2.800026444E-11
      ZCODIV=9.

      ZRADI=ZAA*(ZNSMAX**ZI1)
      ZRADU=ZBB*(PSTRET**(ZEDH000-PEXPDHU))*(ZNSMAX**ZU1)

      ZHDIRDIV=REAL(MAX(1,NINT(1./(ZCODIV*ZSHI*ZRADI))))
      ZHDIRVOR=ZCODIV*ZHDIRDIV

      PHDIRDIV=ZHDIRDIV
      PHDIRVOR=ZHDIRVOR
      PHDIRT  =ZHDIRVOR
      PHDIRQ  =ZHDIRVOR
      PHDIRSV =ZHDIRVOR
      PHDIRSP =0.
      PHDIRVD =ZHDIRDIV
      PHDIRPD =ZHDIRVOR

      IF ((PSTRET-1.).GE.1.E-14) THEN
cvj     ZHDURDIV=REAL(MAX(1,NINT(1./(ZCODIV*ZSHU*ZRADU))))
        ZHDURDIV=REAL(MAX(IVAR,NINT(1./(ZCODIV*ZSHU*ZRADU),8)))
        ZHDURVOR=ZCODIV*ZHDURDIV
      ELSE
        ZHDURDIV=0.
        ZHDURVOR=0.
      ENDIF

      PHDURDIV=ZHDURDIV
      PHDURVOR=ZHDURVOR
      PHDURT  =ZHDURVOR
      PHDURQ  =ZHDURVOR
      PHDURSV =ZHDURVOR
      PHDURSP =0.
      PHDURVD =ZHDURDIV
      PHDURPD =ZHDURVOR

      RETURN
      END SUBROUTINE SUHDOC


