SUBROUTINE SUHDOC(KNSMAX,KNDLON,PSTRET,PRNLGINC &
                 &,PEXPDH,PEXPDHU &
                 &,PHDIRDIV,PHDIRVOR,PHDIRT,PHDIRQ,PHDIRO3,PHDIRSV &
                 &,PHDIRSP,PHDIRPD,PHDIRVD &
                 &,PHDURDIV,PHDURVOR,PHDURT,PHDURQ,PHDURO3,PHDURSV &
                 &,PHDURSP,PHDURPD,PHDURVD)

#ifdef DOC

!**** *SUHDOC*  - Default value of horizontal diffusion order and coefficients.

!     Purpose.
!     --------
!           Computes default value of horizontal diffusion order and 
!           coefficients.
!

!**   Interface.
!     ----------
!        *CALL* *SUHDOC( ... )

!        Explicit arguments :
!        --------------------
!        INPUT :
!           KNSMAX:   - Truncation.
!           KNDLON:   - Maximal number of longitudes.
!           PSTRET:   - Stretching coefficient.
!           PRNLGINC: - Increment to get non-linear grid.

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
!           PHDIRO3:  - E-folding time for thermodynamical ozone HD.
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
!           PHDURO3:  - E-folding time for thermodynamical ozone HD.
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
!        M. SZCZECH (April 2000): horizontal diffusion for thermodynamic ozon.
!        K. YESSAD: update default values to make consistent with operational.
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


! * INPUT DUMMY INTEGER SCALARS:
INTEGER_M,INTENT(IN) :: KNSMAX
INTEGER_M,INTENT(IN) :: KNDLON

! * INPUT DUMMY REAL SCALARS:
REAL_B,INTENT(IN) :: PSTRET
REAL_B,INTENT(IN) :: PRNLGINC

! * OUTPUT DUMMY REAL SCALARS:
REAL_B,INTENT(OUT) :: PEXPDH
REAL_B,INTENT(OUT) :: PEXPDHU
REAL_B,INTENT(OUT) :: PHDIRDIV
REAL_B,INTENT(OUT) :: PHDIRPD
REAL_B,INTENT(OUT) :: PHDIRQ
REAL_B,INTENT(OUT) :: PHDIRO3
REAL_B,INTENT(OUT) :: PHDIRSP
REAL_B,INTENT(OUT) :: PHDIRSV
REAL_B,INTENT(OUT) :: PHDIRT
REAL_B,INTENT(OUT) :: PHDIRVD
REAL_B,INTENT(OUT) :: PHDIRVOR
REAL_B,INTENT(OUT) :: PHDURDIV
REAL_B,INTENT(OUT) :: PHDURPD
REAL_B,INTENT(OUT) :: PHDURQ
REAL_B,INTENT(OUT) :: PHDURO3
REAL_B,INTENT(OUT) :: PHDURSP
REAL_B,INTENT(OUT) :: PHDURSV
REAL_B,INTENT(OUT) :: PHDURT
REAL_B,INTENT(OUT) :: PHDURVD
REAL_B,INTENT(OUT) :: PHDURVOR

!     ------------------------------------------------------------------

! * LOCAL REAL SCALARS:
REAL_B :: ZCOVOR, ZHDIRDIV, ZHDIRVOR, ZHDURDIV, ZHDURVOR

!     ------------------------------------------------------------------


!        1. COMPUTATION OF ORDERS.
!        -------------------------

PEXPDH=4._JPRB
PEXPDHU=4._JPRB

!     ------------------------------------------------------------------

!        2. COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

!        2.1: horizontal diffusion coefficients for unstretched geometry.

IF ((PSTRET-_ONE_) < 1.E-14_JPRB) THEN
  ZCOVOR=5._JPRB
  ZHDIRDIV=651441._JPRB*((_ONE_+_HALF_*PRNLGINC)**2.5_JPRB)/REAL(KNDLON,JPRB)
  ZHDIRDIV=REAL(NINT(ZHDIRDIV),JPRB)
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
  ZHDURDIV=0._JPRB
  ZHDURVOR=0._JPRB
ENDIF

! * For some operational configurations with stretching,
!   replace by the currently operational coefficients
!   (due to rounding, the previous formulae may give something
!   slightly different).
IF ((KNSMAX == 42).AND.(KNDLON == 128).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=13950._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF
IF ((KNSMAX == 63).AND.(KNDLON == 192).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=9300._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF
IF ((KNSMAX == 95).AND.(KNDLON == 288).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=6200._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF
IF ((KNSMAX == 107).AND.(KNDLON == 216).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=3018._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF
IF ((KNSMAX == 161).AND.(KNDLON == 324).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=2012._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF
IF ((KNSMAX == 199).AND.(KNDLON == 600).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=1710._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF
IF ((KNSMAX == 299).AND.(KNDLON == 600).AND.(PSTRET == 1._JPRB)) THEN
  ZHDIRDIV=1085._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
ENDIF

!        2.2: horizontal diffusion coefficients for stretched geometry.

IF ((PSTRET-_ONE_) >= 1.E-14_JPRB) THEN
  ZCOVOR=5._JPRB
  ZHDIRDIV=1302882._JPRB*((_ONE_+_HALF_*PRNLGINC)**2.5_JPRB)&
   & /(PSTRET*REAL(KNDLON,JPRB))
  ZHDIRDIV=REAL(NINT(ZHDIRDIV),JPRB)
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
  ZHDURDIV=PSTRET*PSTRET*ZHDIRDIV
  ZHDURDIV=REAL(NINT(ZHDURDIV),JPRB)
  ZHDURVOR=ZCOVOR*ZHDURDIV
ENDIF

! * For some operational configurations with stretching,
!   replace by the currently operational coefficients.
!   (due to rounding, the previous formulae may give something
!   slightly different).
IF ((KNSMAX == 199).AND.(KNDLON == 600).AND.(PSTRET == 3.5_JPRB)) THEN
  ZHDIRDIV=1710._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
  ZHDURDIV=20943._JPRB
  ZHDURVOR=ZCOVOR*ZHDURDIV
ENDIF
IF ((KNSMAX == 298).AND.(KNDLON == 600).AND.(PSTRET == 3.5_JPRB)) THEN
  ZHDIRDIV=620._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
  ZHDURDIV=7595._JPRB
  ZHDURVOR=ZCOVOR*ZHDURDIV
ENDIF
IF ((KNSMAX == 404).AND.(KNDLON == 810).AND.(PSTRET == 2.75_JPRB)) THEN
  ZHDIRDIV=585._JPRB
  ZHDIRVOR=ZCOVOR*ZHDIRDIV
  ZHDURDIV=4424._JPRB
  ZHDURVOR=ZCOVOR*ZHDURDIV
ENDIF

!        2.3: dummy horizontal diffusion coefficients.

PHDIRDIV=ZHDIRDIV
PHDIRVOR=ZHDIRVOR
PHDIRT  =ZHDIRVOR
PHDIRQ  =ZHDIRVOR
PHDIRO3 =ZHDIRVOR
PHDIRSV =ZHDIRVOR
PHDIRSP =0._JPRB
PHDIRVD =ZHDIRDIV
PHDIRPD =ZHDIRVOR

PHDURDIV=ZHDURDIV
PHDURVOR=ZHDURVOR
PHDURT  =ZHDURVOR
PHDURQ  =ZHDURVOR
PHDURO3 =ZHDURVOR
PHDURSV =ZHDURVOR
PHDURSP =0._JPRB
PHDURVD =ZHDURDIV
PHDURPD =ZHDURVOR

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUHDOC

