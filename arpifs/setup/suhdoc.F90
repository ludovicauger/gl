SUBROUTINE SUHDOC(KNSMAX,PSTRET,PEXPDH,PEXPDHU &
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
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNSMAX

!     DUMMY REAL SCALARS
REAL_B :: PEXPDH
REAL_B :: PEXPDHU
REAL_B :: PHDIRDIV
REAL_B :: PHDIRPD
REAL_B :: PHDIRQ
REAL_B :: PHDIRO3
REAL_B :: PHDIRSP
REAL_B :: PHDIRSV
REAL_B :: PHDIRT
REAL_B :: PHDIRVD
REAL_B :: PHDIRVOR
REAL_B :: PHDURDIV
REAL_B :: PHDURPD
REAL_B :: PHDURQ
REAL_B :: PHDURO3
REAL_B :: PHDURSP
REAL_B :: PHDURSV
REAL_B :: PHDURT
REAL_B :: PHDURVD
REAL_B :: PHDURVOR
REAL_B :: PSTRET



INTEGER_B :: IVAR=1

!     LOCAL REAL SCALARS
REAL_B :: ZAA, ZBB, ZCODIV, ZEDH000, ZEDH079, ZEDH119,&
          &ZEDH149, ZHDIRDIV, ZHDIRVOR, ZHDURDIV, ZHDURVOR, &
          &ZI1, ZNSMAX, ZRADI, ZRADU, ZSHI, ZSHU, ZU1


!        1. COMPUTATION OF ORDERS.
!        -------------------------

ZEDH000=6._JPRB
ZEDH079=6._JPRB
ZEDH119=5._JPRB
ZEDH149=4._JPRB

ZNSMAX=REAL(KNSMAX,JPRB)

IF (KNSMAX <= 79) THEN
  PEXPDH=6._JPRB
  PEXPDHU=6._JPRB
ELSEIF (KNSMAX > 79.AND.KNSMAX < 119) THEN
  PEXPDH=ZEDH079+(ZEDH119-ZEDH079)*(ZNSMAX-79._JPRB)/(119._JPRB-79._JPRB)
  PEXPDH=0.1_JPRB*REAL(NINT(10._JPRB*PEXPDH),JPRB)
  PEXPDHU=PEXPDH
ELSEIF (KNSMAX == 119) THEN
  PEXPDH=5._JPRB
  PEXPDHU=5._JPRB
ELSEIF (KNSMAX > 119.AND.KNSMAX < 149) THEN
  PEXPDH=ZEDH119+(ZEDH149-ZEDH119)*(ZNSMAX-119._JPRB)/(149._JPRB-119._JPRB)
  PEXPDH=0.1_JPRB*REAL(NINT(10._JPRB*PEXPDH),JPRB)
  PEXPDHU=PEXPDH
ELSEIF (KNSMAX >= 149) THEN
  PEXPDH=4._JPRB
  PEXPDHU=4._JPRB
ENDIF

!        2. COMPUTATION OF HORIZONTAL DIFFUSION COEFFICIENTS.
!        ----------------------------------------------------

ZSHI=_HALF_*(_ONE_+_ONE_/(PSTRET*PSTRET))
ZSHU=_HALF_*(_ONE_-_ONE_/(PSTRET*PSTRET))
ZEDH000=6._JPRB
ZI1=2.001206483_JPRB
ZAA=4.266428688E-09_JPRB
ZU1=2.021352482_JPRB
ZBB=2.800026444E-11_JPRB
ZCODIV=9._JPRB

ZRADI=ZAA*(ZNSMAX**ZI1)
ZRADU=ZBB*(PSTRET**(ZEDH000-PEXPDHU))*(ZNSMAX**ZU1)

ZHDIRDIV=REAL(MAX(1_JPIB,NINT(_ONE_/(ZCODIV*ZSHI*ZRADI),JPIB)),JPRB)
ZHDIRVOR=ZCODIV*ZHDIRDIV

PHDIRDIV=ZHDIRDIV
PHDIRVOR=ZHDIRVOR
PHDIRT  =ZHDIRVOR
PHDIRQ  =ZHDIRVOR
PHDIRO3 =ZHDIRVOR
PHDIRSV =ZHDIRVOR
PHDIRSP =0._JPRB
PHDIRVD =ZHDIRDIV
PHDIRPD =ZHDIRVOR

IF ((PSTRET-_ONE_) >= 1.E-14_JPRB) THEN
!vj     ZHDURDIV=REAL(MAX(1,NINT(1./(ZCODIV*ZSHU*ZRADU))))
  ZHDURDIV=REAL(MAX(IVAR,NINT(_ONE_/(ZCODIV*ZSHU*ZRADU),8)),JPRB)
  ZHDURVOR=ZCODIV*ZHDURDIV
ELSE
  ZHDURDIV=0._JPRB
  ZHDURVOR=0._JPRB
ENDIF

PHDURDIV=ZHDURDIV
PHDURVOR=ZHDURVOR
PHDURT  =ZHDURVOR
PHDURQ  =ZHDURVOR
PHDURO3 =ZHDURVOR
PHDURSV =ZHDURVOR
PHDURSP =0._JPRB
PHDURVD =ZHDURDIV
PHDURPD =ZHDURVOR

RETURN
END SUBROUTINE SUHDOC



