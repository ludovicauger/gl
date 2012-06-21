SUBROUTINE FPHOR12(KFLD,KST,KEND,PROW,KFLDROW,KFPROMA,KORR,PSEA,&
                   &PLSM,PMIN,PMAX,PSCAL,PTT)

#ifdef DOC

!**** *FPHOR12*  - FULL-POS corrector after horizontal interpolations,
!                  in order to prevent from overshoots due to the
!                  interpolations.

!     PURPOSE.
!     --------
!        Correct each point of a row, according to a rule defined by
!        KORR :
!        - option 1 is usually for deep soil temperature :
!                   over sea, the output field is reset to an other given
!                   field (surface temperature usualy)
!        - option 2 is usually for snow cover :
!                   The output field is filtered in order to remain above
!                   zero.Then it is reset to zero over sea, and over land
!                   if the surface temperature at this point is below a
!                   threshold.
!        - option 3 is usually for wetness :
!                   The output field is filtered in order to remain between
!                   a minimum and a maximum value ; then it is reset to
!                   the maximum value over sea
!        - option 4 is usually for positive fields :
!                   The output field is filtered in order to remain above
!                   a minimum value
!        - option 5 is usually for land-sea mask
!                   The output field is modified in order to be 0. or 1.
!        - option 6 is usually for normed fields :
!                   The output field is filtered in order to remain between
!                   a minimum value and a maximum value.
!        - option 7 is usually for ECMWF skin reservoir contents,snow depth :
!                   The output field is filtered in order to remain above
!                   a minimum value over land and set to a fixed value over sea
!        - option 8 is usually for constant fields or ECMWF soil wetness :
!                   The output field is filtered in order to remain between
!                   a minimum value and a maximum value over land, and set to
!                   a fixed value over sea.
!        - option 9 is usually for normed and reduced fields :
!                   The output field is filtered in order to remain between
!                   a minimum value and a maximum value, then a scaling factor
!                   is applied.
!        - option 10 is as option 9 but considering the land-sea mask :
!                   The output field is filtered in order to remain between
!                   a minimum value and a maximum value, it is reset to a fixed
!                   value over sea, then a scaling factor is applied.


!**   INTERFACE.
!     ----------
!       *CALL* *FPHOR12*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFLD   : field index in output row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFLDROW: total number of fields in row.
!         KFPROMA: length of the output row.
!         KORR   : kind of correction to perform after interpolations.
!         PSEA   : auxilary (scaled) field value on sea
!         PLSM   : land-sea mask.
!         PMIN   : minimum value of the (scaled) field in output.
!         PMAX   : maximum value of the (scaled) field in output.
!         PSCAL  : scaling factor.
!         PTT    : threshold.

!        OUTPUT:
!         PROW   : interpolated field.

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!      None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified by K. YESSAD (MARCH 1997):
!         - rewriting in a way more consistent with routine LAIDDI,
!           using array KL0, prior to parallelisation.
!         - parallelisation of FULL-POS.
!         - some cleaning.
!        R. El Khatib 98-02-13 PMIN and PMAX as arrays
!        R. El Khatib 98-09-02 substantial rewrite
!        P. Le Moigne 99-02-19 option KCOR=9 for Wpi
!        D. Giard     99-02-26 option KCOR=10
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KFLD, KFLDROW, KST, KEND, KFPROMA, KORR
REAL_B,    INTENT(IN) :: PMIN(KFPROMA), PMAX(KFPROMA)
REAL_B,    INTENT(IN) :: PLSM(KFPROMA), PSEA(KFPROMA)
REAL_B,    INTENT(IN) :: PTT (KFPROMA), PSCAL(KFPROMA)

REAL_B,    INTENT(INOUT) :: PROW(KFPROMA,KFLDROW)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JFP


!     ------------------------------------------------------------------

!*       1. SPECIFIC CORRECTIONS
!           --------------------

IF (KORR == 1) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD) = PSCAL(JFP)*&
     &(PLSM(JFP)*PROW(JFP,KFLD) + (_ONE_-PLSM(JFP))*PSEA(JFP))
  ENDDO
ELSEIF (KORR == 2) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD) = PSCAL(JFP)*&
     &MAX(_ZERO_,PROW(JFP,KFLD))*&
     &PLSM(JFP)*MAX(_ZERO_,SIGN(_ONE_,PTT(JFP)-PSEA(JFP)))
  ENDDO
ELSEIF (KORR == 3) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD)=MIN(PMAX(JFP),MAX(PMIN(JFP),PROW(JFP,KFLD)))
    PROW(JFP,KFLD) = PSCAL(JFP)*&
     &(PLSM(JFP)*PROW(JFP,KFLD) + (_ONE_-PLSM(JFP))*PMAX(JFP))
  ENDDO
ELSEIF (KORR == 4) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD) = MAX(PMIN(JFP),PROW(JFP,KFLD))
  ENDDO
ELSEIF (KORR == 5) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD) = MAX(_ZERO_,SIGN(_ONE_,PROW(JFP,KFLD)-PTT(JFP)))
  ENDDO
ELSEIF (KORR == 6) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD)=MIN(PMAX(JFP),MAX(PMIN(JFP),PROW(JFP,KFLD)))
  ENDDO
ELSEIF (KORR == 7) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD) = PLSM(JFP)*MAX(PMIN(JFP),PROW(JFP,KFLD))&
     &+ (_ONE_-PLSM(JFP))*PSEA(JFP)
  ENDDO
ELSEIF (KORR == 8) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD)=PLSM(JFP)*&
     &MIN(PMAX(JFP),MAX(PMIN(JFP),PROW(JFP,KFLD)))&
     &+ (_ONE_-PLSM(JFP))*PSEA(JFP)
  ENDDO
ELSEIF (KORR == 9) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD)=PSCAL(JFP)*MIN(PMAX(JFP),MAX(PMIN(JFP),PROW(JFP,KFLD)))
  ENDDO
ELSEIF (KORR == 10) THEN
  DO JFP=KST,KEND
    PROW(JFP,KFLD)=MIN(PMAX(JFP),MAX(PMIN(JFP),PROW(JFP,KFLD)))
    PROW(JFP,KFLD)=PSCAL(JFP)*&
     &(PLSM(JFP)*PROW(JFP,KFLD) + (_ONE_-PLSM(JFP))*PSEA(JFP))
  ENDDO
ELSE
  CALL ABOR1(' FPHOR12 : INTERNAL ERROR ON KORR')
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPHOR12
