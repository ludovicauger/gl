SUBROUTINE SUCSLINT(LDSLHD,LDRSPLINE,LDVSPLIP,LDHV,LDQM,LDQMH,&
  & CDSLINT)

#ifdef DOC
!**** *SUCSLINT*   - Set kind of semi-Lagrangian interpolation
!                    of GFL fields.

!     Purpose.
!     --------
!           Set the kind of SL interpolation for a given
!           GFL field.

!**   Interface.
!     ----------
!        *CALL* *SUCSLINT(...)

!        Explicit arguments :
!        --------------------
!       Input:
!        LDSLHD    -  key to activate SLHD. 
!        LDRSPLINE -  key to use 4-points splines for the high order
!                     interpolation in SL.
!        LDVSPLIP  -  key to use vertical monotonic spline for the
!                     high order SL interpolation.
!        LDHV      -  key to use vertical hermite cubic interpolation
!                     for the high order SL interpolation.
!        LDQM      -  key to use quasi-monotonic interpolator for
!                     the high order SL interpolation.
!        LDQMH     -  key to use horizontally quasi-monotonic interpolator
!                     for the high order SL interpolation.
!       Output:
!        CDSLINT   -  the name of the resulting SL interpolation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Called by SUDYN

!     Reference.
!     ----------
!        Documentation about SL advection

!     Author.
!     -------
!        Filip VANA and Karim YESSAD
!        Meteo-France

! Modifications
! -------------
!   Original : NOVEMBER 2004
!------------------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN)            :: LDSLHD
LOGICAL,INTENT(IN)            :: LDRSPLINE
LOGICAL,INTENT(IN)            :: LDVSPLIP
LOGICAL,INTENT(IN)            :: LDHV
LOGICAL,INTENT(IN)            :: LDQM
LOGICAL,INTENT(IN)            :: LDQMH
CHARACTER(LEN=12),INTENT(OUT) :: CDSLINT

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCSLINT',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.   SET GFL KIND OF SL INTERPOLATION
!             --------------------------------

IF(LDSLHD) THEN

!* SLHD interpolations

  IF(LDRSPLINE) THEN
    IF(LDQM) THEN
      CDSLINT='LAITSLDSPQM '
    ELSEIF(LDQMH) THEN
      CDSLINT='LAITSLDSPQMH'
    ELSE
      CDSLINT='LAITSLDSP   '
    ENDIF
  ELSE
    IF(LDQM) THEN
      CDSLINT='LAITSLDQM   '
    ELSEIF(LDQMH) THEN
      CDSLINT='LAITSLDQMH  '
    ELSE
      CDSLINT='LAITSLD     '
    ENDIF
  ENDIF

ELSE

!*  non SLHD interpolations

  IF(LDRSPLINE) THEN
    IF(LDQM) THEN
      CDSLINT='LAITSPQM    '
    ELSEIF(LDQMH) THEN
      CDSLINT='LAITSPQMH   '
    ELSE
      CDSLINT='LAITSP      '
    ENDIF
  ELSEIF(LDVSPLIP) THEN
      CDSLINT='LAITVSPCQM  '
  ELSEIF(LDHV) THEN
    IF(LDQM) THEN
      CDSLINT='LAIHVTQM    '
    ELSEIF(LDQMH) THEN
      CDSLINT='LAIHVTQMH   '
    ELSE
      CDSLINT='LAIHVT      '
    ENDIF
  ELSE
    IF(LDQM) THEN
      CDSLINT='LAITQM      '
    ELSEIF(LDQMH) THEN
      CDSLINT='LAITQMH     '
    ELSE
      CDSLINT='LAITRI      '
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCSLINT',1,ZHOOK_HANDLE)
END SUBROUTINE SUCSLINT
