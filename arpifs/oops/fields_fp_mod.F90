MODULE FIELDS_FP_MOD

  !**** *FIELDS_FP_MOD*  - Fullpos driver for OOPS

  !     Purpose.
  !     --------
  !         To change the resolution of a FIELDS object with fullpos

  !**   Interface.
  !     ----------
  !        *CALL* *FIELDS_FP_CHGE_RESOL

  !        Explicit arguments :
  !        --------------------
  !          YDFIELDS_IN  : input FIELDS object (increments if present(YDFIELDS_BASE))
  !          YDFIELDS_OUT : ouput FIELDS object (increments if present(YDFIELDS_BASE))

  !        Implicit arguments :
  !        --------------------
  !        None

  !     Method.
  !     -------

  !     Externals.
  !     ----------

  !     Reference.
  !     ----------
  !        ECMWF Research Department documentation of the IFS

  !     Author.
  !     -------
  !      R. El Khatib *METEO-FRANCE* 15-Jun-2018

  !     Modifications.
  !     ------------------------------------------------------------------

  IMPLICIT NONE
  PRIVATE

  PUBLIC :: FIELDS_FP_CHGE_RESOL

! ------------------------------------------------------------------------------
CONTAINS
  ! ------------------------------------------------------------------------------

  SUBROUTINE FIELDS_FP_CHGE_RESOL(SELF,RHS)

    !**** *FIELDS_FP_CHGE_RESOL*  - OOPS driver for FIELDS_FP_CHANGE_RESOL

    !     Purpose.
    !     --------
    !        Run FullPos setup and call FIELDSFPCHANGERESOL

    !**   Interface.
    !     ----------
    !        *CALL* *FIELDS_FP_CHGE_RESOL

    !        Explicit arguments :
    !        --------------------
    !          RHS  : input FIELDS object
    !          SELF : ouput FIELDS object

    !        Implicit arguments :
    !        --------------------
    !        None

    !     Method.
    !     -------
    !

    !     Externals.
    !     ----------

    !     Reference.
    !     ----------
    !        ECMWF Research Department documentation of the IFS

    !     Author.
    !     -------
    !      R. El Khatib *METEO-FRANCE* 04-Sep-2018

    !     Modifications.
    !     ------------------------------------------------------------------

    USE PARKIND1      , ONLY : JPIM, JPRB
    USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
    USE FULLPOS       , ONLY : TFPOS, TFPDATA
    USE YOMLUN        , ONLY : NULOUT, NULNAM
    USE GEOMETRY_MOD  , ONLY : GEOMETRY,GEOMETRY_SAME
    USE DATETIME_TMP_MOD
    USE FIELDS_MOD

    IMPLICIT NONE

    TYPE(FIELDS)      ,INTENT(INOUT) :: SELF
    TYPE(FIELDS)      ,INTENT(IN)    :: RHS

    TYPE(TFPOS)        :: YLFPOS
    TYPE(TFPDATA)      :: YLFPDATA
    TYPE(DATETIME_TMP) :: YLTIME
    INTEGER(KIND=JPIM) :: ITER, IMMCLI, IOS, IFPOS, KSECS
    CHARACTER(LEN=19)  :: CLNAM
    LOGICAL            :: LLOPENED, LLUPDSUW, LLSAME_RESOL

    REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "subfpos.intfb.h"
#include "sufpdata.intfb.h"
#include "fcttim.func.h"
#include "fields_fp_change_resol.intfb.h"

    !      -----------------------------------------------------------------

    IF (LHOOK) CALL DR_HOOK('FIELDS_FP_CHGE_RESOL',0,ZHOOK_HANDLE)

    LLSAME_RESOL = GEOMETRY_SAME(SELF%GEOM,RHS%GEOM)

    IF(LLSAME_RESOL) THEN
      CALL FIELDS_COPY(SELF,RHS)
    ELSE
      ! Point NULNAM to empty namelists
      INQUIRE(NULNAM,OPENED=LLOPENED)
      IF (LLOPENED) CLOSE(NULNAM)
      CLNAM='fp_change_resol.nam'
      OPEN(NULNAM,FILE=CLNAM,ACTION='READ',IOSTAT=IOS)
      IF (IOS /= 0) THEN
        CALL ABOR1('FIELDS_CHANGE_RESOL FAILED TO OPEN NAMELIST FILE: '//TRIM(CLNAM))
      ENDIF

      ! FullPos setup
      LLUPDSUW=.TRUE.
      ITER=0
      IFPOS=2

      CALL GETRIPSTEP(RHS%STATE_MODEL%YRML_GCONF%YRRIP%TSTEP,YLTIME,KSECS)
      IMMCLI=NMM(YLTIME%NDATE)
      CALL SUBFPOS(YLFPOS,RHS%GEOM,RHS%STATE_MODEL,IFPOS,YDPOSGEOMETRY=SELF%GEOM, &
        & YDPOSVAB=SELF%GEOM%YRVAB,CDNAM=CLNAM)
      CALL SUFPDATA(YLFPOS,RHS%GEOM,RHS%YRSURF,RHS%STATE_MODEL, &
        & IMMCLI,ITER,YLFPDATA,LDUPDSUW=LLUPDSUW)

      ! Change of resolution
      CALL FIELDS_ZEROS(SELF)
      CALL FIELDS_FP_CHANGE_RESOL(YLFPDATA,RHS,SELF)

    ! Free local memory in YLFPOS, YLFPDATA. TODO ?

    ENDIF

    IF (LHOOK) CALL DR_HOOK('FIELDS_FP_CHGE_RESOL',1,ZHOOK_HANDLE)
  !      -----------------------------------------------------------------

  END SUBROUTINE FIELDS_FP_CHGE_RESOL

END MODULE FIELDS_FP_MOD
