SUBROUTINE WRMLPP(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,CDCONF,YDSPEC,PTRAJEC)

!**** *WRMLPP*  - writes out the model level fields of the model

!     Purpose.
!     --------
!     Write out the model level fields of the model

!**   Interface.
!     ----------
!        *CALL* *WRMLPP(...)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------

!        Implicit arguments :      None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!        Note de travail ARPEGE NR 17

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 88-03-02

!     Modifications.
!     --------------
!      R. El Khatib 02-03-19 lagged Fourier diffusion before writing out
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K.Yessad (Dec 2003): cleaning of horizontal diffusion.
!      M.Hamrud      01-DEC-2003 CY28R1 Cleaning
!      R. El Khatib : 01-Mar-2012 LFPOS => LECFPOS
!      F. Vana  28-Nov-2013 : Redesigned trajectory handling
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL   , ONLY : TGFL
USE YOMGFL5  , ONLY : TGFL5
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LGRBOP   ,LECFPOS
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGFL5), INTENT(INOUT) :: YDGFL5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
TYPE(TRAJ_TYPE),OPTIONAL,INTENT(IN) :: PTRAJEC
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "wrmlppa.intfb.h"
#include "wrmlppg.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    CALL APPROPRIATE OUTPUT ROUTINE
!              -------------------------------

!*       1.1   GRIB OUTPUT

IF(LGRBOP.AND.(.NOT.LECFPOS)) THEN
  CALL WRMLPPG(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,YDSPEC, PTRAJEC=PTRAJEC)
ENDIF

!*       1.2   ARPEGE FILE OUTPUT

IF(.NOT.LGRBOP) THEN
  CALL WRMLPPA(YDGEOMETRY,YDGFL,YDGFL5,YDSURF,CDCONF)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRMLPP',1,ZHOOK_HANDLE)
END SUBROUTINE WRMLPP
