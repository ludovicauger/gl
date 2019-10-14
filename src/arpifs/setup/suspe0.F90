SUBROUTINE SUSPE0(YDGEOMETRY,YDDIMF,YDSPEC)

!**** *SUSPE0*  - Initialize the spectral fields to 0.

!     Purpose.
!     --------
!           Initialize spectral fields to 0.

!**   Interface.
!     ----------
!        *CALL* *SUSPE0*

!        Explicit arguments :
!        --------------------
!        YDGEOMETRY
!        YDSPEC  (replaces the previously implicit argument SPA3)


!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-12-14

!     Modifications.
!     --------------
!      O.Marsden     August 2016 Work on explicit spectral field argument
!      K. Yessad (Dec 2016): Prune obsolete options.
!      -------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : TDIMF
USE YOMACV   , ONLY : LJB_ACV
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!      -----------------------------------------------------------------
IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(TDIMF)          ,INTENT(INOUT) :: YDDIMF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!      -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPE0',0,ZHOOK_HANDLE)
ASSOCIATE(YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFD2D=>YDDIMF%NFD2D,NPSP=>YDMP%NPSP)
!      -----------------------------------------------------------------

!*       1.    Initialize spectral fields
!              ---------------------------

YDSPEC%SP3D(:,:,:)=0.0_JPRB

IF(NPSP == 1)THEN
  IF(LJB_ACV) THEN 
    YDSPEC%SP2D(:,1)=0.0_JPRB
    YDSPEC%SP2D(:,3:)=0.0_JPRB
  ELSE 
    YDSPEC%SP2D(:,1:NFD2D)=0.0_JPRB
  ENDIF
ENDIF

!      -----------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPE0',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPE0
