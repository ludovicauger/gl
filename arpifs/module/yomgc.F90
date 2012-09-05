MODULE YOMGC

!-------------------------------------------------------------------------------
! Module for grid-point horizontal geometry

! Modifications
! -------------
!     M. Fisher   7-March-2012 Use DEALLOCATE_IF_ASSOCIATED
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!PRIVATE
!PUBLIC TGSGEOM, DEALLO_TGSGEOM

!     ------------------------------------------------------------------
!*    Grid point horizontal geometry: structure TGSGEOM

! RCORI      : Coriolis parameter "f = 2 Omega sin(theta)".
! RCORIC     : 2 Omega cos(theta).
! GEMU       : sine of geographic latitude "sin(theta)".
! GSQM2      : cosine of geographic latitude "cos(theta)".
! GELAM      : geographic longitude "lambda".
! GELAT      : geographic latitude "theta".
! GECLO      : cosine of geographic longitude "cos(lambda)".
! GESLO      : sine of geographic longitude "sin(lambda)".
! GM         : mapping factor "M".
! GMAPPA     : approximation of M**2 or RSTRET**2 according to model geometry.
! GOMVRL     : zonal component of vector "2 vec(Omega) wedge a vec(k)".
! GOMVRM     : meridian component of vector "2 vec(Omega) wedge a vec(k)".
! GNORDL     : zonal component "gnordl" of unit vector directed towards the geographic Northern pole.
! GNORDM     : meridian component "gnordm" of unit vector directed towards the geographic Northern pole.
! GNORDLCL   : zonal component of vector "rssavnabla gnordl".
! GNORDMCL   : zonal component of vector "rssavnabla gnordm".
! GNORDMCM   : meridian component of vector "rssavnabla gnordm".
! GAW        : Gaussian weight.
! NGPLAT     : DM-global number of the Gaussian grid latitude.
! NUNIQUEGP  : pointer array (see computation in sugem2.F90).

TYPE TGSGEOM
  REAL(KIND=JPRB),POINTER :: RCORI(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RCORIC(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: GEMU(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: GSQM2(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: GELAM(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: GELAT(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: GECLO(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: GESLO(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: GM(:)        => NULL()
  REAL(KIND=JPRB),POINTER :: GMAPPA(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: GOMVRL(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: GOMVRM(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: GNORDL(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: GNORDM(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: GNORDLCL(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: GNORDMCL(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: GNORDMCM(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: GAW(:)       => NULL()
  INTEGER(KIND=JPIM),POINTER :: NGPLAT(:)    => NULL()
  INTEGER(KIND=JPIM),POINTER :: NUNIQUEGP(:) => NULL()
END TYPE TGSGEOM
  
! define blocked and non-blocked (_NB) structures
! note that the blocked structure YRGSGEOM will be initialised to point into 
! the non-blocked structure YRGSGEOM_NB
TYPE(TGSGEOM),POINTER :: YRGSGEOM(:) => NULL()
TYPE(TGSGEOM)         :: YRGSGEOM_NB

! YRGSGEOMAD and YRGSGEOMAD_NB are required for LSLADREP=T adjoint
! note that the blocked structure YRGSGEOMAD will be initialised to point into 
! the non-blocked structure YRGSGEOMAD_NB
TYPE(TGSGEOM),POINTER :: YRGSGEOMAD(:) => NULL()
TYPE(TGSGEOM)         :: YRGSGEOMAD_NB

!     ------------------------------------------------------------------
!*    Other horizontal geometry quantities:

! SLHDP   :    Factor of the actual model resolution, i.e.
!              - for plane geometry: = sqrt( (ELX/NMSMAX)^2 + (ELY/NSMAX)^2 )
!              - for spherical geometry: = 2 Pi sqrt( a**2 / (NSMAX*(NSMAX+1)) )

REAL(KIND=JPRB) :: SLHDP

!     ------------------------------------------------------------------
!*    Orography: structure TOROG

! OROG       : grid-point surface orography "Phi_s".
! OROGL      : zonal component of "grad Phi_s".
! OROGM      : meridian component of "grad Phi_s".
! OROGLL,OROGMM,OROGLM: second-order reduced derivatives of surface orography.

TYPE TOROG
  REAL(KIND=JPRB),POINTER :: OROG(:)      => NULL()
  REAL(KIND=JPRB),POINTER :: OROGL(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: OROGM(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: OROGLL(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: OROGMM(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: OROGLM(:)    => NULL()
END TYPE TOROG

TYPE(TOROG),POINTER :: YROROG(:) => NULL()

! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------


SUBROUTINE DEALLO_TGSGEOM(YDGSGEOM)
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TGSGEOM),POINTER, INTENT(INOUT) :: YDGSGEOM(:)
INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGC:DEALLO_TGSGEOM',0,ZHOOK_HANDLE)
IF(ASSOCIATED(YDGSGEOM))THEN
  DO J=1,SIZE(YDGSGEOM)
    NULLIFY(YDGSGEOM(J)%RCORI    )
    NULLIFY(YDGSGEOM(J)%RCORIC   )
    NULLIFY(YDGSGEOM(J)%GEMU     )
    NULLIFY(YDGSGEOM(J)%GSQM2    )
    NULLIFY(YDGSGEOM(J)%GELAM    )
    NULLIFY(YDGSGEOM(J)%GELAT    )
    NULLIFY(YDGSGEOM(J)%GECLO    )
    NULLIFY(YDGSGEOM(J)%GESLO    )
    NULLIFY(YDGSGEOM(J)%GM       )
    NULLIFY(YDGSGEOM(J)%GMAPPA   )
    NULLIFY(YDGSGEOM(J)%GOMVRL   )
    NULLIFY(YDGSGEOM(J)%GOMVRM   )
    NULLIFY(YDGSGEOM(J)%GNORDL   )
    NULLIFY(YDGSGEOM(J)%GNORDM   )
    NULLIFY(YDGSGEOM(J)%GNORDLCL )
    NULLIFY(YDGSGEOM(J)%GNORDMCL )
    NULLIFY(YDGSGEOM(J)%GNORDMCM )
    NULLIFY(YDGSGEOM(J)%GAW      )
    NULLIFY(YDGSGEOM(J)%NGPLAT   )
    NULLIFY(YDGSGEOM(J)%NUNIQUEGP)
  ENDDO
  DEALLOCATE(YDGSGEOM)
ENDIF
IF (LHOOK) CALL DR_HOOK('YOMGC:DEALLO_TGSGEOM',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TGSGEOM

! ------------------------------------------------------------------

SUBROUTINE DEALLO_TGSGEOM_NB(YDGSGEOM)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TGSGEOM), INTENT(INOUT) :: YDGSGEOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGC:DEALLO_TGSGEOM_NB',0,ZHOOK_HANDLE)
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%RCORI    )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%RCORIC   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GEMU     )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GSQM2    )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GELAM    )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GELAT    )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GECLO    )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GESLO    )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GM       )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GMAPPA   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GOMVRL   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GOMVRM   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GNORDL   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GNORDM   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GNORDLCL )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GNORDMCL )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GNORDMCM )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%GAW      )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%NGPLAT   )
CALL DEALLOCATE_IF_ASSOCIATED(YDGSGEOM%NUNIQUEGP)
IF (LHOOK) CALL DR_HOOK('YOMGC:DEALLO_TGSGEOM_NB',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TGSGEOM_NB

! ------------------------------------------------------------------

SUBROUTINE DEALLO_TOROG(YDOROG)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TOROG),POINTER :: YDOROG(:)
INTEGER(KIND=JPIM) :: J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('YOMGC:DEALLO_TOROG',0,ZHOOK_HANDLE)
IF(ASSOCIATED(YDOROG))THEN
  DO J=1,SIZE(YDOROG)
    CALL DEALLOCATE_IF_ASSOCIATED(YDOROG(J)%OROG     )
    CALL DEALLOCATE_IF_ASSOCIATED(YDOROG(J)%OROGL    )
    CALL DEALLOCATE_IF_ASSOCIATED(YDOROG(J)%OROGM    )
    CALL DEALLOCATE_IF_ASSOCIATED(YDOROG(J)%OROGLL   )
    CALL DEALLOCATE_IF_ASSOCIATED(YDOROG(J)%OROGMM   )
    CALL DEALLOCATE_IF_ASSOCIATED(YDOROG(J)%OROGLM   )
  ENDDO
  DEALLOCATE(YDOROG)
ENDIF
IF (LHOOK) CALL DR_HOOK('YOMGC:DEALLO_TOROG',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLO_TOROG

!      ----------------------------------------------------------------

END MODULE YOMGC
