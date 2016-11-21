SUBROUTINE SBS5TO3(YDGEOMETRY,YDFIELDS,YDGMV5)

!**** *SBS5TO3* - ROUTINE TO SUBSTRACT SP5 TO SPA3 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SBS5TO3*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      F. Rabier  *ECMWF*
!      ORIGINAL : 96-10-10

!     MODIFICATIONS.
!     --------------
!      P. Brousseau : 07-05-09 spectral Jb fields but model state in grid point space
!      M. Fisher 15-Feb-2013 CVA_DATA
!      O. Marsden   Aug 2016 Replace use of SPA3 by YDFIELDS%YRSPEC
!     ------------------------------------------------------------------

USE GEOMETRY_MOD        , ONLY : GEOMETRY
USE FIELDS_MOD          , ONLY : FIELDS
USE YOMGMV              , ONLY : TGMV
USE PARKIND1            , ONLY : JPIM, JPRB
USE YOMHOOK             , ONLY : LHOOK, DR_HOOK
USE YOMDIMF             , ONLY : YRDIMF
USE YOMSP5              , ONLY : SPA5
USE YOMCT0              , ONLY : LELAM
USE YOM_YGFL            , ONLY : YGFL
USE YOMCVA              , ONLY : CVA_DATA
USE TRAJECTORY_MOD      , ONLY : GET_TRAJ_GRID
USE YOMTRAJ             , ONLY : TRAJEC
USE GRIDPOINT_FIELDS_MIX, ONLY : ASSIGNMENT(=)
USE SPECTRAL_FIELDS_MOD , ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS),   INTENT(INOUT) :: YDFIELDS
TYPE(TGMV),     INTENT(INOUT) :: YDGMV5

REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFL5(:,:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SBS5TO3',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YDGFL=>YDFIELDS%YRGFL, YDGMV=>YDFIELDS%YRGMV, YDSP=>YDFIELDS%YRSPEC)
ASSOCIATE(NDIM5=>YGFL%NDIM5, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & GFL=>YDGFL%GFL, &
 & YT5=>YDGMV5%YT5, &
 & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

!*    1.    SUB SP5Ax to SPAx.
!           ------------------

YDFIELDS%YRSPEC%VOR(:,:) = YDFIELDS%YRSPEC%VOR(:,:) - SPA5%VOR(:,:)   !! were SPA3
YDFIELDS%YRSPEC%DIV(:,:) = YDFIELDS%YRSPEC%DIV(:,:) - SPA5%DIV(:,:)
YDFIELDS%YRSPEC%T(:,:)   = YDFIELDS%YRSPEC%T(:,:)   - SPA5%T(:,:)

IF ( YQ%LSP) THEN
  YDFIELDS%YRSPEC%Q(:,:) = YDFIELDS%YRSPEC%Q(:,:) - SPA5%Q(:,:)
ENDIF

IF (YO3%LSP) THEN
  YDFIELDS%YRSPEC%O3(:,:)   = YDFIELDS%YRSPEC%O3(:,:)   - SPA5%O3(:,:)
ENDIF

! If humidity Jb field is spectral but model state is in grid point space
! Get initial time grid point trajectory and subtract them from fields
 
IF ((NS3D<CVA_DATA%NVA3D) .AND. (YQ%LGP)) THEN
    ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    ALLOCATE (ZGFL5(NPROMA,NFLEVG,NDIM5,NGPBLKS))
    ZGMV5=0._JPRB
    ZGMV5S=0._JPRB
    ZGFL5=0._JPRB
    CALL GET_TRAJ_GRID(YDGEOMETRY,TRAJEC(0),YDGMV,YDGMV5,ZGMV5,ZGMV5S,ZGFL5,1)
    GFL(:,:,YQ%MP,:)=GFL(:,:,YQ%MP,:)-ZGFL5(:,:,YQ%MP,:)
    DEALLOCATE(ZGMV5)
    DEALLOCATE(ZGMV5S)
    DEALLOCATE(ZGFL5)
ENDIF

IF(NPSP == 1) THEN
  YDFIELDS%YRSPEC%SP2D(:,1:NFD2D) = YDFIELDS%YRSPEC%SP2D(:,1:NFD2D) - SPA5%SP2D(:,1:NFD2D)
ENDIF

IF (LELAM) YDFIELDS%YRSPEC%SP1D(:,:) = YDFIELDS%YRSPEC%SP1D(:,:) - SPA5%SP1D(:,:)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SBS5TO3',1,ZHOOK_HANDLE)

END SUBROUTINE SBS5TO3
