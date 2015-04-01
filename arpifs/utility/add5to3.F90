SUBROUTINE ADD5TO3

!**** *ADD5TO3* - ROUTINE TO ADD SP3 AND SP5 SPECTRAL ARRAYS

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      W. HECKLEY  *ECMWF*
!      ORIGINAL : 91-02-20

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      P.Brousseau   09-May-2007 spectral Jb fields but model state in grid point space
!        O.Riviere:  Nov 2010 Sum on SPGFL done only if pointer allocated
!      M.Fisher      15-Feb-2013 CVA_DATA
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP    , ONLY : YRMP
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMCT0   , ONLY : LELAM
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_GRID
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV5  , ONLY : YRGMV5
USE YOMCVA   , ONLY : CVA_DATA
USE YOMGEM   , ONLY : YRGEM
USE YOMVAR   , ONLY : LTWANA
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

INTEGER(KIND=JPIM) :: ISTEP0, IBL, ICEND, JKGLO, JROF, JLEV
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFL5(:,:,:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    ADD SP5Ax to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ADD5TO3',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM5=>YGFL%NDIM5, NUMSPFLDS=>YGFL%NUMSPFLDS, YQ=>YGFL%YQ, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & NFD2D=>YRDIMF%NFD2D, NS3D=>YRDIMF%NS3D, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & GFL=>YRGFL%GFL, &
 & YT5=>YRGMV5%YT5, &
 & NPSP=>YRMP%NPSP)
SPA3%VOR(:,:) = SPA3%VOR(:,:) + SPA5%VOR(:,:)
SPA3%DIV(:,:) = SPA3%DIV(:,:) + SPA5%DIV(:,:)
SPA3%T(:,:)   = SPA3%T(:,:)   + SPA5%T(:,:)
IF (NUMSPFLDS >0) THEN
  SPA3%GFL(:,:,:)   = SPA3%GFL(:,:,:)   + SPA5%GFL(:,:,:)
ENDIF

! If humidity Jb field is spectral but model state is in grid point space
! Get initial time grid point trajectory and add to delta values
IF ((NS3D<CVA_DATA%NVA3D) .AND. (YQ%LGP)) THEN
  ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
  ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
  ALLOCATE (ZGFL5(NPROMA,NFLEVG,NDIM5,NGPBLKS))
  ZGMV5=0._JPRB
  ZGMV5S=0._JPRB
  ZGFL5=0._JPRB
  ISTEP0=0
  CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,ISTEP0)
  GFL(:,:,YQ%MP,:)=GFL(:,:,YQ%MP,:)+ZGFL5(:,:,YQ%MP,:)
  DEALLOCATE(ZGMV5)
  DEALLOCATE(ZGMV5S)
  DEALLOCATE(ZGFL5)

  IF (LTWANA) THEN
    IBL=0
    DO JKGLO=1,NGPTOT,NPROMA
      ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
      IBL=IBL+1
      DO JLEV=1,NFLEVG
        DO JROF=1,ICEND
          GFL(JROF,JLEV,YQ%MP,IBL)=MAX(GFL(JROF,JLEV,YQ%MP,IBL),0._JPRB)
        ENDDO
      ENDDO
    ENDDO
  ENDIF

ENDIF

IF(NPSP == 1) SPA3%SP2D(:,1:NFD2D) = SPA3%SP2D(:,1:NFD2D) + SPA5%SP2D(:,1:NFD2D)

IF (LELAM) SPA3%SP1D(:,:) = SPA3%SP1D(:,:) + SPA5%SP1D(:,:)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ADD5TO3',1,ZHOOK_HANDLE)
END SUBROUTINE ADD5TO3
