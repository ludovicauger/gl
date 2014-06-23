SUBROUTINE SBSFGS

!**** *SBSFGS* - Routine to SUBSTRACT FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SBSFGS*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      F. RABIER  *ECMWF* (copied from ADDFGS)
!      Original : 94-06-24

!     Modifications.
!     --------------
!      Modified : 01-08-20 C. Fischer - get mean wind for LAM/Var
!      G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      G. Radnoti :  03-Dec-2004 Backward propagation in 3DFGAT
!      A.Trojakova   2-Jul-2006  Phasing CY31T1 (fix for ALADIN 3DVAR)
!      F. Vana       5-Dec-2013 arguments update for GET_TRAJ_SPEC
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM, NPRINTLEV
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOMSP    , ONLY : SPA3, SPAINI
USE YOMSP5   , ONLY : SPA5
USE YOMSPJB  , ONLY : SPA7
USE YOMVAR   , ONLY : LTOVSCV, LPROPTL, LTSCV
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVX5
USE YOMANCS  , ONLY : RMDI
USE YOMGFL   , ONLY : YRGFL
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV5  , ONLY : YRGMV5
USE YOMTS    , ONLY : TSCVX, TSCVX5
USE YOMTRAJ  , ONLY : LTRAJGP
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_SPEC, GET_TRAJ_GRID
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE
INTEGER(KIND=JPIM) :: JGFL, ISTEP0, IBL, ICEND, JKGLO
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFL5(:,:,:,:)
LOGICAL :: LLPRINT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm_gfl.intfb.h"

!     ------------------------------------------------------------------
ASSOCIATE(YCOMP=>YGFL%YCOMP, &
 & NFD2D=>YRDIMF%NFD2D)
IF (LHOOK) CALL DR_HOOK('SBSFGS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    SUBSTRACT THE TRAJECTORY at initial time FROM THE SP3 ARRAYS
!           ------------------------------------------------------------

LLPRINT=NPRINTLEV >= 1

ISTEP0=0

CALL GSTATS(15,0)
IF (.NOT. ASSOCIATED(SPAINI%SP3D) .OR. .NOT. LPROPTL) &
  & CALL GET_TRAJ_SPEC(SPA5,ISTEP0)
CALL GSTATS(15,1)


CALL GSTATS(1863,0)
IF (LPROPTL .AND. ASSOCIATED(SPAINI%SP3D)) THEN
!     3-D FIELDS 
  SPA3%SP3D(:,:,:) = SPA3%SP3D(:,:,:) - SPA7%SP3D(:,:,:)-SPAINI%SP3D(:,:,:)
!     2-D FIELDS
  IF(YRMP%NPSP == 1) THEN
    SPA3%SP2D(:,1:NFD2D) = SPA3%SP2D(:,1:NFD2D) - SPA7%SP2D(:,1:NFD2D)-SPAINI%SP2D(:,1:NFD2D)
  ENDIF
ELSE

!     3-D SPECTRAL FIELDS 
  SPA3%SP3D(:,:,:) = SPA3%SP3D(:,:,:) - SPA5%SP3D(:,:,:)
!     2-D SPECTRAL FIELDS
  IF(YRMP%NPSP == 1) THEN
    SPA3%SP2D(:,1:NFD2D) = SPA3%SP2D(:,1:NFD2D) - SPA5%SP2D(:,1:NFD2D)
  ENDIF

!     3-D GRIDPOINT FIELDS

! temporary fix due to abort in GET_TRAJ_GRID for LTRAJGP=F
  IF (YGFL%NUMFLDS5 > 0 .AND. LTRAJGP ) THEN
    IF (LLPRINT) THEN
      WRITE(NULOUT,'(A,I4)') &
       & ' SBSFGS : STATISTICS FOR ALL GFL FIELDS',YGFL%NUMFLDS
       CALL GPNORM_GFL
    ENDIF
    ALLOCATE (ZGMV5(YRDIM%NPROMA,YRDIMV%NFLEVG,YRGMV5%YT5%NDIM,YRDIM%NGPBLKS))
    ALLOCATE (ZGMV5S(YRDIM%NPROMA,YRGMV5%YT5%NDIMS,YRDIM%NGPBLKS))
    ALLOCATE (ZGFL5(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM5,YRDIM%NGPBLKS))
    ZGMV5=0._JPRB
    ZGMV5S=0._JPRB
    ZGFL5=0._JPRB

    CALL GSTATS(1863,2)
    CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,KSTEP=ISTEP0)
    CALL GSTATS(1863,3)

    DO JGFL=1,YGFL%NUMFLDS
      IF (YCOMP(JGFL)%LT5 .AND. YCOMP(JGFL)%LGP) THEN
        DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
          ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/YRDIM%NPROMA+1
          YRGFL%GFL(1:ICEND,:,YCOMP(JGFL)%MP,IBL) = &
               & YRGFL%GFL(1:ICEND,:,YCOMP(JGFL)%MP,IBL)- &
               & ZGFL5(1:ICEND,:,YCOMP(JGFL)%MP,IBL)
        ENDDO
!       YRGFL%GFL(:,:,YCOMP(JGFL)%MP,:) = &
!              & YRGFL%GFL(:,:,YCOMP(JGFL)%MP,:)-ZGFL5(:,:,YCOMP(JGFL)%MP,:)
      ENDIF
    ENDDO
    DEALLOCATE(ZGMV5)
    DEALLOCATE(ZGMV5S)
    DEALLOCATE(ZGFL5)
    IF (LLPRINT) THEN
      WRITE(NULOUT,'(A,I4)') &
       & ' SBSFGS : STATISTICS FOR ALL GFL FIELDS',YGFL%NUMFLDS
      CALL GPNORM_GFL
    ENDIF
  ENDIF

ENDIF

!     1-D FIELDS (MEAN WIND)

IF (LELAM) THEN
  IF  (LPROPTL .AND. ASSOCIATED(SPAINI%SP1D)) THEN
    SPA3%SP1D(:,:) = SPA3%SP1D(:,:) - SPA7%SP1D(:,:)-SPAINI%SP1D(:,:)
  ELSE
    SPA3%SP1D(:,:) = SPA3%SP1D(:,:) - SPA5%SP1D(:,:)
  ENDIF
ENDIF

!     TOVS CONTROL VARIABLE
IF(LTOVSCV) THEN
  WHERE(TOVSCVX5(:,:) /= RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVX5(:,:)
ENDIF
!     TS CONTROL VARIABLE
IF (LTSCV) THEN
  WHERE(TSCVX5(:) /= RMDI) TSCVX(:)=TSCVX(:)-TSCVX5(:)
ENDIF

CALL GSTATS(1863,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SBSFGS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SBSFGS
