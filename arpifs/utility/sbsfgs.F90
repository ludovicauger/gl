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
USE YOMDIMF  , ONLY : NFD2D
USE YOMMP    , ONLY : YRMP
USE YOMGEM   , ONLY : YRGEM
USE YOMSP    , ONLY : SPA3, SPA2, SPA1, SPA3INI, SPA2INI, SPA1INI
USE YOMSP5   , ONLY : SP5A3, SP5A2, SP5A1
USE YOMSPJB  , ONLY : SP7A3, SP7A2, SP7A1
USE YOMVAR   , ONLY : LTOVSCV, LPROPTL, LTSCV
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVX5
USE YOMANCS  , ONLY : RMDI
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL, YGFLC
USE YOMGMV5  , ONLY : YT5
USE YOMTS    , ONLY : TSCVX, TSCVX5
USE YOMTRAJ  , ONLY : LTRAJGP
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_SPEC, GET_TRAJ_GRID

IMPLICIT NONE
INTEGER(KIND=JPIM) :: JGFL, ISTEP0, IBL, ICEND, JKGLO
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFL5(:,:,:,:)
LOGICAL :: LLPRINT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm_gfl.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SBSFGS',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*    1.    SUBSTRACT THE TRAJECTORY at initial time FROM THE SP3 ARRAYS
!           ------------------------------------------------------------

LLPRINT=NPRINTLEV >= 1

ISTEP0=0

CALL GSTATS(15,0)
IF (.NOT. ASSOCIATED(SPA3INI) .OR. .NOT. LPROPTL) CALL GET_TRAJ_SPEC(SP5A3,SP5A2,SP5A1,ISTEP0)
CALL GSTATS(15,1)


CALL GSTATS(1863,0)
IF (LPROPTL .AND. ASSOCIATED(SPA3INI)) THEN
!     3-D FIELDS 
  SPA3(:,:,:) = SPA3(:,:,:) - SP7A3(:,:,:)-SPA3INI(:,:,:)
!     2-D FIELDS
  IF(YRMP%NPSP == 1) THEN
    SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP7A2(:,1:NFD2D)-SPA2INI(:,1:NFD2D)
  ENDIF
ELSE

!     3-D SPECTRAL FIELDS 
  SPA3(:,:,:) = SPA3(:,:,:) - SP5A3(:,:,:)
!     2-D SPECTRAL FIELDS
  IF(YRMP%NPSP == 1) THEN
    SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP5A2(:,1:NFD2D)
  ENDIF

!     3-D GRIDPOINT FIELDS

! temporary fix due to abort in GET_TRAJ_GRID for LTRAJGP=F
  IF (YGFL%NUMFLDS5 > 0 .AND. LTRAJGP ) THEN
    IF (LLPRINT) THEN
      WRITE(NULOUT,'(A,I4)') &
       & ' SBSFGS : STATISTICS FOR ALL GFL FIELDS',YGFL%NUMFLDS
       CALL GPNORM_GFL
    ENDIF
    ALLOCATE (ZGMV5(YRDIM%NPROMA,YRDIMV%NFLEVG,YT5%NDIM,YRDIM%NGPBLKS))
    ALLOCATE (ZGMV5S(YRDIM%NPROMA,YT5%NDIMS,YRDIM%NGPBLKS))
    ALLOCATE (ZGFL5(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM5,YRDIM%NGPBLKS))
    ZGMV5=0._JPRB
    ZGMV5S=0._JPRB
    ZGFL5=0._JPRB

    CALL GSTATS(1863,2)
    CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,KSTEP=ISTEP0)
    CALL GSTATS(1863,3)

    DO JGFL=1,YGFL%NUMFLDS
      IF (YGFLC(JGFL)%LT5 .AND. YGFLC(JGFL)%LGP) THEN
        DO JKGLO=1,YRGEM%NGPTOT,YRDIM%NPROMA
          ICEND=MIN(YRDIM%NPROMA,YRGEM%NGPTOT-JKGLO+1)
          IBL=(JKGLO-1)/YRDIM%NPROMA+1
          GFL(1:ICEND,:,YGFLC(JGFL)%MP,IBL) = &
               & GFL(1:ICEND,:,YGFLC(JGFL)%MP,IBL)- &
               & ZGFL5(1:ICEND,:,YGFLC(JGFL)%MP,IBL)
        ENDDO
!       GFL(:,:,YGFLC(JGFL)%MP,:) = &
!              & GFL(:,:,YGFLC(JGFL)%MP,:)-ZGFL5(:,:,YGFLC(JGFL)%MP,:)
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
  IF  (LPROPTL .AND. ASSOCIATED(SPA1INI)) THEN
    SPA1(:,:) = SPA1(:,:) - SP7A1(:,:)-SPA1INI(:,:)
  ELSE
    SPA1(:,:) = SPA1(:,:) - SP5A1(:,:)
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
END SUBROUTINE SBSFGS
