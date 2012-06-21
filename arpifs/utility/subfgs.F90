SUBROUTINE SUBFGS

!**** *SUBFGS* - Routine to SUBSTRACT FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUBFGS*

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
!        F. RABIER  *ECMWF* (copied from ADDFGS)

!     Modifications.
!     --------------
!        Original : 94-06-24
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 96-05-05 L. Isaksen - Adapted for Message Passing
!        Modified : 97-11-13 JN.Thepaut - introducing NFD2D 
!        Modified : 97-05-23 L. Dragulanescu -- 3DVAR ALADIN
!        Modified : 98-07-06 E.Andersson- TOVS control variable
!        Modified : 00-08-04 Y.Tremolet - use module TRAJECTORY
!        Modified : 01-08-20 C. Fischer - get mean wind for LAM/Var
!        G. Desroziers : 02-09-16 also treat Aladin mean wind trajectory
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        G. Radnoti :  03-Dec-2004 Backward propagation in 3DFGAT
!        Y.Tremolet    24-Jul-2004 Model Error
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFD2D, NFLEVG, NPROMA, NGPBLKS, NS3D
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2    ,&
 & SPA1     ,SP5A1   ,SPA3INI  ,SPA2INI  ,SPA1INI  ,&
 & SP7A3    , SP7A2  ,SP7A1  
USE YOMVAR   , ONLY : LTOVSCV, LMODERR, LPROPTL, LTSCV
USE YOMTVRAD , ONLY : TOVSCVX, TOVSCVX5
USE YOMANCS  , ONLY : RMDI
USE TRAJECTORY, ONLY: GET_TRAJ_SPEC, GET_TRAJ_GRID
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ, YO3
USE YOMGMV   , ONLY : YT5
USE YOMCVA   , ONLY : NVA3D
USE MODEL_ERROR, ONLY: NCOMP_MODERR, SPMODERR, GPMODERR, SPFGMODERR, GPFGMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS
USE YOMTS , ONLY : TSCVX  ,TSCVX5

IMPLICIT NONE
INTEGER(KIND=JPIM) :: JJ, JGFL, ISTEP0
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5S(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGFL5(:,:,:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gpnorm3.intfb.h"

!     ------------------------------------------------------------------

!*    1.    SUBSTRACT THE TRAJECTORY at initial time FROM THE SP3 ARRAYS
!           ------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBFGS',0,ZHOOK_HANDLE)

CALL GSTATS(15,0)
IF (.NOT. ALLOCATED(SPA3INI) .OR. .NOT. LPROPTL) CALL GET_TRAJ_SPEC(SP5A3,SP5A2,SP5A1)
CALL GSTATS(15,1)


CALL GSTATS(1863,0)
IF (LPROPTL .AND. ALLOCATED(SPA3INI)) THEN
!     3-D FIELDS 
  SPA3(:,:,:) = SPA3(:,:,:) - SP7A3(:,:,:)-SPA3INI(:,:,:)
!     2-D FIELDS
  IF(NPSP == 1) THEN
    SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP7A2(:,1:NFD2D)-SPA2INI(:,1:NFD2D)
  ENDIF
ELSE
!     3-D FIELDS

  SPA3(:,:,:) = SPA3(:,:,:) - SP5A3(:,:,:)
!     2-D FIELDS
  IF(NPSP == 1) THEN
    SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP5A2(:,1:NFD2D)
  ENDIF

!   If Jb fields are spectral but model state is in grid point space
!   Get initial time grid point trajectory and subtract them from fields
  IF (NS3D<NVA3D .AND. (YQ%LGP.AND.YQ%LSPJB).OR.(YO3%LGP.AND.YO3%LSPJB)) THEN
    IF (YGFL%NUMFLDS > 0) THEN
      WRITE(20,'(A,I4)') &
       & ' SUBFGS : STATISTICS FOR ALL GFL FIELDS',YGFL%NUMFLDS
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LGP) THEN
          WRITE(20,'(A)') YGFLC(JGFL)%CNAME
          CALL GPNORM3 (GFL,YGFL%NDIM,JGFL)
        ENDIF
      ENDDO
    ENDIF
    ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
    ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
    ALLOCATE (ZGFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
    ISTEP0=0
    CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,ISTEP0)
    GFL(:,:,YQ%MP,:)=GFL(:,:,YQ%MP,:)-ZGFL5(:,:,YQ%MP,:)
    IF (YO3%LGP) GFL(:,:,YO3%MP,:)=GFL(:,:,YO3%MP,:)-ZGFL5(:,:,YO3%MP,:)
    DEALLOCATE(ZGMV5)
    DEALLOCATE(ZGMV5S)
    DEALLOCATE(ZGFL5)
  
    IF (YGFL%NUMFLDS > 0) THEN
      WRITE(20,'(A,I4)') &
       & ' SUBFGS : STATISTICS FOR ALL GFL FIELDS',YGFL%NUMFLDS
      DO JGFL=1,YGFL%NUMFLDS
        IF(YGFLC(JGFL)%LGP) THEN
          WRITE(20,'(A)') YGFLC(JGFL)%CNAME
          CALL GPNORM3 (GFL,YGFL%NDIM,JGFL)
        ENDIF
      ENDDO
    ENDIF
  ENDIF

ENDIF
!     Model error
IF (LMODERR) THEN
  DO jj=1,NCOMP_MODERR
    CALL SELF_SUB(SPMODERR(jj),SPFGMODERR(jj))
    CALL SELF_SUB(GPMODERR(jj),GPFGMODERR(jj))
  ENDDO
ENDIF

!     1-D FIELDS (MEAN WIND)

IF (LELAM) THEN
  IF  (LPROPTL .AND. ALLOCATED(SPA1INI)) THEN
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

IF (LHOOK) CALL DR_HOOK('SUBFGS',1,ZHOOK_HANDLE)
END SUBROUTINE SUBFGS

