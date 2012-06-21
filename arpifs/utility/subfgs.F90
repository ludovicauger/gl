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
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2    ,&
 & SPA1     ,SP5A1  
USE YOMVAR   , ONLY : LTOVSCV, LMODERR   ,LTSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVX5
USE YOMANCS  , ONLY : RMDI
USE TRAJECTORY, ONLY: get_traj_spec
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR, SPMODERRFG, GPMODERRFG
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS
USE YOMTS , ONLY : TSCVX  ,TSCVX5

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jb,jf,jl,jj,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

!*    1.    SUBSTRACT THE TRAJECTORY at initial time FROM THE SP3 ARRAYS
!           ------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBFGS',0,ZHOOK_HANDLE)

CALL GSTATS(15,0)
CALL GET_TRAJ_SPEC(SP5A3,SP5A2,SP5A1)
CALL GSTATS(15,1)

!     3-D FIELDS

CALL GSTATS(1863,0)
SPA3(:,:,:) = SPA3(:,:,:) - SP5A3(:,:,:)

!     2-D FIELDS

IF(NPSP == 1) THEN
  SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP5A2(:,1:NFD2D)
ENDIF

!     Model error
IF (LMODERR) THEN
  SPMODERR%SP3D(:,:,:) = SPMODERR%SP3D(:,:,:) - SPMODERRFG%SP3D(:,:,:)
  SPMODERR%SP2D(:,:)   = SPMODERR%SP2D(:,:)   - SPMODERRFG%SP2D(:,:)

  DO jb=1,GPMODERR%NGPBLKS
    ilen=MIN(GPMODERR%NPROMA, GPMODERR%NGPTOT-(jb-1)*GPMODERR%NPROMA)
    DO jf=1,GPMODERR%NG3D
      DO jl=1,GPMODERR%NFLEVG
        DO jj=1,ilen
          GPMODERR%GP3D(jj,jl,jf,jb) = GPMODERR  %GP3D(jj,jl,jf,jb) &
                                   & - GPMODERRFG%GP3D(jj,jl,jf,jb)
        ENDDO
      ENDDO
    ENDDO
    DO jf=1,GPMODERR%NG2D
      DO jj=1,ilen
        GPMODERR%GP2D(jj,jf,jb)   = GPMODERR  %GP2D(jj,jf,jb) &
                                & - GPMODERRFG%GP2D(jj,jf,jb)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!     1-D FIELDS (MEAN WIND)

IF (LELAM) THEN
  SPA1(:,:) = SPA1(:,:) - SP5A1(:,:)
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

