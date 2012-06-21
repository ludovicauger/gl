SUBROUTINE SUBBGS(PSPA3JB,PSPA2JB,PSPA1JB)

!**** *SUBBGS* - Routine to subtract the background

!     Purpose.
!     --------
!*          DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SPAxJB) AND
!*          THE BACKGROUND TRANSFORMED TO SPECTRAL SPACE (CURRENTLY IN SP7),
!*          STORING THE RESULTS IN SPAxJB

!**   Interface.
!     ----------
!        *CALL* *SUBBGS*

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
!        W. HECKLEY  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-01-08
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!        Modified : 95-06-06 L. Isaksen - Adapted for Message Passing
!        Modified : 98-07-06 E.Andersson- TOVS control variable
!        Modified : 03-09-29 C. Fischer - add Aladin mean wind
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        Y.Tremolet    27-Jul-2004 Model Error
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP    , ONLY : NPSP
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFLSUR, NSPEC2, NFD2D
USE YOMCVA   , ONLY : NVA3D,  NVA2D,  NVA1D
USE YOMSP    , ONLY : SP7A3  ,SP7A2  ,SP7A1  
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE MODEL_ERROR, ONLY: NCOMP_MODERR, SPMODERR, GPMODERR, &
                     & LBGMODERR, SPBGMODERR, GPBGMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS
USE YOMTS    , ONLY : TSCVX    ,TSCVBG

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB), INTENT(INOUT) :: PSPA3JB(NFLSUR,NSPEC2,NVA3D)
REAL(KIND=JPRB), INTENT(INOUT) :: PSPA2JB(       NSPEC2,NVA2D)
REAL(KIND=JPRB), INTENT(INOUT) :: PSPA1JB(NFLSUR       ,NVA1D)

!     ------------------------------------------------------------------

!*    1.    DIFFERENCE THE STARTING POINT OF THE TRAJECTORY (SP3) AND
!*          THE BACKGROUND (CURRENTLY IN SP7), STORING THE RESULTS IN SP3.
!           ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBBGS',0,ZHOOK_HANDLE)

!     3-D FIELDS
PSPA3JB(:,:,:) = PSPA3JB(:,:,:) - SP7A3(:,:,:)

!     2-D FIELDS
IF (NPSP==1) THEN
  PSPA2JB(:,1:NFD2D) = PSPA2JB(:,1:NFD2D) - SP7A2(:,1:NFD2D)
ENDIF

!     1-D FIELDS (LAM)
IF (LELAM) THEN
  PSPA1JB(:,:) = PSPA1JB(:,:) - SP7A1(:,:)
ENDIF

!     Model error
IF (LBGMODERR) THEN
  DO jj=1,NCOMP_MODERR
    CALL SELF_SUB(SPMODERR(jj),SPBGMODERR(jj))
    CALL SELF_SUB(GPMODERR(jj),GPBGMODERR(jj))
  ENDDO
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE(TOVSCVBG(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)-TOVSCVBG(:,:)
ENDIF

!     TS CONTROL VARIABLE
 IF(LTSCV) THEN
   WHERE(TSCVBG(:) /= RMDI) TSCVX(:)=TSCVX(:)-TSCVBG(:)
 ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBBGS',1,ZHOOK_HANDLE)
END SUBROUTINE SUBBGS
