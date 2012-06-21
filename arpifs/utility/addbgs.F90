SUBROUTINE ADDBGS(PSPA3JB,PSPA2JB,PSPA1JB)

!**** *ADDBGS* - Routine to ADD FIRST GUESS IN SPECTRAL SPACE TO
!****             SP3 ARRAYS

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *ADDBGS*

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
!        Original : 91-02-20
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 95-12-12 by M.Hamrud  : Array syntax for vect. 
!        Modified 98-07-06 E.Andersson  : TOVS control variable
!        Modified 99-06-23 A. Horanyi   : ALADIN - mean wind 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!        Y.Tremolet    27-Jul-2004 Model Error
!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB, JPIM
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : NFLSUR, NSPEC2
USE YOMMP    , ONLY : NPSP
USE YOMCT0   , ONLY : LELAM
USE YOMSP    , ONLY : SP7A3    ,SP7A2    ,SP7A1  
USE YOMVAR   , ONLY : LTOVSCV  ,LTSCV
USE YOMTVRAD , ONLY : TOVSCVX  ,TOVSCVBG
USE YOMANCS  , ONLY : RMDI
USE YOMCVA   , ONLY : NVA3D,  NVA2D, NVA1D
USE MODEL_ERROR, ONLY: NCOMP_MODERR, SPMODERR, GPMODERR, &
                     & LBGMODERR, SPBGMODERR, GPBGMODERR
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS
USE YOMTS    , ONLY : TSCVX    ,TSCVBG

IMPLICIT NONE

REAL(KIND=JPRB), INTENT(INOUT) :: PSPA3JB(NFLSUR,NSPEC2,NVA3D)
REAL(KIND=JPRB), INTENT(INOUT) :: PSPA2JB(       NSPEC2,NVA2D)
REAL(KIND=JPRB), INTENT(INOUT) :: PSPA1JB(NFLSUR       ,NVA1D)

INTEGER(KIND=JPIM) :: jj
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

!*    1.    ADD THE BACKGROUND TO THE SP3 ARRAYS
!           ------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDBGS',0,ZHOOK_HANDLE)

!     3-D FIELDS
PSPA3JB(:,:,:) = PSPA3JB(:,:,:) + SP7A3(:,:,:)

!     2-D FIELDS
IF(NPSP == 1) THEN
  PSPA2JB(:,:) = PSPA2JB(:,:) + SP7A2(:,:)
ENDIF

!     Model error
IF (LBGMODERR) THEN
  DO jj=1,NCOMP_MODERR
    CALL SELF_ADD(SPMODERR(jj),SPBGMODERR(jj))
    CALL SELF_ADD(GPMODERR(jj),GPBGMODERR(jj))
  ENDDO
ENDIF

!     1-D FIELDS
IF (LELAM) THEN
  PSPA1JB(:,:) = PSPA1JB(:,:) + SP7A1(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE(TOVSCVBG(:,:) /= RMDI)TOVSCVX(:,:)=TOVSCVX(:,:)+TOVSCVBG(:,:)
ENDIF

!     TS CONTROL VARIABLE
 IF(LTSCV) THEN
   WHERE(TSCVBG(:) /= RMDI) TSCVX(:)=TSCVX(:)+TSCVBG(:)
 ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDBGS',1,ZHOOK_HANDLE)
END SUBROUTINE ADDBGS
