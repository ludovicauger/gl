SUBROUTINE RAD1COBE(ROBODY, & 
                  & KOBS, KSENSOR)   

! ROUTINE.
! --------
!    RAD1COBE

! PURPOSE.
! --------
!    ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!    ESTIMATE SDEV FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!    INTO ODB FOR LATER USE BY ANALYSIS


! OUTPUT.
! -------
!    NONE

! EXTERNALS.
! ----------
!    NONE

! AUTHOR.
! -------
!    Tony McNally (may 98) 

! MODIFICATIONS.
! --------------
!    G. Kelly       01/05/15 : Add bearing_azimuth and zenith angle to getbias
!    M. Hamrud      03/10/01 : CY28 Cleaning
!    D. Dee         04/03/19 : Introduced AIRSCHAN
!    T. Auligne     10/01/07 : Do not calculate H&K bias if running VarBC
!    A. Collard     06/11/06 : Introduced IASICHAN
!    V. Guidard     07/02/28 : Introduced IASICHAN (after A. Collard)
!    Q. Lu          09/03/11 : Add FY3A IRAS, MWTS, MWHS and MWRI
!    V. Guidard   09.Jun.2010: Remove useless calls to getbias
!    A. Geer      23.Mar.2011: All pre-VarBC stuff removed (=most of routine!)
!    N. Bormann     11/03/22 : Add ATMS
!    Tony Mc        11/10/11 : Add CRIS

!-----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
<<<<<<< HEAD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
=======
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
>>>>>>> mf-CY46T1_bf.02
USE YOMCOSJO , ONLY : ROERR_RAD1C
USE YOMANCS  , ONLY : RMDI
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMVAR   , ONLY : LMONITOR_OBSTATFC

!-----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)  :: ROBODY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOBS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSENSOR 

INTEGER(KIND=JPIM) :: ICHAN, JBODY
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------------

#include "fcobs.func.h"


!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAD1COBE',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------------

! Load obs err. into ODB
! ---------------------------------
DO JBODY= ROBODY%REPORT_START_ROW(KOBS),ROBODY%REPORT_END_ROW(KOBS)      ! loop body entries (20ir/4mw)
  IF(ROBODY%BODY%VARNO(JBODY) == VARNO%RAWBT) THEN  ! Found radiance datum
    ICHAN = NINT(ROBODY%BODY%VERTCO_REFERENCE_1(JBODY))         ! Chan number from body
    ROBODY%ERRSTAT%OBS_ERROR(JBODY) = ROERR_RAD1C(KSENSOR,ICHAN)  ! Obs error
    ROBODY%ERRSTAT%FINAL_OBS_ERROR(JBODY) = ROERR_RAD1C(KSENSOR,ICHAN)  ! Final error
    IF (.NOT. LMONITOR_OBSTATFC) ROBODY%BODY%BIASCORR(JBODY)= RMDI ! leads to rejection
  ENDIF
ENDDO

!-----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RAD1COBE',1,ZHOOK_HANDLE)


END SUBROUTINE RAD1COBE 
