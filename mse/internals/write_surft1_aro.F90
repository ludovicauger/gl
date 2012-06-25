!     ######spl
      SUBROUTINE WRITE_SURFT1_ARO(HREC,KL1,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READT1* - routine to read a MESO-NH date_time vector 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READT1 is
!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!     
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!      E. BAZILE      *METEO-FRANCE* (from write_surft1_mnh)
!!
!!    MODIFICATIONS
!!    -------------
!!
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, COUTFILE, NLUOUT, CMASK, CSTORAGE_TYPE, MYPROC,&
                                    LWRITE, CFILETYPE
USE MODE_WRITE_SURF_FA, ONLY: WRITE_SURFT_FA
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KL1       ! number of points
INTEGER, DIMENSION(KL1), INTENT(IN)  :: KYEAR    ! year
INTEGER, DIMENSION(KL1), INTENT(IN)  :: KMONTH   ! month
INTEGER, DIMENSION(KL1), INTENT(IN)  :: KDAY     ! day
REAL,    DIMENSION(KL1), INTENT(OUT) :: PTIME    ! time
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string

!*      0.2   Declarations of local variables
!
!
INTEGER           :: ILEN
!
CHARACTER(LEN=16)      :: YRECFM    ! Name of the article to be written
INTEGER, DIMENSION(3,KL1)  :: ITDATE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_SURFT1_ARO',0,ZHOOK_HANDLE)
!
IF (CMASK /= 'FULL  ')  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITE_SURFT1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
IF (MYPROC==1) THEN
  !
  IF (CFILETYPE=='LFI') THEN
    YRECFM=TRIM(HREC)//'%TDATE'
    !
    ITDATE(1,:)=KYEAR (:)
    ITDATE(2,:)=KMONTH(:)
    ITDATE(3,:)=KDAY  (:)
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,ITDATE(:,:),0,LEN(HCOMMENT),HCOMMENT,KRESP)
    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
    !
    YRECFM=TRIM(HREC)//'%TIME'
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,PTIME(:),0,LEN(HCOMMENT),HCOMMENT,KRESP)
    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
    !
  ELSEIF (CFILETYPE=='FA') THEN
    
!    CALL WRITE_SURFT_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
     CALL ABOR1('WRITE_SURFT1_ARO : not yet implemented for FA')
  END IF
  !
END IF
!
IF (LHOOK) CALL DR_HOOK('WRITE_SURFT1_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFT1_ARO
