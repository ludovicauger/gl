!     ######spl
      SUBROUTINE READ_SURFT1_ARO(HREC,KL1,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!     #############################################################
!
!!****  *READT0* - routine to read a MESO-NH date_time vector
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READT0 is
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
!!      E. BAZILE      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original          from READ_SURFT1_MNH                       10/2010
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, CFILE, NLUOUT, CFILETYPE
USE MODE_READ_SURF_FA
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)    :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)    :: KL1      ! number of points
INTEGER, DIMENSION(KL1), INTENT(OUT)   :: KYEAR    ! year
INTEGER, DIMENSION(KL1), INTENT(OUT)   :: KMONTH   ! month
INTEGER, DIMENSION(KL1), INTENT(OUT)   :: KDAY     ! day
REAL,    DIMENSION(KL1), INTENT(OUT)   :: PTIME    ! time
INTEGER,            INTENT(OUT)   :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT)   :: HCOMMENT ! comment

!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
!
CHARACTER(LEN=16)              :: YRECFM    ! Name of the article to be written
CHARACTER(LEN=2)               :: YFILETYPE ! MESONH file type
INTEGER, DIMENSION(3,KL1)  :: ITDATE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ARO',0,ZHOOK_HANDLE)
!
YRECFM=TRIM(HREC)//'DA'
IF (CFILETYPE=='LFI') THEN
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ITDATE,IGRID,ILENCH,HCOMMENT,KRESP)
!
  KYEAR(:)  = ITDATE(1,:)
  KMONTH(:) = ITDATE(2,:)
  KDAY(:)   = ITDATE(3,:)

  CALL ERROR_READ(NLUOUT,HREC,KRESP)
!
  YRECFM=TRIM(HREC)//'TI'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,PTIME(:),IGRID,ILENCH,HCOMMENT,KRESP)
!
  CALL ERROR_READ(NLUOUT,HREC,KRESP)

ELSEIF (CFILETYPE=='FA') THEN
!  CALL READ_SURFT_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
!  CALL ERROR_READ(NLUOUT,HREC,KRESP)
  CALL ABOR1('READ_SURFT1_ARO : not yet implemented for FA')
END IF

IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ARO',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFT1_ARO
