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
!!      P.MARGUINAUD      Fix bug                                    09/2012
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , CFILETYPE, NLUOUT,               &
                               &         NBLOCK, SURFEX_FIELD_BUF_ADD, MYPROC,  &
                               & SURFEX_FIELD_BUF_GET, SURFEX_MPI_XCHG,         &
                               & SURFEX_FIELD_BUF_EXIST, YSURFEX_CACHE_IN,      &
                               & LFMREAD
USE MODE_READ_SURF_FA
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)    :: HREC     ! name of the article to be read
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
CHARACTER(LEN=12)          :: YRECFM    ! Name of the article to be written
INTEGER, DIMENSION(3,KL1)  :: ITDATE
LOGICAL                    :: LLNOREAD

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,KYEAR,KMONTH,KDAY,PTIME,HREC)
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (MYPROC == 1) THEN
  IF (CFILETYPE=='LFI') THEN

    YRECFM=TRIM(HREC)//'%TDATE'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ITDATE,IGRID,ILENCH,HCOMMENT,KRESP)
!
    KYEAR(:)  = ITDATE(1,:)
    KMONTH(:) = ITDATE(2,:)
    KDAY(:)   = ITDATE(3,:)

    CALL ERROR_READ(NLUOUT,HREC,KRESP)
!
    YRECFM=TRIM(HREC)//'%TIME'
    CALL FMREAD(CFILE,YRECFM,COUT,ILEN,PTIME(:),IGRID,ILENCH,HCOMMENT,KRESP)
!
    CALL ERROR_READ(NLUOUT,HREC,KRESP)

  ELSEIF (CFILETYPE=='FA') THEN
    CALL ABOR1('READ_SURFT1_ARO : not yet implemented for FA')
  END IF
ENDIF

CALL SURFEX_MPI_XCHG (KYEAR)
CALL SURFEX_MPI_XCHG (KMONTH)
CALL SURFEX_MPI_XCHG (KDAY)
CALL SURFEX_MPI_XCHG (PTIME)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,KYEAR,KMONTH,KDAY,PTIME,HREC)

!
IF (LHOOK) CALL DR_HOOK('READ_SURFT1_ARO',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
END SUBROUTINE READ_SURFT1_ARO
