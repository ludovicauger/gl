!     ######spl
      SUBROUTINE READ_SURFT0_ARO(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READT0* - routine to read a MESO-NH date_time scalar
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
!!      V. MASSON      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     18/08/97
!!      05/2008 A.Alias   Add read date and time for a FA initsurfex file
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, CFILE, NLUOUT, CFILETYPE
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)    :: HREC     ! name of the article to be read
INTEGER,            INTENT(OUT)   :: KYEAR    ! year
INTEGER,            INTENT(OUT)   :: KMONTH   ! month
INTEGER,            INTENT(OUT)   :: KDAY     ! day
REAL,               INTENT(OUT)   :: PTIME    ! time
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
INTEGER, DIMENSION(3)  :: ITDATE
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ARO',0,ZHOOK_HANDLE)
YRECFM=TRIM(HREC)//'%TDATE'
IF (CFILETYPE=='LFI') THEN
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,ITDATE,IGRID,ILENCH,HCOMMENT,KRESP)
!
  KYEAR  = ITDATE(1)
  KMONTH = ITDATE(2)
  KDAY   = ITDATE(3)

  CALL ERROR_READ(NLUOUT,HREC,KRESP)
!
  YRECFM=TRIM(HREC)//'%TIME'
  CALL FMREAD(CFILE,YRECFM,COUT,ILEN,PTIME,IGRID,ILENCH,HCOMMENT,KRESP)
!
  CALL ERROR_READ(NLUOUT,HREC,KRESP)

ELSEIF (CFILETYPE=='FA') THEN
  CALL READ_SURFT0_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
  CALL ERROR_READ(NLUOUT,HREC,KRESP)
END IF
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFT0_ARO
