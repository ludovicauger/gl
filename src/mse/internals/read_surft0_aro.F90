!     ######spl
      SUBROUTINE READ_SURFT0_ARO(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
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
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!      V. MASSON      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!      original                                                     18/08/97
!!      05/2008 A.Alias      Add read date and time for a FA initsurfex file
!!      07/2010 P.Marguinaud use cache + cleaning
!!      P.Marguinaud 09/2010 Broadcast small parameters
!!      P.Marguinaud 07/2011 Use YSURFEX_CACHE_IN + cleaning
!!      P.Marguinaud 09/2012 Fix bug
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , NLUOUT, CFILETYPE,               &
                               & NBLOCK, SURFEX_FIELD_BUF_ADD, MYPROC,          &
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
CHARACTER(LEN=12)              :: YRECFM    ! Name of the article to be written
INTEGER, DIMENSION(3)  :: ITDATE
LOGICAL :: LLNOREAD
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,KYEAR,KMONTH,KDAY,PTIME,HREC)
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (MYPROC == 1) THEN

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
    CALL READ_SURFT_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
    CALL ERROR_READ(NLUOUT,HREC,KRESP)
  END IF

ENDIF

CALL SURFEX_MPI_XCHG (KYEAR)
CALL SURFEX_MPI_XCHG (KMONTH)
CALL SURFEX_MPI_XCHG (KDAY)
CALL SURFEX_MPI_XCHG (PTIME)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,KYEAR,KMONTH,KDAY,PTIME,HREC)

IF (LHOOK) CALL DR_HOOK('READ_SURFT0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFT0_ARO
