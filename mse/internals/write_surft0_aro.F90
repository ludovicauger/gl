!     ######spl
      SUBROUTINE WRITE_SURFT0_ARO(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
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
!!      A.Alias   12/2008 add writing FA file (ARPEGE)
!!      P.Marguinaud 07/2011 use YSURFEX_CACHE_OUT + cleaning
!!      P.Marguinaud 09/2012 Fix uninitialized variable
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, COUTFILE, NLUOUT, CMASK, CSTORAGE_TYPE, MYPROC,&
                                  & LWRITE, CFILETYPE, SURFEX_FIELD_BUF_EXIST,           &
                                  & SURFEX_FIELD_BUF_ADD, LFMWRIT, YSURFEX_CACHE_OUT
USE MODE_WRITE_SURF_FA
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KYEAR    ! year
INTEGER,            INTENT(IN)  :: KMONTH   ! month
INTEGER,            INTENT(IN)  :: KDAY     ! day
REAL,               INTENT(IN)  :: PTIME    ! time
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string

!*      0.2   Declarations of local variables
!
!
INTEGER           :: ILEN
!
CHARACTER(LEN=12)      :: YRECFM    ! Name of the article to be written
INTEGER, DIMENSION(3)  :: ITDATE
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_ARO',0,ZHOOK_HANDLE)

KRESP = 0

IF (CMASK /= 'FULL  ')  THEN 
  GOTO 999
ENDIF
!
IF (MYPROC==1) THEN
!
  IF (.NOT. LFMWRIT) THEN
    IF (.NOT. SURFEX_FIELD_BUF_EXIST (YSURFEX_CACHE_OUT,HREC)) &
      & CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT,KYEAR,KMONTH,KDAY,PTIME,HREC)
    GOTO 999
  ENDIF

  IF (.NOT. LWRITE) THEN
    GOTO 999
  ENDIF

  IF (CFILETYPE=='LFI') THEN
    YRECFM=TRIM(HREC)//'%TDATE'
!
    ITDATE(1)=KYEAR
    ITDATE(2)=KMONTH
    ITDATE(3)=KDAY
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,ITDATE,0,LEN(HCOMMENT),HCOMMENT,KRESP)
    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
    YRECFM=TRIM(HREC)//'%TIME'
    CALL FMWRIT(COUTFILE,YRECFM,COUT,ILEN,PTIME,0,LEN(HCOMMENT),HCOMMENT,KRESP)
    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
  ELSEIF (CFILETYPE=='FA') THEN
    CALL WRITE_SURFT_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
  END IF

END IF

999 CONTINUE

IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFT0_ARO
