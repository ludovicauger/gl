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
!!      A.Alias   12/2008 add writing FA file (ARPEGE)
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, COUTFILE, NLUOUT, CMASK, CSTORAGE_TYPE, MYPROC,&
                                    LWRITE, CFILETYPE
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(IN)  :: KYEAR    ! year
INTEGER,            INTENT(IN)  :: KMONTH   ! month
INTEGER,            INTENT(IN)  :: KDAY     ! day
REAL,               INTENT(OUT) :: PTIME    ! time
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string

!*      0.2   Declarations of local variables
!
!
INTEGER           :: ILEN
!
CHARACTER(LEN=16)      :: YRECFM    ! Name of the article to be written
INTEGER, DIMENSION(3)  :: ITDATE
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_ARO',0,ZHOOK_HANDLE)
IF (CMASK /= 'FULL  ')  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
IF (MYPROC==1) THEN
!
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
    CALL WRITE_SURFT0_FA(HREC,KYEAR,KMONTH,KDAY,PTIME,KRESP,HCOMMENT)
    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
  END IF

END IF

IF (LHOOK) CALL DR_HOOK('WRITE_SURFT0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFT0_ARO
