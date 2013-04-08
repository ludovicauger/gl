!     ######spl
      SUBROUTINE WRITE_SURFX0_ARO(HREC,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX0* - routine to read a real scalar
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READX0 is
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
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!      original                                                     01/08/03
!!      A.Alias   12/2008  add writing FA file (ARPEGE) and use of ERROR_WRITE
!!      P.Marguinaud 07/2011 use YSURFEX_CACHE_OUT + cleaning
!!      P.Marguinaud 09/2012 Fix uninitialized variable
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, COUTFILE, NLUOUT, CMASK, CSTORAGE_TYPE, MYPROC,    &
                                  & CFILETYPE, SURFEX_FIELD_BUF_EXIST, SURFEX_FIELD_BUF_ADD, &
                                  & LWRITE, LFMWRIT, YSURFEX_CACHE_OUT
USE MODE_WRITE_SURF_FA

!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16), INTENT(IN)  :: HREC     ! name of the article to be read
REAL,              INTENT(IN)  :: PFIELD   ! the real scalar to be read
INTEGER,           INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
INTEGER           :: ILEN
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFX0_ARO',0,ZHOOK_HANDLE)

KRESP = 0

IF(  ( HREC=='LAT0' .OR. HREC=='LON0'                                  &
                      .OR. HREC=='RPK' .OR. HREC=='BETA'               &
                      .OR. HREC=='LATORI'.OR. HREC=='LONORI'  )        &
   .AND. CSTORAGE_TYPE/='PG' .AND. CSTORAGE_TYPE/='SU'        ) THEN

  GOTO 999
!
ELSE
!
  IF (MYPROC==1) THEN

    IF (.NOT. LFMWRIT) THEN
      IF (.NOT. SURFEX_FIELD_BUF_EXIST (YSURFEX_CACHE_OUT,HREC)) &
        & CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT,PFIELD,HREC)
      GOTO 999
    ENDIF

    IF (.NOT. LWRITE) GOTO 999

    IF (CFILETYPE=='LFI') THEN
      CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,PFIELD,0,LEN(HCOMMENT),HCOMMENT,KRESP)
    ELSEIF (CFILETYPE=='FA') THEN
      CALL WRITE_SURF0_FA(HREC,PFIELD,KRESP,HCOMMENT)
    ENDIF

    CALL ERROR_WRITE(NLUOUT,HREC,KRESP)

  END IF

END IF

!-------------------------------------------------------------------------------
999 CONTINUE

IF (LHOOK) CALL DR_HOOK('WRITE_SURFX0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFX0_ARO
