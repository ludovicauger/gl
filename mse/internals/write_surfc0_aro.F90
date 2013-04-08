!     ######spl
      SUBROUTINE WRITE_SURFC0_ARO(HREC,HFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READC0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READC0 is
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
!!      A.Alias  12/2008 add write FA file (ARPEGE)
!!      P.Marguinaud 07/2011 Use YSURFEX_CACHE_OUT + cleaning
!!      P.Marguinaud 09/2012 Fix bug + uninitialized variable

!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, COUTFILE, NLUOUT, CSTORAGE_TYPE, MYPROC,   &
                                  & LWRITE, CFILETYPE, SURFEX_FIELD_BUF_EXIST,       &
                                  & SURFEX_FIELD_BUF_ADD, LFMWRIT, YSURFEX_CACHE_OUT
USE MODE_WRITE_SURF_FA
!

!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
CHARACTER(LEN=40),  INTENT(IN)  :: HFIELD   ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
INTEGER            :: ILEN
LOGICAL            :: GCARTESIAN
CHARACTER(LEN=100) :: YCOMMENT
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_ARO',0,ZHOOK_HANDLE)
!

KRESP = 0

IF (MYPROC==1) THEN

  IF (.NOT. LWRITE) GOTO 999

  IF (CFILETYPE=='LFI') THEN

    IF ( (CSTORAGE_TYPE=='PG' .OR. CSTORAGE_TYPE=='SU')  &
         .AND. HREC=='GRID_TYPE       '                  ) THEN
      IF (HFIELD(1:10)=='CONF PROJ ') THEN
        GCARTESIAN = .FALSE.
      ELSE IF (HFIELD(1:10)=='CARTESIAN ') THEN
        GCARTESIAN = .TRUE.
      END IF
      YCOMMENT = '(-)'
      
      IF (LFMWRIT) THEN
        CALL FMWRIT(COUTFILE,'CARTESIAN',COUT,ILEN,GCARTESIAN,0,LEN(YCOMMENT),YCOMMENT,KRESP)
      ELSE
        IF (.NOT. SURFEX_FIELD_BUF_EXIST (YSURFEX_CACHE_OUT,'CARTESIAN')) &
          & CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT,GCARTESIAN,'CARTESIAN')
      ENDIF

    END IF

    IF (LFMWRIT) THEN
      CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,HFIELD,0,LEN(HCOMMENT),HCOMMENT,KRESP)
    ELSE
      IF (.NOT. SURFEX_FIELD_BUF_EXIST (YSURFEX_CACHE_OUT,HREC)) &
        & CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT,HFIELD,HREC)
    ENDIF
  
  ELSEIF (CFILETYPE=='FA') THEN

    CALL WRITE_SURF0_FA(HREC,HFIELD,KRESP,HCOMMENT)

  END IF
!
  CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
END IF
!-------------------------------------------------------------------------------
999 CONTINUE

IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFC0_ARO
