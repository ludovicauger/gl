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
!!      S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     01/08/03
!!      A.Alias  12/2008 add write FA file (ARPEGE)
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, COUTFILE, NLUOUT, CSTORAGE_TYPE, MYPROC,&
                                    LWRITE, CFILETYPE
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
IF (.NOT. LWRITE)  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
IF (MYPROC==1) THEN
  IF (CFILETYPE=='LFI') THEN

    IF ( (CSTORAGE_TYPE=='PG' .OR. CSTORAGE_TYPE=='SU')  &
         .AND. HREC=='GRID_TYPE       '                  ) THEN
      IF (HFIELD(1:10)=='CONF PROJ ') THEN
        GCARTESIAN = .FALSE.
      ELSE IF (HFIELD(1:10)=='CARTESIAN ') THEN
        GCARTESIAN = .TRUE.
      END IF
      YCOMMENT = '(-)'
      CALL FMWRIT(COUTFILE,'CARTESIAN',COUT,ILEN,GCARTESIAN,0,LEN(YCOMMENT),YCOMMENT,KRESP)
    END IF

    CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,HFIELD,0,LEN(HCOMMENT),HCOMMENT,KRESP)
  
  ELSEIF (CFILETYPE=='FA') THEN
    CALL WRITE_SURFC0_FA(HREC,HFIELD,KRESP,HCOMMENT)
  END IF
!
  CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
END IF
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_SURFC0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFC0_ARO
