!     ######spl
      SUBROUTINE WRITE_SURFN0_ARO(HREC,KFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READN0* - routine to read an integer
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READN0 is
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
!
USE MODD_SURF_PAR,     ONLY : XUNDEF
!
USE MODD_IO_SURF_ARO,    ONLY : COUT, COUTFILE, NLUOUT, CMASK, CSTORAGE_TYPE, MYPROC, &
                              & LWRITE, CFILETYPE, SURFEX_FIELD_BUF_EXIST,            &
                              & SURFEX_FIELD_BUF_ADD, LFMWRIT, YSURFEX_CACHE_OUT
!
!
USE MODI_UNPACK_1D_2D
USE MODE_WRITE_SURF_FA
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN)  :: KFIELD   ! the integer to be read
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
INTEGER           :: ILEN
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_SURFN0_ARO',0,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!

KRESP = 0

IF( ( HREC=='IMAX' .OR. HREC=='JMAX' .OR. HREC=='KMAX' ) .AND.  &
     CSTORAGE_TYPE/='PG' .AND. CSTORAGE_TYPE/='SU'              ) THEN

!    WRITE(NLUOUT,*) ' MESO-NH writing'
!    WRITE(NLUOUT,*) '-------'
!    WRITE(NLUOUT,*) ' '
!    WRITE(NLUOUT,*) 'article ', HREC
!    WRITE(NLUOUT,*) 'not written in file by externalized surface'
!    WRITE(NLUOUT,*) ' '
   GOTO 999
!
END IF
!
IF (MYPROC==1) THEN

  IF (.NOT. LFMWRIT) THEN
    IF (.NOT. SURFEX_FIELD_BUF_EXIST (YSURFEX_CACHE_OUT,HREC)) &
      & CALL SURFEX_FIELD_BUF_ADD (YSURFEX_CACHE_OUT,KFIELD,HREC)
    GOTO 999
  ENDIF

  IF (.NOT. LWRITE)  GOTO 999

  IF (CFILETYPE=='LFI') THEN
    CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,KFIELD,0,LEN(HCOMMENT),HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL WRITE_SURF0_FA(HREC,KFIELD,KRESP,HCOMMENT)
  END IF
  CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
END IF

!-------------------------------------------------------------------------------
999 CONTINUE

IF (LHOOK) CALL DR_HOOK('WRITE_SURFN0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_SURFN0_ARO
