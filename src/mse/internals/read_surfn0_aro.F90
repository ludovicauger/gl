!     ######spl
      SUBROUTINE READ_SURFN0_ARO(HREC,KFIELD,KRESP,HCOMMENT)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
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
!!      A.Alias  06/2007  add reading dimensions for a Gaussian Grid (ARPEGE)
!!      A.Alias  05/2008 add reading FA file (ARPEGE)
!!      P.Marguinaud 09/2010 Broadcast small parameters
!!      A.Alias  06/2010 Modification for reading FA file (ARPEGE/ALADIN)
!!      A.Alias  02/2011 Moved call to error_read
!!      P.Marguinaud 07/2011 Use YSURFEX_CACHE_IN + cleaning
!!      P.Marguinaud 09/2012 Fix bug
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , NLUOUT, NMASDEV, CFILETYPE,      &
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
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,            INTENT(OUT) :: KFIELD   ! the integer to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
LOGICAL :: LLNOREAD
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFN0_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,KFIELD,HREC)
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFN0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (MYPROC == 1) THEN
  IF (((HREC=='DIM_FULL').OR.(HREC=='DIM_SEA').OR.(HREC=='DIM_WATER').OR. &
       (HREC=='DIM_NATURE').OR.(HREC=='DIM_TOWN'))                        &
       .AND. NMASDEV<=46                                                  )  THEN
  
    IF (CFILETYPE=='FA') THEN
      CALL READ_SURF0_FA(HREC,KFIELD,KRESP,HCOMMENT)
    ELSE
      CALL OLD_NDIM(HREC,KFIELD,KRESP)
    ENDIF
  
  ELSE IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,KFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURF0_FA(HREC,KFIELD,KRESP,HCOMMENT)
  END IF

  IF (KRESP/=0) THEN
    IF (HREC=='VERSION' .OR. HREC=='BUG') THEN
      KRESP = 0
      KFIELD= 0
    END IF
  END IF

  CALL ERROR_READ(NLUOUT,HREC,KRESP)

ENDIF

CALL SURFEX_MPI_XCHG (KFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,KFIELD,HREC)

IF (LHOOK) CALL DR_HOOK('READ_SURFN0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFN0_ARO
