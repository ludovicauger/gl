!     ######spl
      SUBROUTINE READ_SURFL0_ARO(HREC,OFIELD,KRESP,HCOMMENT)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL0* - routine to read a logical
!!
!!    PURPOSE
!!    -------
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
!!      A.Alias      05/2008 add reading FA file (ARPEGE)
!!      P.Marguinaud 07/2010 use cache + cleaning
!!      P.Marguinaud 09/2010 Broadcast small parameters
!!      A.ALias  02/2011 Moved call to error_read                                  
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
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
LOGICAL,            INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
LOGICAL :: LLNOREAD

!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,OFIELD,HREC)
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (MYPROC == 1) THEN
  IF (HREC(1:4)=='BUDC' .OR. HREC(1:7)=='CH_EMIS' .AND. NMASDEV<=45) THEN
    OFIELD = .FALSE.
  ELSE IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,OFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURF0_FA(HREC,OFIELD,KRESP,HCOMMENT)
  END IF
  CALL ERROR_READ(NLUOUT,HREC,KRESP)
ENDIF

CALL SURFEX_MPI_XCHG (OFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,OFIELD,HREC)

!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFL0_ARO
