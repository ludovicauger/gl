!     ######spl
      SUBROUTINE READ_SURFX0_ARO(HREC,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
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
!!        May 2008 Reading from a FA file for ARPEGE - A.Alias
!!        Jul 2010 Read only for NBLOCK==1 and distribute on other procs
!!                                                     P.Marguinaud
!!        Sep 2010 Broadcast small parameters          P.Marguinaud
!!        Dec 2010 Reading from a FA file for ALADIN - A.Alias
!!        Jan 2011 Moved call to error_read           - A.Alias
!!        Jul 2011 Use YSURFEX_CACHE_IN + cleaning    - P.Marguinaud
!!        Sep 2012 Fix bug                            - P.Marguinaud
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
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
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)  :: HREC     ! name of the article to be read
REAL,               INTENT(OUT) :: PFIELD   ! the real scalar to be read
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
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,PFIELD,HREC)
  IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (MYPROC == 1) THEN
  IF (CFILETYPE=='LFI') THEN
    IF (NMASDEV<=45 .AND. HREC=='LATORI') THEN
      CALL FMREAD(CFILE,'LATOR',COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
    ELSEIF (NMASDEV<=45 .AND. HREC=='LONORI') THEN
      CALL FMREAD(CFILE,'LONOR',COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
    ELSE
      CALL FMREAD(CFILE,HREC,COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
    ENDIF
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURF0_FA(HREC,PFIELD,KRESP,HCOMMENT)
  ENDIF
  CALL ERROR_READ(NLUOUT,HREC,KRESP)
ENDIF

CALL SURFEX_MPI_XCHG (PFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,PFIELD,HREC)


IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFX0_ARO
