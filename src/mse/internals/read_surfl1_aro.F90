!     ######spl
      SUBROUTINE READ_SURFL1_ARO(HREC,KL,OFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL1* - routine to read a logical array
!!
!!    PURPOSE
!!    -------
!
!       The purpose of READL1 is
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
!!     05/2008 A.Alias       Adding read for a FA file
!!     07/2010 P.Marguinaud  surfex field cache + cleaning
!!     09/2010 P.Marguinaud  Broadcast small parameters
!!     02/2011 A.ALias       Moved call to error_read                                      
!!     07/2011 P.Marguinaud  Use YSURFEX_CACHE_IN + cleaning
!!     09/2012 P.Marguinaud  Fix bug
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , NLUOUT, CFILETYPE,               &
                               & NBLOCK, SURFEX_FIELD_BUF_ADD,MYPROC,           &
                               & SURFEX_FIELD_BUF_GET, SURFEX_MPI_XCHG,         &
                               & SURFEX_FIELD_BUF_EXIST, YSURFEX_CACHE_IN,      &
                               & LFMREAD
USE MODD_DATA_COVER_PAR,     ONLY : JPCOVER
USE MODE_READ_SURF_FA
!
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
LOGICAL, DIMENSION(KL), INTENT(OUT) :: OFIELD   ! array containing the data field
INTEGER,                INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(OUT) :: HCOMMENT ! comment
CHARACTER(LEN=1),       INTENT(IN)  :: HDIR     ! type of field :
!                                               ! 'H' : field with
!                                               !       horizontal spatial dim.
!                                               ! '-' : no horizontal dim.
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
LOGICAL, POINTER  :: OPFIELD(:)
LOGICAL :: LLNOREAD
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,OPFIELD,HREC)
  OFIELD = OPFIELD
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (HDIR/='-') CALL ABOR1 ('UNEXPECTED PARAMETER IN READ_SURFL1_ARO')

  IF (MYPROC == 1) THEN
  
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,OFIELD(:),IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURFN_FA(HREC,JPCOVER,OFIELD(:),KRESP,HCOMMENT,HDIR)
  END IF
  CALL ERROR_READ(NLUOUT,HREC,KRESP) 
ENDIF

CALL SURFEX_MPI_XCHG (OFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,OFIELD,HREC)


IF (LHOOK) CALL DR_HOOK('READ_SURFL1_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFL1_ARO
