!     ######spl
      SUBROUTINE READ_SURFN1_ARO(HREC,KL,KFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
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
!!      A.Alias  05/2008 add reading FA file (ARPEGE)
!!      P.Marguinaud 07/2010 Read only for NBLOCK==1 and distribute on other procs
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
USE MODD_IO_SURF_ARO,     ONLY : COUT, CFILE , CFILETYPE, NLUOUT, NMASK,        &
                               & LGAUSS, NBLOCK, SURFEX_FIELD_BUF_ADD, MYPROC,  &
                               & SURFEX_FIELD_BUF_GET, SURFEX_MPI_XCHG,         &
                               & SURFEX_FIELD_BUF_EXIST, YSURFEX_CACHE_IN,      &
                               & LFMREAD
!
USE MODI_PACK_2D_1D
USE MODE_READ_SURF_FA
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),      INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN)  :: KL       ! number of points
INTEGER, DIMENSION(KL), INTENT(OUT) :: KFIELD   ! the integer to be read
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
!
INTEGER, POINTER :: IPFIELD(:)
LOGICAL :: LLNOREAD
!---------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,IPFIELD,HREC)
  KFIELD = IPFIELD
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (HDIR/='-') CALL ABOR1 ('UNEXPECTED PARAMETER IN READ_SURFN1_ARO')

IF (MYPROC == 1) THEN
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,KFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURFN_FA(HREC,size(KFIELD),KFIELD,KRESP,HCOMMENT,HDIR)
  END IF
  CALL ERROR_READ(NLUOUT,HREC,KRESP) 
ENDIF

CALL SURFEX_MPI_XCHG (KFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,KFIELD,HREC)

IF (LHOOK) CALL DR_HOOK('READ_SURFN1_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFN1_ARO
