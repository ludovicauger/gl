!     ######spl
      SUBROUTINE READ_SURFY1_ARO(HREC,KL,PFIELD,KRESP,HCOMMENT,HDIR)
      USE PARKIND1,   ONLY : JPRB
      USE YOMHOOK ,   ONLY : LHOOK, DR_HOOK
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
REAL,    DIMENSION(KL), INTENT(OUT) :: PFIELD   ! the integer to be read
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
REAL,    POINTER :: IPFIELD(:)
LOGICAL :: LLNOREAD
!---------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('READ_SURFY1_ARO',0,ZHOOK_HANDLE)

LLNOREAD = (NBLOCK > 1) .OR. (.NOT. LFMREAD)
IF (.NOT.LLNOREAD) LLNOREAD = SURFEX_FIELD_BUF_EXIST(YSURFEX_CACHE_IN,HREC)

IF (LLNOREAD) THEN
  CALL SURFEX_FIELD_BUF_GET(YSURFEX_CACHE_IN,IPFIELD,HREC)
  PFIELD = IPFIELD
  KRESP = 0
  IF (LHOOK) CALL DR_HOOK('READ_SURFY1_ARO',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IF (HDIR/='-') CALL ABOR1 ('UNEXPECTED PARAMETER IN READ_SURFY1_ARO')

IF (MYPROC == 1) THEN
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURFN_FA(HREC,size(PFIELD),PFIELD,KRESP,HCOMMENT,HDIR)
  END IF
  CALL ERROR_READ(NLUOUT,HREC,KRESP) 
ENDIF

CALL SURFEX_MPI_XCHG (PFIELD)

CALL SURFEX_FIELD_BUF_ADD(YSURFEX_CACHE_IN,PFIELD,HREC,HDIR)

IF (LHOOK) CALL DR_HOOK('READ_SURFY1_ARO',1,ZHOOK_HANDLE)

END SUBROUTINE READ_SURFY1_ARO

