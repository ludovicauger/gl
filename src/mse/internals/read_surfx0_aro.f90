!     ######spl
      SUBROUTINE READ_SURFX0_ARO(HREC,PFIELD,KRESP,HCOMMENT)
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
!!        May 2008 Reading from a FA file for ARPEGE - A.Alias
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, CFILE, NLUOUT,NMASDEV, NIU, CFILETYPE
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),  INTENT(IN)  :: HREC     ! name of the article to be read
REAL,               INTENT(OUT) :: PFIELD   ! the real scalar to be read
INTEGER,            INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100), INTENT(OUT) :: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER           :: IGRID          ! IGRID : grid indicator
INTEGER           :: ILENCH         ! ILENCH : length of comment string 
INTEGER           :: ILEN
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ARO',0,ZHOOK_HANDLE)
IF (NMASDEV<=45 .AND. HREC=='LATORI') THEN
CALL FMREAD(CFILE,'LATOR',COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
!
ELSE IF (NMASDEV<=45 .AND. HREC=='LONORI') THEN
!
CALL FMREAD(CFILE,'LONOR',COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
!
ELSE
!
!-------------------------------------------------------------------------------
!
  IF (CFILETYPE=='LFI') THEN
    CALL FMREAD(CFILE,HREC,COUT,ILEN,PFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
  ELSEIF (CFILETYPE=='FA') THEN
    CALL READ_SURFX0_FA(HREC,PFIELD,KRESP,HCOMMENT)
  END IF
!
END IF
!
CALL ERROR_READ(NLUOUT,HREC,KRESP)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFX0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFX0_ARO
