!     ######spl
      SUBROUTINE READ_SURFL0_ARO(HREC,OFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READL0* - routine to read a logical
!!
!!    PURPOSE
!!    -------
!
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
!!      A.Alias  05/2008 add reading FA file (ARPEGE)
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_IO_SURF_ARO,        ONLY : COUT, CFILE, NLUOUT, NMASDEV, CFILETYPE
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
INTEGER           :: IMASDEV        ! MESONH version

!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',0,ZHOOK_HANDLE)
IF (HREC(1:4)=='BUDC' .OR. HREC(1:7)=='CH_EMIS') THEN
!
  IF (NMASDEV<=45) THEN
    OFIELD = .FALSE.
    IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',1,ZHOOK_HANDLE)
    RETURN
  END IF
END IF


IF (CFILETYPE=='LFI') THEN
  CALL FMREAD(CFILE,HREC,COUT,ILEN,OFIELD,IGRID,ILENCH,HCOMMENT,KRESP)
ELSEIF (CFILETYPE=='FA') THEN
  CALL READ_SURFL0_FA(HREC,OFIELD,KRESP,HCOMMENT)
END IF
!
CALL ERROR_READ(NLUOUT,HREC,KRESP)
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFL0_ARO',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFL0_ARO
