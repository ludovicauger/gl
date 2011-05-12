!     ######spl
      SUBROUTINE READ_IN_LFI_X3(HREC,KI,KJ,KK,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READ_IN_LFI_X3* - routine to fill a real 3D array for the externalised surface 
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
!!      V. Masson       *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     dec 2005
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_PARAMETERS,  ONLY : XUNDEF
USE MODD_IO_SURF_ARO, ONLY : COUT, CFILE , NLUOUT, NIU, NJU, NMASDEV, NIB, NJB, NIE, NJE
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),         INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                   INTENT(IN) :: KI       !  number of points
INTEGER,                   INTENT(IN) :: KJ       !  number of points
INTEGER,                   INTENT(IN) :: KK       !  number of points
REAL, DIMENSION(KI,KJ,KK), INTENT(OUT):: PFIELD   ! array containing the data field
INTEGER,                   INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),        INTENT(OUT):: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER             :: IGRID  ! IGRID : grid indicator
INTEGER             :: ILENCH ! ILENCH : length of comment string
INTEGER             :: ILEN

REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZWORK  ! 3D work array read in the file
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_IN_LFI_X3',0,ZHOOK_HANDLE)
KRESP = 0
!
PFIELD(:,:,:) = XUNDEF
!
!----------------------------------------------------------------------------
!
!*       1.    General case: horizontal field usually distributed on several proc
!              ------------------------------------------------------------------
!
ALLOCATE(ZWORK(NIU,NJU,SIZE(PFIELD,3)))
!
ILEN = SIZE(ZWORK)
CALL FMREAD(CFILE,HREC,COUT,ILEN,ZWORK(:,:,:),IGRID,ILENCH,HCOMMENT,KRESP)
!
IF (KRESP/=0 .AND. HREC(1:4)=='RESA') THEN
  KRESP = 0
  ZWORK = 100.
END IF
!
CALL ERROR_READ(NLUOUT,HREC,KRESP)
!
PFIELD(:,:,:) = ZWORK(NIB:NIE,NJB:NJE,:)
!
DEALLOCATE(ZWORK)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_IN_LFI_X3',1,ZHOOK_HANDLE)
END SUBROUTINE READ_IN_LFI_X3
