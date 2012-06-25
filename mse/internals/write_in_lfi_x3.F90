!     ######spl
      SUBROUTINE WRITE_IN_LFI_X3(HREC,KI,KJ,KK,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX1* - routine to fill a real 3D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_SURFX1 is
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_PARAMETERS,     ONLY : XUNDEF
!
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE , NLUOUT, NIU, NJU, NIB, NJB, NIE, NJE

USE MODI_UNPACK_1D_1D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN)  :: KI       ! number of points
INTEGER,             INTENT(IN)  :: KJ       ! number of points
INTEGER,             INTENT(IN)  :: KK       ! number of points
REAL, DIMENSION(KI,KJ,KK), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
INTEGER           :: ILEN, JI, JJ
!
INTEGER           :: IGRID          ! IGRID : grid indicator

REAL, DIMENSION(:,:,:), ALLOCATABLE :: ZWORK  ! work array read in the file
!-------------------------------------------------------------------------------
!
!*       1.    General case: horizontal field usually distributed on several proc
!              ------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X3',0,ZHOOK_HANDLE)
ALLOCATE(ZWORK(NIU,NJU,SIZE(PFIELD,3)))
!
ZWORK(:,:,:) = XUNDEF
DO JJ=1,NJE-NJB+1
  DO JI=1,NIE-NIB+1
    ZWORK(NIB+JI-1,NJB+JJ-1,:) = PFIELD(JI,JJ,:)
  END DO
END DO
!
IGRID=4
CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,ZWORK(:,:,:),IGRID,LEN(HCOMMENT),HCOMMENT,KRESP)
CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
DEALLOCATE(ZWORK)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X3',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_IN_LFI_X3
