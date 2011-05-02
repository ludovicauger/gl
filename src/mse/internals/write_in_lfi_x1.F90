!     ######spl
      SUBROUTINE WRITE_IN_LFI_X1(HREC,KL,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX1* - routine to fill a real 1D array for the externalised surface 
!!
!!    PURPOSE
!!    -------
!
!       The purpose of WRITE_IN_LFI_X1 is write a 1D field in a LFI file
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
!!      A.Alias from S.Malardel      *METEO-FRANCE*
!!
!!    MODIFICATIONS
!!    -------------
!!
!!      original                                                     06/2007
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_PARAMETERS,     ONLY : XUNDEF
!
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE , CMASK, NLUOUT

USE MODI_UNPACK_1D_1D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN)  :: KL       ! number of points
REAL, DIMENSION(KL), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
!
INTEGER           :: IGRID          ! IGRID : grid indicator
!-------------------------------------------------------------------------------
!
!
!
!*       1.    On traite d'abord des cas particuliers (pour conformite avec fichiers MNH)
!              --------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X1',0,ZHOOK_HANDLE)
IF(  CMASK /= 'FULL  ' .AND. (                          &
           HREC(1:MIN(LEN(HREC),5))=='COVER'            &
      .OR. HREC=='LATGAUSS'                             &
      .OR. HREC=='LONGAUSS'                      )      )  THEN 
        IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X1',1,ZHOOK_HANDLE)
        RETURN
      ENDIF

!
!
!
!----------------------------------------------------------------------------
!
!*       2.    General case: horizontal field usually distributed on several proc
!              ------------------------------------------------------------------
!

!
IGRID=4
CALL FMWRIT(COUTFILE,HREC,COUT,KL,PFIELD(:),IGRID,LEN(HCOMMENT),HCOMMENT,KRESP)
CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
!
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X1',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_IN_LFI_X1
