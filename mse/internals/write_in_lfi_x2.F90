!     ######spl
      SUBROUTINE WRITE_IN_LFI_X2(HREC,KI,KJ,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READX1* - routine to fill a real 2D array for the externalised surface 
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
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMWRIT
!
USE MODD_SURF_PAR,     ONLY : XUNDEF
!
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE, NLUOUT, NIU, NJU, NIB, NJB, NIE, NJE, &
                           & LLMSESAVE

USE MODI_UNPACK_1D_1D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),    INTENT(IN)  :: HREC     ! name of the article to be read
INTEGER,             INTENT(IN)  :: KI       ! number of points
INTEGER,             INTENT(IN)  :: KJ       ! number of points
REAL, DIMENSION(KI,KJ), INTENT(IN)  :: PFIELD   ! array containing the data field
INTEGER,             INTENT(OUT) :: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),  INTENT(IN)  :: HCOMMENT ! Comment string
!
!*      0.2   Declarations of local variables
!
INTEGER           :: ILEN, JI, JJ
!
INTEGER           :: IGRID          ! IGRID : grid indicator

REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK  ! work array read in the file
!-------------------------------------------------------------------------------
!
!*       1.    On traite d'abord des cas particuliers (pour conformite avec fichiers MNH)
!              --------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',0,ZHOOK_HANDLE)

IF (.NOT. LLMSESAVE (HREC)) THEN
  IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
IF (HREC=='DX' .OR. HREC=='DY')  THEN 
  IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',1,ZHOOK_HANDLE)
  RETURN
ENDIF
IF (HREC=='XX' .OR. HREC=='YY') THEN
  CALL WRITE_IN_LFI_XYCOOR
  IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!----------------------------------------------------------------------------
!
!*       2.    General case: horizontal field usually distributed on several proc
!              ------------------------------------------------------------------
!
ALLOCATE(ZWORK(NIU,NJU))
!
ZWORK(:,:) = XUNDEF
DO JJ=1,NJE-NJB+1
  DO JI=1,NIE-NIB+1
    ZWORK(NIB+JI-1,NJB+JJ-1) = PFIELD(JI,JJ)
  END DO
END DO
!
IGRID=4

CALL FMWRIT(COUTFILE,HREC,COUT,ILEN,ZWORK(:,:),IGRID,LEN(HCOMMENT),HCOMMENT,KRESP)
CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
DEALLOCATE(ZWORK)
!
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',1,ZHOOK_HANDLE)
CONTAINS
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
SUBROUTINE WRITE_IN_LFI_XYCOOR
!----------------------------------------------------------------------------

#include "xxyy2lfi.h"

!----------------------------------------------------------------------------
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK1D! 1D work array read in the file
INTEGER             :: JI, JJ               ! loop counters
CHARACTER(LEN=20)   :: YREC
!
!----------------------------------------------------------------------------
!
!! writing of a 1D field in the file
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2:WRITE_IN_LFI_XYCOOR',0,ZHOOK_HANDLE)
  IF (HREC=='XX') THEN
    ALLOCATE(ZWORK1D(NIU))
    YREC = 'XHAT'
    ILEN = NIU
  ELSEIF (HREC=='YY') THEN
    ALLOCATE(ZWORK1D(NJU))
    YREC = 'YHAT'
    ILEN = NJU
  END IF

  CALL XXYY2LFI (PFIELD, ZWORK1D, HREC, NIB, NIE, NIU, NJB, NJE, NJU)
!
  CALL FMWRIT(COUTFILE,YREC,COUT,ILEN,ZWORK1D(:),4,LEN(HCOMMENT),HCOMMENT,KRESP)
  CALL ERROR_WRITE(NLUOUT,HREC,KRESP)
!
  DEALLOCATE(ZWORK1D)
!
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2:WRITE_IN_LFI_XYCOOR',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_IN_LFI_XYCOOR
!
!-------------------------------------------------------------------------------
END SUBROUTINE WRITE_IN_LFI_X2
