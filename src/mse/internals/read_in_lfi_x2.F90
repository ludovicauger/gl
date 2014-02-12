!     ######spl
      SUBROUTINE READ_IN_LFI_X2(HREC,KI,KJ,PFIELD,KRESP,HCOMMENT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *READ_IN_LFI_X2* - routine to fill a real 1D array for the externalised surface 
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
!!      A.Alias June 2007 - Reading a GAussian GRid field (ARPEGE)
!!      P.Marguinaud Sep 2012 - Use LFI2XXYY
!----------------------------------------------------------------------------
!
!*      0.    DECLARATIONS
!             ------------
!
USE MODI_FMREAD
!
USE MODD_SURF_PAR,  ONLY : XUNDEF
USE MODD_IO_SURF_ARO, ONLY : COUT, CFILE , NLUOUT, NIU, NJU, NMASDEV, NIB, NJB, NIE, NJE, &
                           & LGAUSS
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=*),       INTENT(IN) :: HREC     ! name of the article to be read
INTEGER,                INTENT(IN) :: KI       !  number of points
INTEGER,                INTENT(IN) :: KJ       !  number of points
REAL, DIMENSION(KI,KJ), INTENT(OUT):: PFIELD   ! array containing the data field
INTEGER,                INTENT(OUT):: KRESP    ! KRESP  : return-code if a problem appears
CHARACTER(LEN=100),     INTENT(OUT):: HCOMMENT ! comment
!
!*      0.2   Declarations of local variables
!
INTEGER             :: IGRID  ! IGRID : grid indicator
INTEGER             :: ILENCH ! ILENCH : length of comment string
INTEGER             :: ILEN

REAL, DIMENSION(:,:), ALLOCATABLE :: ZWORK  ! 2D work array read in the file
REAL                :: ZW                   ! work value
CHARACTER(LEN=20)   :: YREC
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('READ_IN_LFI_X2',0,ZHOOK_HANDLE)
KRESP = 0
!
PFIELD(:,:) = XUNDEF
!
!
!*       2.    On traite d'abord des cas particuliers (pour conformite avec fichiers MNH)
!              --------------------------------------
!
YREC = '                    '
YREC(1:LEN(HREC)) = HREC
IF (HREC(1:8)=='Q_CANYON') THEN
  IF (NMASDEV<=45) YREC = 'R_CANYON'
END IF
IF (HREC(1:7)=='SSO_DIR') THEN
 IF (NMASDEV<=45) YREC = 'SSO_DIRECTION'
END IF
!
IF (YREC=='LAT') THEN

  CALL FMREAD(CFILE,'LAT0',COUT,1,ZW,IGRID,ILENCH,HCOMMENT,KRESP)
  PFIELD(:,:) = ZW

ELSE IF (YREC=='LON') THEN

  CALL FMREAD(CFILE,'LON0',COUT,1,ZW,IGRID,ILENCH,HCOMMENT,KRESP)
  PFIELD(:,:) = ZW

ELSE IF (YREC=='MESH_SIZE') THEN

  PFIELD(:,:) = 0.
  HCOMMENT = ' '

ELSE IF (YREC=='XX' .OR. YREC=='YY'.OR. YREC=='DX' .OR. YREC=='DY') THEN
  CALL READ_IN_LFI_XYCOOR
!
!----------------------------------------------------------------------------
!
!*       3.    General case: horizontal field usually distributed on several proc
!              ------------------------------------------------------------------
!
ELSE
  IF (LGAUSS) THEN
! Gaussian Grid (ARPEGE)
    ALLOCATE(ZWORK(KI,KJ))
  ELSE
! 2D grid (ALADIN, AROME ...)
    ALLOCATE(ZWORK(NIU,NJU))
!
  ENDIF
  ILEN=SIZE(ZWORK)
  CALL FMREAD(CFILE,YREC,COUT,ILEN,ZWORK(:,:),IGRID,ILENCH,HCOMMENT,KRESP)
!
  IF (KRESP/=0) THEN
    IF (YREC(1:8)=='T_CANYON') ZWORK(:,:) = 280.
    IF (YREC(1:8)=='R_CANYON') ZWORK(:,:) = 0.
    IF (YREC(1:5)=='Z0SEA')    ZWORK(:,:) = 0.001
    IF (YREC(1:7)=='Z0WATER')  ZWORK(:,:) = 0.001
    IF (     YREC(1:8)=='T_CANYON' .OR. YREC(1:8)=='R_CANYON' &
        .OR. YREC(1:5)=='Z0SEA'    .OR. YREC(1:7)=='Z0WATER'  ) KRESP = 0 
  END IF
!
  IF (LGAUSS) THEN
    IF (KRESP==0) THEN
      PFIELD(:,:) = ZWORK(:,:)
    END IF
  ELSE
    IF (KRESP==0) THEN
      PFIELD(:,:) = ZWORK(NIB:NIE,NJB:NJE)
    END IF
  ENDIF
!
  CALL ERROR_READ(NLUOUT,YREC,KRESP)
!
  DEALLOCATE(ZWORK)
END IF
!
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_IN_LFI_X2',1,ZHOOK_HANDLE)
CONTAINS
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
SUBROUTINE READ_IN_LFI_XYCOOR
!----------------------------------------------------------------------------
!
REAL, DIMENSION(:),   ALLOCATABLE :: ZWORK1D! 1D work array read in the file
CHARACTER(LEN=12)   :: YREC1D
!
!----------------------------------------------------------------------------
!

#include "lfi2xxyy.h"

!! reading of a 1D field in the file
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  IF (LHOOK) CALL DR_HOOK('READ_IN_LFI_X2:READ_IN_LFI_XYCOOR',0,ZHOOK_HANDLE)
  IF (YREC=='XX                 ' .OR. YREC=='DX                 ') THEN
    ALLOCATE(ZWORK1D(NIU))
    YREC1D = 'XHAT'
    ILEN   = NIU
  ELSEIF (YREC=='YY                 ' .OR. YREC=='DY                 ') THEN
    ALLOCATE(ZWORK1D(NJU))
    YREC1D = 'YHAT'
    ILEN   = NJU
  END IF
!!
  CALL FMREAD(CFILE,YREC1D,COUT,ILEN,ZWORK1D,IGRID,ILENCH,HCOMMENT,KRESP)
!
  CALL ERROR_READ(NLUOUT,YREC,KRESP)

  CALL LFI2XXYY (PFIELD, ZWORK1D, YREC, NIB, NIE, NIU, NJB, NJE, NJU, NMASDEV)

  DEALLOCATE(ZWORK1D)
!
IF (LHOOK) CALL DR_HOOK('READ_IN_LFI_X2:READ_IN_LFI_XYCOOR',1,ZHOOK_HANDLE)
END SUBROUTINE READ_IN_LFI_XYCOOR
!-------------------------------------------------------------------------------
END SUBROUTINE READ_IN_LFI_X2
