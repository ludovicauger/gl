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
USE MODD_IO_SURF_ARO, ONLY : COUT, COUTFILE , CMASK, NLUOUT, NIU, NJU, NIB, NJB, NIE, NJE

USE MODI_UNPACK_1D_1D
!
IMPLICIT NONE
!
!*      0.1   Declarations of arguments
!
CHARACTER(LEN=16),   INTENT(IN)  :: HREC     ! name of the article to be read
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
!
!
!*       1.    On traite d'abord des cas particuliers (pour conformite avec fichiers MNH)
!              --------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',0,ZHOOK_HANDLE)
IF(  CMASK /= 'FULL  ' .AND. (                          &
           HREC(1:MIN(LEN(HREC),5))=='COVER'            &
      .OR. HREC=='LAT'                                  &
      .OR. HREC=='LON'                                  &
      .OR. HREC=='MESH_SIZE'                            &
      .OR. HREC=='ZS'                                   &
      .OR. HREC=='XX'                                   &
      .OR. HREC=='YY'                                   &
      .OR. HREC=='DX'                                   &
      .OR. HREC=='DY'                             )      )  THEN 
        IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',1,ZHOOK_HANDLE)
        RETURN
      ENDIF

!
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
!----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITE_IN_LFI_X2',1,ZHOOK_HANDLE)
CONTAINS
!----------------------------------------------------------------------------
!----------------------------------------------------------------------------

!----------------------------------------------------------------------------
SUBROUTINE WRITE_IN_LFI_XYCOOR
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

  ZWORK1D(:) = 0.
  SELECT CASE(HREC)
    CASE('XX              ')
      IF (NIB==NIE) THEN
        ZWORK1D(1) = PFIELD(1,1) - 1.5  ! 1D case : horizontal grid mesh set equal to 1m
        ZWORK1D(2) = PFIELD(1,1) - 0.5
        ZWORK1D(3) = PFIELD(1,1) + 0.5
      ELSE
        ZWORK1D(NIB+1:NIE) = 0.5 * PFIELD(1:SIZE(PFIELD,1)-1,1) + 0.5 * PFIELD(2:SIZE(PFIELD,1),1)
        ZWORK1D(NIB)       = 1.5 * PFIELD(1                 ,1) - 0.5 * PFIELD(2               ,1)
        ZWORK1D(1)   = 2. * ZWORK1D(2)   - ZWORK1D(3)
        ZWORK1D(NIU) = 2. * ZWORK1D(NIU-1) - ZWORK1D(NIU-2)
      END IF

    CASE('YY              ')
      IF (NJB==NJE) THEN
        ZWORK1D(1) = PFIELD(1,1) - 1.5  ! 1D case : horizontal grid mesh set equal to 1m
        ZWORK1D(2) = PFIELD(1,1) - 0.5
        ZWORK1D(3) = PFIELD(1,1) + 0.5
      ELSE
        ZWORK1D(NJB+1:NJE) = 0.5 * PFIELD(1,1:SIZE(PFIELD,2)-1) + 0.5 * PFIELD(1,2:SIZE(PFIELD,2))
        ZWORK1D(NJB)       = 1.5 * PFIELD(1,1                 ) - 0.5 * PFIELD(1,2               )
        ZWORK1D(1)   = 2. * ZWORK1D(2)   - ZWORK1D(3)
        ZWORK1D(NJU) = 2. * ZWORK1D(NJU-1) - ZWORK1D(NJU-2)
      END IF

  END SELECT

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
