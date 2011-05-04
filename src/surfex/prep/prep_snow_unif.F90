!   #########################
    MODULE MODI_PREP_SNOW_UNIF
!   #########################
!
INTERFACE
!
SUBROUTINE PREP_SNOW_UNIF(KLUOUT,HSURF,PFIELD, &
                       PUNIF_WSNOW, PUNIF_RSNOW,&
                       PUNIF_TSNOW, PUNIF_ASNOW) 
!
!*      0.1    declarations of arguments
!
INTEGER,            INTENT(IN)  :: KLUOUT    ! output listing logical unit
CHARACTER(LEN=8),   INTENT(IN)  :: HSURF     ! type of field
REAL, POINTER, DIMENSION(:,:,:) :: PFIELD    ! field to interpolate horizontally
REAL,               INTENT(IN)  :: PUNIF_WSNOW ! prescribed snow content (kg/m2)
REAL,               INTENT(IN)  :: PUNIF_RSNOW ! prescribed density (kg/m3)
REAL,               INTENT(IN)  :: PUNIF_TSNOW ! prescribed temperature (K)
REAL,               INTENT(IN)  :: PUNIF_ASNOW ! prescribed albedo (-)
!
END SUBROUTINE PREP_SNOW_UNIF
!
!
END INTERFACE
!
!
END MODULE MODI_PREP_SNOW_UNIF
!     #################################################################################
SUBROUTINE PREP_SNOW_UNIF(KLUOUT,HSURF,PFIELD, &
                       PUNIF_WSNOW, PUNIF_RSNOW,&
                       PUNIF_TSNOW, PUNIF_ASNOW ) 
!     #################################################################################
!
!!****  *PREP_SNOW_UNIF* - prepares snow field from prescribed values
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!------------------------------------------------------------------
!
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_PREP,           ONLY : CINTERP_TYPE
USE MODD_PREP_SNOW,      ONLY : NGRID_LEVEL
!
USE MODI_SNOW_T_WLIQ_TO_HEAT
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,            INTENT(IN)  :: KLUOUT    ! output listing logical unit
CHARACTER(LEN=8),   INTENT(IN)  :: HSURF     ! type of field
REAL, POINTER, DIMENSION(:,:,:) :: PFIELD    ! field to interpolate horizontally
REAL,               INTENT(IN)  :: PUNIF_WSNOW ! prescribed snow content (kg/m2)
REAL,               INTENT(IN)  :: PUNIF_RSNOW ! prescribed density (kg/m3)
REAL,               INTENT(IN)  :: PUNIF_TSNOW ! prescribed temperature (K)
REAL,               INTENT(IN)  :: PUNIF_ASNOW ! prescribed albedo (-)
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(1,NGRID_LEVEL,1) :: ZTSNOW, ZRSNOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
!
!
IF (LHOOK) CALL DR_HOOK('MODI_PREP_SNOW_UNIF:PREP_SNOW_UNIF',0,ZHOOK_HANDLE)
ALLOCATE(PFIELD(1,NGRID_LEVEL,1))
!
!
!*      1.     No snow
!              -------
!
!
IF (PUNIF_WSNOW==XUNDEF .OR. PUNIF_WSNOW==0.) THEN
  PFIELD=0.
ELSEIF (PUNIF_RSNOW==0) THEN 
   WRITE(KLUOUT,*)'XWSNOW/=0. AND RSNOW=0.'
   CALL ABOR1_SFX('PREP_SNOW_UNIF: WITH XWSNOW/=0., RSNOW MUST NOT BE 0.')
END IF
!
!*      2.     Snow prescribed
!              ---------------
!
SELECT CASE(HSURF(1:1))

  CASE('W')
    PFIELD = PUNIF_WSNOW
  CASE('R')
    PFIELD = PUNIF_RSNOW
  CASE('T')
    PFIELD = PUNIF_TSNOW
  CASE('A')
    PFIELD = PUNIF_ASNOW
  CASE('D')
    PFIELD = PUNIF_WSNOW/PUNIF_RSNOW
  CASE('H')
    ZRSNOW(1,:,1) = PUNIF_RSNOW
    ZTSNOW(1,:,1) = PUNIF_TSNOW
    CALL SNOW_T_WLIQ_TO_HEAT(PFIELD,ZRSNOW,ZTSNOW)
!
END SELECT
!
!*      2.     Interpolation method
!              --------------------
!
CINTERP_TYPE='UNIF  '
IF (LHOOK) CALL DR_HOOK('MODI_PREP_SNOW_UNIF:PREP_SNOW_UNIF',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
END SUBROUTINE PREP_SNOW_UNIF
