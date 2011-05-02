!     ###########################
      MODULE MODD_CH_EMIS_FIELD_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################
!
!!****  *MODD_CH_EMIS_FIELD_n* - declaration of chemical emission data arrays
!!
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to specify  the 
!     chemical emission data arrays.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!	D. Gazen   *L.A.*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    08/03/2001                      
!!      01/12/03    (D.Gazen) change emissions handling for surf. externalization
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TYPE_EFUTIL
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

INTEGER,PARAMETER :: JPEMISMAX = 10000
TYPE CH_EMIS_FIELD_t
!
  REAL               :: XTIME_SIMUL  = 0.
  INTEGER            :: NEMIS_NBR
!                          ! number of chemical pgd fields chosen by user
  CHARACTER(LEN=3) , DIMENSION(:), POINTER :: CEMIS_AREA
!                          ! areas where chemical pgd fields are defined
!                          ! 'ALL' : everywhere
!                          ! 'SEA' : where sea exists
!                          ! 'LAN' : where land exists
!                          ! 'WAT' : where inland water exists
!                          ! 'NAT' : where natural or agricultural areas exist
!                          ! 'TWN' : where town areas exist
!                          ! 'STR' : where streets are present
!                          ! 'BLD' : where buildings are present
!                          !
  CHARACTER(LEN=40), DIMENSION(:), POINTER :: CEMIS_COMMENT ! comment
  CHARACTER(LEN=40), DIMENSION(:), POINTER :: CEMIS_NAME
!                          ! name of the chemical pgd fields (emitted species)
!
  INTEGER,           DIMENSION(:), POINTER :: NEMIS_TIME   ! emission time
!
  REAL,              DIMENSION(:,:), POINTER:: XEMIS_FIELDS ! emission pgd fields values
!
  INTEGER                                          :: NEMISPEC_NBR ! Number of chemical species
!
  TYPE(EMISSVAR_T),  DIMENSION(:), POINTER :: TSEMISS      ! Offline emission struct array
!
  TYPE(PRONOSVAR_T),               POINTER     :: TSPRONOSLIST ! Head pointer on pronostic
!                                                              variables list
!-------------------------------------------------------------------------------
!
END TYPE CH_EMIS_FIELD_t

TYPE(CH_EMIS_FIELD_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: CH_EMIS_FIELD_MODEL

INTEGER, POINTER :: NEMIS_NBR=>NULL()
REAL,    POINTER :: XTIME_SIMUL=>NULL()
CHARACTER(LEN=3) , DIMENSION(:), POINTER :: CEMIS_AREA=>NULL()
CHARACTER(LEN=40), DIMENSION(:), POINTER :: CEMIS_COMMENT=>NULL()
CHARACTER(LEN=40), DIMENSION(:), POINTER :: CEMIS_NAME=>NULL()
INTEGER,           DIMENSION(:), POINTER :: NEMIS_TIME=>NULL()
REAL,              DIMENSION(:,:), POINTER:: XEMIS_FIELDS=>NULL()
INTEGER, POINTER :: NEMISPEC_NBR=>NULL()
TYPE(EMISSVAR_T),  DIMENSION(:), POINTER :: TSEMISS=>NULL()
TYPE(PRONOSVAR_T),               POINTER     :: TSPRONOSLIST=>NULL()

CONTAINS

SUBROUTINE CH_EMIS_FIELD_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_CH_EMIS_FIELD_N:CH_EMIS_FIELD_GOTO_MODEL',0,ZHOOK_HANDLE)
CH_EMIS_FIELD_MODEL(KFROM)%CEMIS_AREA=>CEMIS_AREA
CH_EMIS_FIELD_MODEL(KFROM)%CEMIS_COMMENT=>CEMIS_COMMENT
CH_EMIS_FIELD_MODEL(KFROM)%CEMIS_NAME=>CEMIS_NAME
CH_EMIS_FIELD_MODEL(KFROM)%NEMIS_TIME=>NEMIS_TIME
CH_EMIS_FIELD_MODEL(KFROM)%XEMIS_FIELDS=>XEMIS_FIELDS
CH_EMIS_FIELD_MODEL(KFROM)%TSEMISS=>TSEMISS
CH_EMIS_FIELD_MODEL(KFROM)%TSPRONOSLIST=>TSPRONOSLIST
!
! Current model is set to model KTO
XTIME_SIMUL=>CH_EMIS_FIELD_MODEL(KTO)%XTIME_SIMUL
NEMIS_NBR=>CH_EMIS_FIELD_MODEL(KTO)%NEMIS_NBR
CEMIS_AREA=>CH_EMIS_FIELD_MODEL(KTO)%CEMIS_AREA
CEMIS_COMMENT=>CH_EMIS_FIELD_MODEL(KTO)%CEMIS_COMMENT
CEMIS_NAME=>CH_EMIS_FIELD_MODEL(KTO)%CEMIS_NAME
NEMIS_TIME=>CH_EMIS_FIELD_MODEL(KTO)%NEMIS_TIME
XEMIS_FIELDS=>CH_EMIS_FIELD_MODEL(KTO)%XEMIS_FIELDS
NEMISPEC_NBR=>CH_EMIS_FIELD_MODEL(KTO)%NEMISPEC_NBR
TSEMISS=>CH_EMIS_FIELD_MODEL(KTO)%TSEMISS
TSPRONOSLIST=>CH_EMIS_FIELD_MODEL(KTO)%TSPRONOSLIST

IF (LHOOK) CALL DR_HOOK('MODD_CH_EMIS_FIELD_N:CH_EMIS_FIELD_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE CH_EMIS_FIELD_GOTO_MODEL

END MODULE MODD_CH_EMIS_FIELD_n

