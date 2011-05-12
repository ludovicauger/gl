!     ###########################
      MODULE MODD_EMIS_GR_FIELD_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###########################
!
!!****  *MODD_EMIS_GR_FIELD_n* - declaration of chemical emission data arrays
!!                               for model n
!!    PURPOSE
!!    -------
!       The purpose of this declarative module is to specify  the 
!     chemical emission data arrays for model n.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!      Book2 of documentation of Meso-NH (module MODD_EMIS_GR_FIELD)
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

TYPE EMIS_GR_FIELD_t
!
!
  INTEGER                                     :: NEMIS_GR_NBR
!                          ! number of chemical pgd fields chosen by user
  CHARACTER(LEN=3) , DIMENSION(:), POINTER:: CEMIS_GR_AREA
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
  CHARACTER(LEN=40), DIMENSION(:), POINTER:: CEMIS_GR_NAME
!                          ! name of the chemical pgd fields (emitted species)
!
  INTEGER,       DIMENSION(:),     POINTER:: NEMIS_GR_TIME   ! emission time
!
  REAL,          DIMENSION(:,:,:), POINTER:: XEMIS_GR_FIELDS ! emission pgd fields values
!
  INTEGER                                          :: NEMISPEC_NBR ! Number of chemical species
!
  TYPE(EMISSVAR_T),  DIMENSION(:), POINTER :: TSEMISS      ! Offline emission struct array
!
  TYPE(PRONOSVAR_T),               POINTER     :: TSPRONOSLIST ! Head pointer on pronostic
!                                                              variables list
!-------------------------------------------------------------------------------
!
END TYPE EMIS_GR_FIELD_t

TYPE(EMIS_GR_FIELD_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: EMIS_GR_FIELD_MODEL

INTEGER, POINTER :: NEMIS_GR_NBR=>NULL()
CHARACTER(LEN=3) , DIMENSION(:), POINTER:: CEMIS_GR_AREA=>NULL()
CHARACTER(LEN=40), DIMENSION(:), POINTER:: CEMIS_GR_NAME=>NULL()
INTEGER,       DIMENSION(:),     POINTER:: NEMIS_GR_TIME=>NULL()
REAL,          DIMENSION(:,:,:), POINTER:: XEMIS_GR_FIELDS=>NULL()
INTEGER, POINTER :: NEMISPEC_NBR=>NULL()
TYPE(EMISSVAR_T),  DIMENSION(:), POINTER :: TSEMISS=>NULL()
TYPE(PRONOSVAR_T),               POINTER     :: TSPRONOSLIST=>NULL()

CONTAINS

SUBROUTINE EMIS_GR_FIELD_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_EMIS_GR_FIELD_N:EMIS_GR_FIELD_GOTO_MODEL',0,ZHOOK_HANDLE)
EMIS_GR_FIELD_MODEL(KFROM)%CEMIS_GR_AREA=>CEMIS_GR_AREA
EMIS_GR_FIELD_MODEL(KFROM)%CEMIS_GR_NAME=>CEMIS_GR_NAME
EMIS_GR_FIELD_MODEL(KFROM)%NEMIS_GR_TIME=>NEMIS_GR_TIME
EMIS_GR_FIELD_MODEL(KFROM)%XEMIS_GR_FIELDS=>XEMIS_GR_FIELDS
EMIS_GR_FIELD_MODEL(KFROM)%TSEMISS=>TSEMISS
EMIS_GR_FIELD_MODEL(KFROM)%TSPRONOSLIST=>TSPRONOSLIST
!
! Current model is set to model KTO
NEMIS_GR_NBR=>EMIS_GR_FIELD_MODEL(KTO)%NEMIS_GR_NBR
CEMIS_GR_AREA=>EMIS_GR_FIELD_MODEL(KTO)%CEMIS_GR_AREA
CEMIS_GR_NAME=>EMIS_GR_FIELD_MODEL(KTO)%CEMIS_GR_NAME
NEMIS_GR_TIME=>EMIS_GR_FIELD_MODEL(KTO)%NEMIS_GR_TIME
XEMIS_GR_FIELDS=>EMIS_GR_FIELD_MODEL(KTO)%XEMIS_GR_FIELDS
NEMISPEC_NBR=>EMIS_GR_FIELD_MODEL(KTO)%NEMISPEC_NBR
TSEMISS=>EMIS_GR_FIELD_MODEL(KTO)%TSEMISS
TSPRONOSLIST=>EMIS_GR_FIELD_MODEL(KTO)%TSPRONOSLIST

IF (LHOOK) CALL DR_HOOK('MODD_EMIS_GR_FIELD_N:EMIS_GR_FIELD_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE EMIS_GR_FIELD_GOTO_MODEL

END MODULE MODD_EMIS_GR_FIELD_n
