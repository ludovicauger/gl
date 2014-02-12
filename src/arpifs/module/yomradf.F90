MODULE YOMRADF

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

! EMTD    - longwave emissivity
! TRSW    - shortwave absorptivity
! EMTC    - clear-sky longwave emissivity
! TRSC    - clear-sky shortwave absorptivity

! TAUAER  - prognostic aerosol variable for radiation and clouds

! SRSWD   - downward SW radiation at the surface 
! SRLWD   - downward LW radiation at the surface
! SRLWDC  - clear-sky downward LW radiation at the surface
! SRSWDC  - clear-sky downward SW radiation at the surface
! SRSWDCS - clear-sky NET SW radiation at the surface
! SRLWDCS - clear-sky NET LW radiation at the surface
! SRSWDV  - downward SW visible radiation at the surface
! SRSWDUV - downward SW ultraviolet/visible radiation at the surface
! SRSWPAR - downward SW PAR radiation at the surface
! SRSWUVB - downward UV-B radiation at the surface
! SRSWPARC- downward clear-sky SW PAR radiation at the surface
! SRSWTINC- TOA incident solar radiation 
! RMOON   - M-F military application
! SRSWTINC- TOA incident solar radiation
! SRFDIR  - total sky direct downward SW radiation
! SRCDIR  - clear-sky direct downward SW radiation

REAL(KIND=JPRB),ALLOCATABLE, target :: EMTD(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: TRSW(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: EMTC(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: TRSC(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE :: EMTU(:,:,:)

REAL(KIND=JPRB),ALLOCATABLE, target :: TAUAER(:,:,:,:)

REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWD(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRLWDC(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: SRLWD(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWDC(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWDCS(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: SRLWDCS(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: SRSWDV(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: SRSWDUV(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: EDRO(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWPAR(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWUVB(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWPARC(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRSWTINC(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRFDIR(:,:)
REAL(KIND=JPRB),ALLOCATABLE, target :: SRCDIR(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: RMOON(:,:)

END MODULE YOMRADF
