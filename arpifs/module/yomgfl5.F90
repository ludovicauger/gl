MODULE YOMGFL5

USE PARKIND1, ONLY : JPRB

IMPLICIT NONE
SAVE

!     -------------------------------------------------------------------------

!*    GFL gridpoint arrays for trajectory 
!     For the part of GFL that maps into spectral space see yomsp5.F90 (SP5GFL etc.)
!     All arrays have the layout(NPROMA,NFLEVG,"number of variables",NGPBLKS)

! GFL5       - trajectory GFL array
! GFL_DEPART - used in 3-D FGAT (LIDMODEL)

!     -------------------------------------------------------------------------

TYPE :: TGFL5

REAL(KIND=JPRB), ALLOCATABLE :: GFL5       (:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: GFL_DEPART (:,:,:,:)

END TYPE TGFL5

!!TYPE(TGFL5), POINTER :: YRGFL5 => NULL() !! now obsolete

!     -------------------------------------------------------------------------

END MODULE YOMGFL5
