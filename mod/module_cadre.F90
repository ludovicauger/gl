MODULE cadre

#ifdef ALADIN

 !
 ! FA file header definitions
 ! 
 ! Ulf Andrae, SMHI, 2005
 !

 USE parkind1, ONLY : jpib,jprb

 IMPLICIT NONE

 SAVE

 LOGICAL :: lfainfo = .FALSE.

 INTEGER(KIND=JPIB), ALLOCATABLE :: icad1(:),icad3(:),icad6(:),icad7(:)
 REAL(KIND=JPRB),    ALLOCATABLE :: zcad(:),zcad2(:),zcad4(:),zcad5(:)

#endif

END MODULE cadre
