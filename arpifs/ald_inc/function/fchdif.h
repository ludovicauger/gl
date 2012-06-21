!     ------------------------------------------------------------------

!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: vertical   dependency

REAL_B :: PDILEV
INTEGER_M :: KL
PDILEV(KL)=SLEVDH/MIN(SLEVDH,(STPRE(KL)/VP00))

!     ------------------------------------------------------------------

!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: horizontal dependency

REAL_B :: BDISPE
INTEGER_M :: KX, KY
BDISPE(KX,KY)=MAX(_ZERO_,( ( SQRT( REAL(KX,JPRB)**2/&
                              &MAX(_HALF_,REAL(NMSMAX,JPRB))**2 &
                            &+ REAL(KY,JPRB)**2/&
                              &MAX(_HALF_,REAL(NSMAX,JPRB))**2)&
                        &- FRANDH )&
                      &/ ( _ONE_-FRANDH ) ) )**ZREXPDH
!     ------------------------------------------------------------------

!*    WEIGHTS FOR THE MIXTURE OF THE BACKWARD AND THE SUPPORTING HDs

REAL_B :: PMIX
INTEGER_M :: KLE
PMIX(KLE)=MAX(_ZERO_,(VPSHDOT+_ONE_-PDILEV(KLE))/VPSHDOT)
