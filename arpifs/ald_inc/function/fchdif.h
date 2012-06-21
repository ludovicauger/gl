!     ------------------------------------------------------------------

!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: vertical   dependency

REAL(KIND=JPRB) :: PDILEV
INTEGER(KIND=JPIM) :: KL
PDILEV(KL)=SLEVDH/MIN(SLEVDH,(STPRE(KL)/VP00))

!     ------------------------------------------------------------------

!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: horizontal dependency

REAL(KIND=JPRB) :: BDISPE
INTEGER(KIND=JPIM) :: KX, KY
BDISPE(KX,KY)=MAX(0.0_JPRB,( ( SQRT( REAL(KX,JPRB)**2/&
                              &MAX(0.5_JPRB,REAL(NMSMAX,JPRB))**2 &
                            &+ REAL(KY,JPRB)**2/&
                              &MAX(0.5_JPRB,REAL(NSMAX,JPRB))**2)&
                        &- FRANDH )&
                      &/ ( 1.0_JPRB-FRANDH ) ) )**ZREXPDH
!     ------------------------------------------------------------------

!*    WEIGHTS FOR THE MIXTURE OF THE BACKWARD AND THE SUPPORTING HDs

REAL(KIND=JPRB) :: PMIX
INTEGER(KIND=JPIM) :: KLE
PMIX(KLE)=MAX(0.0_JPRB,(VPSHDOT+1.0_JPRB-PDILEV(KLE))/VPSHDOT)
