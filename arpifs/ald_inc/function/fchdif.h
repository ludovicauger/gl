!     ------------------------------------------------------------------
!
!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: vertical   dependency
!
PDILEV(KL)=SLEVDH/MIN(SLEVDH,(STPRE(KL)/VP00))
!
!     ------------------------------------------------------------------
!
!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: horizontal dependency
!
REAL_B :: BDISPE
INTEGER_M :: KX, KY
INTEGER_M, PARAMETER :: JPKBDISPE = KIND(BDISPE)
BDISPE(KX,KY)=MAX(_ZERO_,( ( SQRT( REAL(KX,JPKBDISPE)**2/&
                              &REAL(NMSMAX,JPKBDISPE)**2 &
                            &+ REAL(KY,JPKBDISPE)**2/&
                              &REAL(NSMAX,JPKBDISPE)**2)&
                        &- FRANDH )&
                      &/ ( _ONE_-FRANDH ) ) )**REXPDH
!     ------------------------------------------------------------------

