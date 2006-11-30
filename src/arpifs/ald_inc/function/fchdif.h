!     ------------------------------------------------------------------

!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS: horizontal dependency

REAL(KIND=JPRB) :: BDISPE,ZREXPDH
INTEGER(KIND=JPIM) :: KX, KY
BDISPE(KX,KY,ZREXPDH)=MAX(0.0_JPRB,( ( SQRT( REAL(KX,JPRB)**2/&
                              &MAX(0.5_JPRB,REAL(NMSMAX,JPRB))**2 &
                            &+ REAL(KY,JPRB)**2/&
                              &MAX(0.5_JPRB,REAL(NSMAX,JPRB))**2)&
                        &- FRANDH )&
                      &/ ( 1.0_JPRB-FRANDH ) ) )**ZREXPDH
!     ------------------------------------------------------------------
