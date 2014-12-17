!*   ------------------------------------------------------------------
!
!     FONCTION DE LA PARTITION EAU/GLACE
!     ICE/LIQUID WATER PARTITION FUNCTION
!
!      VERSION ADJOINTE
!      ADJOINT VERSION
!
REAL(KIND=JPRB) :: PICE, PTARG15, FONICEAD
!
FONICEAD ( PICE, PTARG15 ) = (PTARG15-RTT)*PICE/((RDT*YRPHY0%RDTFAC)**2) &
  & *EXP( -(RTT-PTARG15)**2 * (1.0_JPRB/(2.0_JPRB*(RDT*YRPHY0%RDTFAC)**2)) )
!*
!     -----------------------------------------------------------------
