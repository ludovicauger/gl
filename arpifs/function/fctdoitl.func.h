!*   ------------------------------------------------------------------
!
!     FONCTION DE LA PARTITION EAU/GLACE
!     ICE/LIQUID WATER PARTITION FUNCTION
!
!      VERSION TANGENT-LINEAIRE
!      TANGENT-LINEAR VERSION
!
REAL(KIND=JPRB) :: PTARGTRAJ, PTARG15, FONICETL
!
FONICETL ( PTARGTRAJ, PTARG15 ) = (PTARG15-RTT)*PTARGTRAJ/((RDT*YRPHY0%RDTFAC)**2) &
  & *EXP( -(RTT-PTARG15)**2 * (1.0_JPRB/(2.0_JPRB*(RDT*YRPHY0%RDTFAC)**2)) )
!*
!     -----------------------------------------------------------------
