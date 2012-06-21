      REAL FUNCTION SECOND()
C
C  SECOND - CRAY routine
C  SECOND returns the elapsed user CPU time (a real number in seconds)
C  since the start of a program, including time accumulated by all
C  processes in a multitasking program.
C
C  INTRODUCE A PROPER SECOND ROUTINE HERE
C
      IMPLICIT LOGICAL (L)
C
#if defined (VPP) || defined (SUN)
      integer clock
      SECOND=CLOCK() * 1.E-3
#else
      second=rtc()*4.167E3
#endif
C
      END
