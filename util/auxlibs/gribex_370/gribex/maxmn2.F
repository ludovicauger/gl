C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      SUBROUTINE MAXMN2(PARRAY,KLEN,PMISS,PMAX,PMIN)
C
C---->
C**** MAXMN2 - Get max/minimum values, ignoring missing data value.
C
C     Purpose.
C     --------
C
C     Get maximum and minimum values from an array of
C     floating point numbers, ignoring missing data value.
C
C**   Interface.
C     ----------
C
C     CALL MAXMN2(PARRAY,KLEN,PMISS,PMAX,PMIN)
C
C     Input Parameters.
C     -----------------
C
C     PARRAY - Array of numbers.
C
C     KLEN   - Last word of this array.
C
C     PMISS  - Value indicating missing data in array element.
C
C     Output Parameters.
C     ------------------
C
C     PMAX   - Maximum value.
C     PMIN   - Minimum value.
C
C     Method.
C     -------
C
C     Intrinsic functions MAX and MIN are used.
C
C     Externals.
C     ----------
C
C     None.
C
C     Reference.
C     ----------
C
C     None.
C
C     Comments.
C     ---------
C
C     None.
C
C     Author.
C     -------
C
C     J. Hennessy      ECMWF      18:06:91
C
C     Modifications.
C     --------------
C
C     J. Clochard, Meteo France, for ECMWF - January 1998.
C     Exclude values from first loop in second search loop.
C
C----<
C     ----------------------------------------------------------------
C*    Section 0 . Definition of variables. Data statements.
C     ----------------------------------------------------------------
C
      IMPLICIT NONE
C
C     Subroutine arguments
C
      INTEGER KLEN
      REAL   PARRAY, PMAX, PMIN, PMISS, VSMALL
      DIMENSION PARRAY(*)
#ifndef __uxp__
C
C     Parameters
C
      REAL JPSMALL
#ifdef __alpha
#ifdef REAL_8
      PARAMETER (JPSMALL = 1E-307)
#else
      PARAMETER (JPSMALL = 1E-37)
#endif
#else
#ifndef __INTEL_COMPILER
#ifdef REAL_8
      PARAMETER (JPSMALL = 1E-308)
#else
      PARAMETER (JPSMALL = 1E-38)
#endif
#endif
#endif
#endif
C
C     Local variables
C
      INTEGER JLOOP, IOFF
C
C     ----------------------------------------------------------------
C*    Section 1 . Get maximum and minimum values.
C     ----------------------------------------------------------------
C
  100 CONTINUE
C
C     Set initial values to first data value which is not
C     a missing data indicator.
C
      DO 110 JLOOP = 1 , KLEN
        IF (PARRAY(JLOOP).NE.PMISS) THEN
          PMAX = PARRAY(JLOOP)
          PMIN = PARRAY(JLOOP)
          IOFF = JLOOP
          GO TO 120
        ENDIF
  110 CONTINUE
C
  120 CONTINUE
C
C     Extract maximum and minimum values.
C
      DO 130 JLOOP = IOFF+1 , KLEN
        IF (PARRAY(JLOOP).NE.PMISS) THEN
          PMAX = MAX(PMAX,PARRAY(JLOOP))
          PMIN = MIN(PMIN,PARRAY(JLOOP))
        ENDIF
  130 CONTINUE
C
C     Adjust to an acceptable 'tiny' minimum
C
#if defined (__uxp__) || defined (__INTEL_COMPILER)
      VSMALL = TINY(PMIN)
#else
      VSMALL = JPSMALL
#endif
      IF( (PMIN.NE.0.0).AND.(ABS(PMIN).LT.VSMALL) )
     X   PMIN = SIGN(VSMALL,PMIN)
C
C     ----------------------------------------------------------------
C*    Section 9. Return to calling routine.
C     ----------------------------------------------------------------
C
  900 CONTINUE
C
      RETURN
C
      END
