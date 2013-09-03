C Copyright 1981-2007 ECMWF
C 
C Licensed under the GNU Lesser General Public License which
C incorporates the terms and conditions of version 3 of the GNU
C General Public License.
C See LICENSE and gpl-3.0.txt for details.
C

      SUBROUTINE GRSMAX (PMAX)
C
C---->
C**** GRSMAX - Set user defined maximum value for routine GRIBEX.
C
C     Purpose.
C     --------
C
C           Set user defined maximum value for GRIB code for
C           routine GRIBEX.
C
C**   Interface.
C     ----------
C
C           CALL GRSMAX (PMAX)
C
C           Integer    K.
C           Real       P.
C           Logical    O.
C           Character  H.
C
C               Input Parameters.
C               -----------------
C
C               PMAX        - Maximum value required.
C
C               Output Parameters.
C               ------------------
C
C               None.
C
C     Method.
C     -------
C
C           The flag variable NFMAX is set to indicate that the
C           user has supplied a maximum value and the variable
C           FMAX is set to the required maximum value. These
C           variables are in the common area. All other parameters
C           are also set to default values, if they have not already
C           been set by the user.
C
C     Externals.
C     ----------
C
C           None.
C
C     Reference.
C     ----------
C
C           See subroutine GRIBEX.
C
C     Comments.
C     ---------
C
C           Routine contains Sections 0 to 1 and Section 9.
C
C     Author.
C     -------
C
C           J. Hennessy      ECMWF      25.06.91
C
C     Modifications.
C     --------------
C
C           J. Hennessy      ECMWF      28.08.91
C           Changes to some comments only.
C
C           J. Hennessy      ECMWF      14.11.91
C           Changes to common area.
C
C           J.D.Chambers     ECMWF      13.09.94
C           Add NONOFF and NOABORT, use grbcom.h
C
C           J. Clochard, Meteo France, for ECMWF - March 1998.
C           Use GRSDEF routine for default setting.
C
C           J. Clochard, Meteo France, for ECMWF - June 1999.
C           Use a static variable to determine if initialisation of
C           default values has already been done for common area
C           variables.
C
C----<
C     ----------------------------------------------------------------
C*    Section 0 . Definition of variables.
C     ----------------------------------------------------------------
C
      IMPLICIT NONE
C
#include "grbcom.h"
C
      REAL    PMAX
C
      LOGICAL LFIRST
      SAVE LFIRST
C
      DATA LFIRST / .TRUE. /
C
C     ----------------------------------------------------------------
C*    Section 1 . Set values.
C     ----------------------------------------------------------------
C
  100 CONTINUE
C
      IF (LFIRST) THEN
C
C       Common area variables may have not been set, so start by
C       trying to set default values.
C
        CALL GRSDEF
        LFIRST=.FALSE.
C
      ENDIF
C
C     Set maximum value to required value.
C
      FMAX   = PMAX
C
C     Maximum value supplied by user flag. Set to on.
C
      NFMAX  = 1
C
C     ----------------------------------------------------------------
C*    Section 9 . Return to calling routine.
C     ----------------------------------------------------------------
C
  900 CONTINUE
C
      RETURN
C
      END
