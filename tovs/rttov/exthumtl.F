      SUBROUTINE EXTHUMTL(KNPF)
C
C**** *EXTHUMTL* - TL OF EXTRAPOLATE UPPER LEVEL HUMIDITY PROFILE.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE
C          TO EXTEND MIXING RATIO PROFILE INTO STRATOSPHERE IN
C          A REASONABLE WAY.
C
C**   INTERFACE.
C     ----------
C          *CALL* *EXTHUMTL(KNPF)*
C               *KNPF*:  NO. OF PROFILES TO BE PROCESSED.
C          UPDATES ARRAY *WMIX* IN *COMMON/PRFVARTL/ * USING INPUT FROM
C          *COMMON/PRFCON/ *.
C
C     METHOD.
C     -------
C          TAKE TOP TROPOSPHERIC MIXING RATIO (E.G. AT 300 MB) AND
C          EXTRAPOLATE WITH GIVEN FALL OFF INTO LOWER STRATOSPHERE
C          (E.G. TO 70 MB).  CONSTRAIN MIXING RATIO TO BE .GE. WMIN
C          (E.G. 0.003 G/KG).   IN UPPER STRAT, MIXING RATIO = WMIN.
C
C     EXTERNALS.
C     ----------
C          NONE.
C
C     REFERENCE.
C     ----------
C          ECMEF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        6/12/90.
C
C     MODIFICATIONS.
C     --------------
C          NONE.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
#include "cparam.h"
#include "prfvartl.h"
#include "prfcon.h"
C
C     -----------------------------------------------------------------
C*         1.   EXTRAPOLATE HUMIDITY PROFILE.
C               ----------- -------- -------
 100  CONTINUE
      DO 120 JNPF=1,KNPF
           ZWB=WMIX(NLEVW2+1,JNPF)
           DO 110 J=NLEVW1,NLEVW2
                IF (WMIX5(J,JNPF).GT.WMIN) THEN
                     ZWMIX=ZWB*WPRES3(J)    !
                ELSE
                     ZWMIX=0.               !
                ENDIF
                WMIX(J,JNPF)=ZWMIX            !
 110       CONTINUE
           DO 115 J=1,NLEVW1-1
                WMIX(J,JNPF)=0.                    !
 115       CONTINUE
 120  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



