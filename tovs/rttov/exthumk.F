      SUBROUTINE EXTHUMK(KNPF,KPROF,KNCHPF)
C
C**** *EXTHUMK* - K OF EXTRAPOLATE UPPER LEVEL HUMIDITY PROFILE.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE
C          TO EXTEND MIXING RATIO PROFILE INTO STRATOSPHERE IN
C          A REASONABLE WAY.
C
C**   INTERFACE.
C     ----------
C          *CALL* *EXTHUMK(KNPF,KPROF,KNCHPF)*
C               *KNPF*:  NO. OF PROFILES TO BE PROCESSED.
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES (*KNCHPF*)
C               *KNCHPF* - INPUT NUMBER OF RADIANCES (=CHANS*PROFS USED)
C          UPDATES ARRAY *WMIX* IN *COMMON/PRFVARK/ * USING INPUT FROM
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
C          ECMWF TECH MEM 176.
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
#include "prfvark.h"
#include "prfcon.h"
C
      INTEGER KPROF(*)
C
C     -----------------------------------------------------------------
C*         1.   EXTRAPOLATE HUMIDITY PROFILE.
C               ----------- -------- -------
 100  CONTINUE
      ILEV=NLEVW2+1
      DO 120 JNPF=1,KNCHPF
           JPF=KPROF(JNPF)
           ZWB=0.
           DO 110 J=NLEVW1,NLEVW2
                ZWMIX=WMIX(J,JNPF)
                IF (WMIX5(J,JPF).GT.WMIN) THEN     !
                     ZWB=ZWB+ZWMIX*WPRES3(J)    !
                ENDIF
 110       CONTINUE
           WMIX(ILEV,JNPF)=WMIX(ILEV,JNPF)+ZWB            !
 120  CONTINUE
C
C     -----------------------------------------------------------------
C
      RETURN
      END



