      SUBROUTINE PRFIN(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,
     *                 SQWVAP,SQQ,XXM,XXW,XXO)
C
C**** *PRFIN* - SETS UP PROFILE VARIABLES FOR *RT* CALCULATIONS.
C
C     PURPOSE.
C     --------
C          TO SET UP PROFILE-DEPENDENT VARIABLES FOR SUBSEQUENT
C          *RT* CALCULATIONS BY OTHER SUBROUTINES OF RTTOV.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRFIN(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,*
C                     *SQWVAP,SQQ,XXM,XXW,XXO)*
C               *PROF*  -  INPUT PROFILE VECTORS
C               *KNPF*  -  INPUT NUMBER OF PROFILE VECTORS
C               *KLENPF* - INPUT LENGTH OF EACH PROFILE VECTOR
C               *PANGL* -  INPUT SAT NADIR ANGLE FOR EACH PROFILE
C               *PANGS* -  INPUT SOLAR ZENTIH ANGLE FOR EACH PROFILE
C               *KSURF* -  INPUT SURFACE TYPE INDEX FOR EACH PROFILE.
C               *KSAT*  -  INPUT SATELLITE INDEX.
C               *SQWVAP* - OUTPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ*    - OUTPUT SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C               *XXM*    - OUTPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - OUTPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - OUTPUT FUNCS OF PROFILE FOR OZONE CALC.
C          ALSO PUTS OUTPUTS IN *COMMON*S * /GEOPTH/, /SURF/, /PRFVAR/,*
C          * /IRCLD/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          EXTHUM:  EXTRAPOLATES UPPER LEVEL HUMIDITY PROFILE
C          PRSLEV:  FINDS PARAMS LOCATING A GIVEN PRESSURE ON AN ARRAY
C                   OF FIXED PRESSURE LEVELS
C          PRFTAU:  SETS UP PROFILE VARIABLES FOR OPTICAL DEPTH CALCS.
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
C          12/8/92.  FOR VERSION 2.  MOVES OUTPUTS TO ARGUMENTS.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "geocon.h"
#include "geopth.h"
#include "surf.h"
#include "prfvar.h"
#include "ircld.h"
#include "xxtau.h"
C
      REAL PROF(KLENPF,*),PANGL(*),PANGS(*)
      INTEGER KSURF(*)
      DATA DTR/0.0174533/           ! DEGS TO RADS = PI/180
      DATA ZANGMX/89./,ZPTHMX/1.0E6/
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE-DEPENDENT 'KNOWN' QUANTITIES.
C               --- -- ----------------- ------- ----------
 100  CONTINUE
C
C*         1.1  SATELLITE AND SOLAR GEOMETRY.
C
      DO 110 J=1,KNPF
           ZA=SIN(PANGL(J)*DTR)*RATOE(KSAT)
           XPATH(J)=1./SQRT(1.-ZA*ZA)         ! VIEW ANGLE PATH FACTOR
           SQTPTH(J)=SQRT(XPATH(J))           ! .. AND ITS SQUARE ROOT
           XPATH1(J)=XPATH(J)-1.              ! .. AND PATH FACTOR - 1
C
           IF (PANGS(J).LE.ZANGMX) THEN
                XPATHS(J)=1./COS(PANGS(J)*DTR)     ! SOLAR PATH FACTOR
           ELSE                          ! IF SUN NEAR/BELOW HORIZON,
                XPATHS(J)=ZPTHMX         ! SET TO VERY LARGE VALUE
           ENDIF
 110  CONTINUE
C
C*         1.2  SET UP SURFACE TYPE INFO.
C
      DO 120 J=1,KNPF
           NSTYPE(J)=KSURF(J)
 120  CONTINUE
C
C     -----------------------------------------------------------------
C*         2.   UNPACK PROFILE VECTOR.
C               ------ ------- ------
 200  CONTINUE
      DO 230 J=1,KNPF
           DO 210 JL=1,40
                TEMP(JL,J)=PROF(JL,J)
 210       CONTINUE
           DO 220 JL=41,55
                WMIX(JL-15,J)=EXP(PROF(JL,J)) !LN(MIX.RAT.) TO MIX.RAT.
 220       CONTINUE
 230  CONTINUE
      DO 240 J=1,KNPF
           TA(J)=PROF(56,J)
           WMIXS(J)=EXP(PROF(57,J))      ! NOT CURRENTLY USED
           TS(J)=PROF(58,J)
           SURFP(J)=PROF(59,J)
           TOTO(J)=PROF(60,J)
           CLDP(J)=PROF(61,J)
           CLDF(J)=PROF(62,J)
           EMSMW(1,J)=PROF(63,J)
           EMSMW(2,J)=PROF(64,J)          ! NOT CURRENTLY USED
           EMSMW(3,J)=PROF(65,J)          ! NOT CURRENTLY USED
           EMSMW(4,J)=PROF(66,J)          ! NOT CURRENTLY USED
           CLW(J)=PROF(67,J)             ! NOT CURRENTLY USED
 240  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 300  CONTINUE
C
C*         3.1  EXTRAPOLATE UPPER LEVEL HUMIDITY.
C
      CALL EXTHUM(KNPF)
C
C*         3.2  SET SURFACE PRESSURE PARAMETERS.
C
      CALL PRSLEV(SURFP,NLEVSF,FRACPS,KNPF)
C
C*         3.3  SET CLOUD PRESSURE PARAMETERS.
C
      CALL PRSLEV(CLDP,NLEVCD,FRACPC,KNPF)
C
C*         3.4  SET MICROWAVE CLOUD PARAMETERS.
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C*         4.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 400  CONTINUE
      CALL PRFTAU(KNPF,SQWVAP,SQQ,XXM,XXW,XXO,KSAT)
C
C     -----------------------------------------------------------------
C
      RETURN
      END



