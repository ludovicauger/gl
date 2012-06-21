      SUBROUTINE PRFINAD(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,
     *            SQWVAP,SQQ,XXM,XXW,XXO,SQWVA5,SQQ5,XXM5,XXW5,XXO5)
C
C**** *PRFINAD* - AD OF SET-UP FOR PROFILE VARIABLES FOR *RT* CALCS.
C
C     PURPOSE.
C     --------
C          AD OF ROUTINE
C          TO SET UP PROFILE-DEPENDENT VARIABLES FOR SUBSEQUENT
C          *RT* CALCULATIONS BY OTHER SUBROUTINES OF RTTOV.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRFINAD(PROF,KNPF,KLENPF,PANGL,PANGS,KSURF,KSAT,*
C                *SQWVAP,SQQ,XXM,XXW,XXO,SQWVA5,SQQ5,XXM5,XXW5,XXO5)
C               *PROF*  -  OUTPUT AD OF PROFILE VECTORS
C               *KNPF*  -  INPUT NUMBER OF PROFILE VECTORS
C               *KLENPF* - INPUT LENGTH OF EACH PROFILE VECTOR
C               *PANGL* -  INPUT SAT NADIR ANGLE FOR EACH PROFILE
C               *PANGS* -  INPUT SOLAR ZENTIH ANGLE FOR EACH PROFILE
C               *KSURF* -  INPUT SURFACE TYPE INDEX FOR EACH PROFILE.
C               *KSAT*  -  INPUT SATELLITE INDEX.
C               *SQWVAP* - INPUT AD OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ*    - INPUT AD OF SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *XXM*    - INPUT AD OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW*    - INPUT AD OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO*    - INPUT AD OF FUNCS OF PROFILE FOR OZONE CALC.
C               *SQWVA5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *SQQ5*   - INPUT SQRT(SEC(VIEW PATH AT SURF)*SQWVAPP
C               *XXM5*   - INPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *XXW5*   - INPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *XXO5*   - INPUT FUNCS OF PROFILE FOR OZONE CALC.
C          ALSO TAKES INPUTS FROM *COMMON*S * /SURFTL/, /PRFVARTL/,*
C          * /IRCLDTL/, /PRFVAR/, /SURF/, /IRCLD/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          EXTHUMAD:  AD OF EXTRAPOLATION OF UPPER LEVEL HUM PROFILE
C          PRSLEVAD:  AD OF FINDING PARAMS LOCATING A GIVEN PRESSURE
C                     ON AN ARRAY OF FIXED PRESSURE LEVELS
C          PRFTAUAD:  AD OF SET-UP OF PROFILE VARIABLES
C                     FOR OPTICAL DEPTH CALCS.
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
C          12/8/92.  FOR VERSION 2.  MOVES INPUTS TO ARGUMENTS.
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "geocon.h"
#include "geopth.h"
#include "surftl.h"
#include "prfvartl.h"
#include "ircldtl.h"
#include "xxtautl.h"
C
      REAL PROF(KLENPF,*),PANGL(*),PANGS(*)
      INTEGER KSURF(*)
      DATA DTR/0.0174533/           ! DEGS TO RADS = PI/180
      DATA ZANGMX/89./,ZPTHMX/1.0E6/
C
C     -----------------------------------------------------------------
C*         4.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 400  CONTINUE
      CALL PRFTAUAD(KNPF,SQWVAP,SQQ,XXM,XXW,XXO,
     *                   SQWVA5,SQQ5,XXM5,XXW5,XXO5)
C
C     -----------------------------------------------------------------
C*         3.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 300  CONTINUE
C
C*         3.4  SET MICROWAVE CLOUD PARAMETERS.
C               NOT YET CODED.
C
C*         3.3  SET CLOUD PRESSURE PARAMETERS.
C
      CALL PRSLEVAD(CLDP,NLEVC5,FRACPC,KNPF)
C
C*         3.2  SET SURFACE PRESSURE PARAMETERS.
C
      CALL PRSLEVAD(SURFP,NLEVS5,FRACPS,KNPF)
C
C*         3.1  EXTRAPOLATE UPPER LEVEL HUMIDITY.
C
      CALL EXTHUMAD(KNPF)
C
C     -----------------------------------------------------------------
C*         2.   UNPACK PROFILE VECTOR.
C               ------ ------- ------
 200  CONTINUE
      DO 230 J=1,KNPF
           DO 210 JL=1,40
                PROF(JL,J)=TEMP(JL,J)
 210       CONTINUE
           DO 220 JL=41,55
                PROF(JL,J)=WMIX5(JL-15,J)*WMIX(JL-15,J)    !
C                         LN(MIX.RAT.) TO MIX.RAT.
 220       CONTINUE
 230  CONTINUE
      DO 240 J=1,KNPF
           PROF(56,J)=TA(J)
           PROF(57,J)=0.                   !
           PROF(58,J)=TS(J)
           PROF(59,J)=SURFP(J)
           PROF(60,J)=TOTO(J)
           PROF(61,J)=CLDP(J)
           PROF(62,J)=CLDF(J)
           PROF(63,J)=EMSMW(1,J)
           PROF(64,J)=0.       ! NOT CURRENTLY USED
           PROF(65,J)=0.       ! NOT CURRENTLY USED
           PROF(66,J)=0.       ! NOT CURRENTLY USED
           PROF(67,J)=0.       ! NOT CURRENTLY USED
 240  CONTINUE
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE-DEPENDENT 'KNOWN' QUANTITIES.
C               --- -- ----------------- ------- ----------
 100  CONTINUE
C
C*         1.2  SET UP SURFACE TYPE INFO.
C
C          NO AD REQUIRED
C
C*         1.1  SATELLITE AND SOLAR GEOMETRY.
C
C          NO AD REQUIRED
C
C     -----------------------------------------------------------------
C
      RETURN
      END



