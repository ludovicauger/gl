      SUBROUTINE SPRFINK(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,KPROF,JPCHAN,
     *                 PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,KSAT,
     *                 PAV,PSAV,PSSV,PCV,
     *                 PSQWV,PSQQ,PXXM,PXXW,PXXO,PXXCW,
     *                 PAV5,PSAV5,PSSV5,PCV5,
     *                 PSQWV5,PSQQ5,PXXM5,PXXW5,PXXO5,PXXCW5,KFLCW5)
C
C**** *PRFINK* - K OF SET-UP FOR PROFILE VARIABLES FOR *RT* CALCS.
C
C     PURPOSE.
C     --------
C          K OF ROUTINE
C          TO SET UP PROFILE-DEPENDENT VARIABLES FOR SUBSEQUENT
C          *RT* CALCULATIONS BY OTHER SUBROUTINES OF RTTOV.
C
C**   INTERFACE.
C     ----------
C    *   CALL    SPRFINK(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,     *
C    *                 PPRES,PANGL,PANGS,PANGA,KCLD,KSURF,KSAT,           *
C    *                 PAV,PSAV,PSSV,PCV,                      *
C    *                 PSQQ,PXXM,PXXW,PXXO,PXXCW,              *
C    *                 PAV5,PSAV5,PSSV5,PCV5,                  *
C    *                 PSQQ5,PXXM5,PXXW5,PXXO5,PXXCW5,KFLCW5)  *
C               *KNPF*  -  INPUT NUMBER OF PROFILE VECTORS
C               *KLAPF* -  INPUT LENGTH OF EACH ATM PROFILE VECTOR
C               *KNAV*  -  INPUT NO. OF ATMOSPHERIC PROFILE VARIABLES
C               *KNSAV* -  INPUT NO. OF SURFACE AIR VARIABLES
C               *KNSSV* -  INPUT NO. OF SURFACE SKIN VARIABLES
C               *KNCV*  -  INPUT NO. OF CLOUD VARIABLES
C               *KPROF* -  INPUT ARRAY OF PROFILE INDICES
C               *JPCHAN*-  INPUT NO. OF RADIANCES 
C               *PPRES* -  INPUT PRESSURE LEVELS OF ATM PROFILE
C               *PANGL* -  INPUT SAT NADIR ANGLE FOR EACH PROFILE
C               *PAZIS* -  INPUT SAT LOCAL AZIMUTH/NORTH
C               *PANGS* -  INPUT SOLAR ZENTIH ANGLE FOR EACH PROFILE
C               *PANGA* -  INPUT AZIMUTH ANGLE BETWEEN SOLAR AND VIEW DIRN.
C               *KCLD*  -  INPUT INDEX OF CLOUD TYPE.
C               *KSURF* -  INPUT SURFACE TYPE INDEX FOR EACH PROFILE.
C               *KSAT*  -  INPUT SATELLITE INDEX.
C               *PAV*   -  OUTPUT K OF ATM PROFILE VARIABLES
C               *PSAV*  -  OUTPUT K OF SURFACE AIR VARIABLES
C               *PSSV*  -  OUTPUT K OF SURFACE SKIN VARIABLES
C               *PCV*   -  OUTPUT K OF CLOUD VARIABLES
C               *PSQWV*  - INPUT K OF SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PSQQ*   - INPUT K OF SQRT(SEC(VIEW PATH AT SURFACE))*PSQWV
C               *PXXM*   - INPUT K OF FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW*   - INPUT K OF FUNCS OF PROFILE FOR WATER VAP CALC.
C               *PXXO*   - INPUT K OF FUNCS OF PROFILE FOR OZONE CALC.
C               *PXXCW*  - INPUT K OF FUNCS OF PROFILE FOR CLOUD LIQ. CALC.
C               *PAV5*  -  INPUT ATM PROFILE VARIABLES
C               *PSAV5* -  INPUT SURFACE AIR VARIABLES
C               *PSSV5* -  INPUT SURFACE SKIN VARIABLES
C               *PCV5*  -  INPUT CLOUD VARIABLES
C               *PSQWV5* - INPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PSQQ5*  - INPUT SQRT(SEC(VIEW PATH AT SURFACE))*PSQWV
C               *PXXM5*  - INPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW5*  - INPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *PXXO5*  - INPUT FUNCS OF PROFILE FOR OZONE CALC.
C               *PXXCW5* - INPUT FUNCS OF PROFILE FOR CLOUD LIQ. CALC.
C               *KFLCW5* - INPUT FLAG TO SWITCH ON CLOUD WATER CALC.
C          ALSO TAKES INPUTS FROM *COMMON*S * /SURFTL/, /PRFVARTL/,*
C          * /IRCLDTL/, /PRFVAR/, /SURF/, /IRCLD/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          PRSLEVK:  K OF FINDING PARAMS LOCATING A GIVEN PRESSURE
C                     ON AN ARRAY OF FIXED PRESSURE LEVELS
C          PRFTAUK:  K OF SET-UP OF PROFILE VARIABLES
C                     FOR OPTICAL DEPTH CALCS.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        6/12/90.
C          L.PHALIPPOU    *ECMWF*       10/05/95.
C
C     MODIFICATIONS.
C     --------------
C          12/8/92.  FOR VERSION 2.  MOVES INPUTS TO ARGUMENTS.
C          23/6/93.  FOR RTATOV
C          27/08/98.  LOOP OPTIMISATION (E. GERARD)
C        
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sgeocon.h"
#include "Sgeopth.h"
#include "Ssurfk.h"
#include "Sprfvark.h"
#include "Sircldk.h"
C
      REAL PPRES(*),PANGL(*),PAZIS(*),PANGS(*),PANGA(*)
      INTEGER KSURF(*),KPROF(*),KCLD(*)
      REAL PAV(JPLAPF,JPNAV,*),PSAV(JPNSAV,*),
     *PSSV(JPNSSV,*),PCV(JPNCV,*)
      REAL PAV5(JPLAPF,JPNAV,*),PSAV5(JPNSAV,*),
     *PSSV5(JPNSSV,*),PCV5(JPNCV,*)
      REAL PSQWV(JPLEV,*),PSQQ(JPLEV,*),PXXM(JPCOFM,JPLEV,*),
     *PXXW(JPCOFW,JPLEV,*),PXXO(2,*),PXXCW(2,JPLEV,*)
      REAL PSQWV5(JPLEV,*),PSQQ5(JPLEV,*),PXXM5(JPCOFM,JPLEV,*),
     *PXXW5(JPCOFW,JPLEV,*),PXXO5(2,*),PXXCW5(2,JPLEV,*)
      DATA DTR/0.0174533/           ! DEGS TO RADS = PI/180
      DATA ZANGMX/89./,ZPTHMX/1.0E6/
      DATA ZTOTOC/476207./   ! = 4.670E6/9.80665 =
C                            ! CONVERTS HPA*(KG/KG) TO DOBSON UNITS
C
C     -----------------------------------------------------------------
C*         4.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 400  CONTINUE
      CALL SPRFTAUK(KNPF,KPROF,JPCHAN,PSQWV,PSQQ,PXXM,PXXW,PXXO,PXXCW,
     *              PSQWV5,PSQQ5,PXXM5,PXXW5,PXXO5,PXXCW5,KFLCW5)
C
C     -----------------------------------------------------------------
C*         3.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 300  CONTINUE
C
C*         3.4  INTEGRATE OZONE PROFILE.
C               (DOWN TO LOWEST PRESSURE LEVEL FOR CONSISTENCY)
C                NOT NEEDED FOR SSM/I
C      DO 320 J=1,NCHAN
C           ZTOTO=TOTO(J)*ZTOTOC
C           TOTO(J)=0.
C           DO 310 JL=2,KLAPF
C                ZPP=0.5*(PPRES(JL)-PPRES(JL-1))
C                OMIX(JL,J)=OMIX(JL,J)+ZPP*ZTOTO
C                OMIX(JL-1,J)=OMIX(JL-1,J)+ZPP*ZTOTO
C 310       CONTINUE
C           OMIX(1,J)=OMIX(1,J)+PPRES(1)*ZTOTO
C 320  CONTINUE
C
C*         3.3  SET CLOUD PRESSURE PARAMETERS.
C
      CALL SPRSLEVK(CLDPT,NLVCT5,FRCPT,KNPF,KLAPF,PPRES,KPROF,JPCHAN)
      CALL SPRSLEVK(CLDPB,NLVCB5,FRCPB,KNPF,KLAPF,PPRES,KPROF,JPCHAN)
C
C*         3.2  SET SURFACE PRESSURE PARAMETERS.
C
      CALL SPRSLEVK(SURFP,NLVSF5,FRCPS,KNPF,KLAPF,PPRES,KPROF,JPCHAN)
C
C*         3.1  EXTRAPOLATE UPPER LEVEL HUMIDITY.
C
C     CALL SEXTHUMK(KNPF)                      ! NO LONGER DONE HERE
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE-DEPENDENT 'KNOWN' QUANTITIES.
C               --- -- ----------------- ------- ----------
 200  CONTINUE
C
C*         2.3  SET UP CLOUD TYPE INFO.
C
C          NO K REQUIRED
C
C*         2.2  SET UP SURFACE TYPE INFO.
C
C          NO K REQUIRED
C
C*         2.1  SATELLITE AND SOLAR GEOMETRY.
C
C          NO K REQUIRED
C
C     -----------------------------------------------------------------
C*         1.   UNPACK PROFILE VECTOR.
C               ------ ------- ------
 100  CONTINUE
      DO 140 J=1,NCHAN
           PSAV(1,J)=PSAV(1,J)+SURFP(J)
           SURFP(J)=0.
           PSAV(2,J)=PSAV(2,J)+SURFW(J)
           SURFW(J)=0.
C          PSAV(3,J) is not used for now           
           PSAV(4,J)=PSAV(4,J)+TA(J)
           TA(J)=0.
           PSAV(5,J)=PSAV(5,J)+WMIXS(J)*1000.  ! KG/KG TO G/KG
           WMIXS(J)=0.
           PSAV(6,J)=PSAV(6,J)+OMIXS(J)
           OMIXS(J)=0.
           PSAV(7,J)=PSAV(7,J)+CLWS(J)
           CLWS(J)=0.
C           
           PSSV(1,J)=PSSV(1,J)+TS(J)
           TS(J)=0.
           PSSV(2,J)=PSSV(2,J)+EMSMW(1,J)
           EMSMW(1,J)=0.
           PSSV(3,J)=PSSV(3,J)+EMSMW(2,J)
           EMSMW(2,J)=0.
           PSSV(4,J)=PSSV(4,J)+EMSMW(3,J)
           EMSMW(3,J)=0.
           PSSV(5,J)=PSSV(5,J)+EMSMW(4,J)
           EMSMW(4,J)=0.
           PSSV(6,J)=PSSV(6,J)+EMSIR(J)
           EMSIR(J)=0.
C           
           PCV(1,J)=PCV(1,J)+CLDF(J)
           CLDF(J)=0.
           PCV(2,J)=PCV(2,J)+CLDPT(J)
           CLDPT(J)=0.
           PCV(3,J)=PCV(3,J)+CLDPB(J)
           CLDPB(J)=0.
           PCV(4,J)=PCV(4,J)+CLDER(J)
           CLDER(J)=0.
 140  CONTINUE
      DO 130 J=1,NCHAN
           DO 110 JL=1,KLAPF
                PAV(JL,1,J)=PAV(JL,1,J)+TEMP(JL,J)
                TEMP(JL,J)=0.
                PAV(JL,2,J)=PAV(JL,2,J)+WMIX(JL,J)*1000.
C                                             ! KG/KG TO G/KG
                WMIX(JL,J)=0.
                PAV(JL,3,J)=PAV(JL,3,J)+OMIX(JL,J)
                OMIX(JL,J)=0.
                PAV(JL,4,J)=PAV(JL,4,J)+CLW(JL,J)
                CLW(JL,J)=0.
 110       CONTINUE
 130  CONTINUE
C
C
C     -----------------------------------------------------------------
      RETURN
      END
