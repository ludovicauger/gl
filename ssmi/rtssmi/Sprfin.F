      SUBROUTINE SPRFIN(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,
     *                 PPRES,PANGL,PAZIS,PANGS,PANGA,KCLD,KSURF,KSAT,
     *                 PAV,PSAV,PSSV,PCV,
     *                 PSQWV,PSQQ,PXXM,PXXW,PXXO,PXXCW,KFLCW)
C
C**** *PRFIN* - SETS UP PROFILE VARIABLES FOR *RT* CALCULATIONS.
C
C     PURPOSE.
C     --------
C          TO SET UP PROFILE-DEPENDENT VARIABLES FOR SUBSEQUENT
C          *RT* CALCULATIONS BY OTHER SUBROUTINES OF RTATOV.
C
C**   INTERFACE.
C     ----------
C    *CALL*     *PRFIN(KNPF,KLAPF,KNAV,KNSAV,KNSSV,KNCV,*
C    *                 PPRES,PANGL,PANGS,PANGA,KCLD,KSURF,KSAT,    *
C    *                 PAV,PSAV,PSSV,PCV,               *
C    *                 PSQQ,PXXM,PXXW,PXXO,PXXCW,KFLCW) *
C               *KNPF*  -  INPUT NUMBER OF PROFILE VECTORS
C               *KLAPF* -  INPUT LENGTH OF EACH ATM PROFILE VECTOR
C               *KNAV*  -  INPUT NO. OF ATMOSPHERIC PROFILE VARIABLES
C               *KNSAV* -  INPUT NO. OF SURFACE AIR VARIABLES
C               *KNSSV* -  INPUT NO. OF SURFACE SKIN VARIABLES
C               *KNCV*  -  INPUT NO. OF CLOUD VARIABLES
C               *PPRES* -  INPUT PRESSURE LEVELS OF ATM PROFILE
C               *PANGL* -  INPUT SAT NADIR ANGLE FOR EACH PROFILE
C               *PAZIS* -  INPUT SAT LOCAL AZIMUTH/NORTH
C               *PANGS* -  INPUT SOLAR ZENTIH ANGLE FOR EACH PROFILE
C               *PANGA* -  INPUT AZIMUTH ANGLE BETWEEN SOLAR AND VIEW DIRN.
C               *KCLD*  -  INPUT INDEX OF CLOUD TYPE.
C               *KSURF* -  INPUT SURFACE TYPE INDEX FOR EACH PROFILE.
C               *KSAT*  -  INPUT SATELLITE INDEX.
C               *PAV*   -  INPUT ATM PROFILE VARIABLES
C               *PSAV*  -  INPUT SURFACE AIR VARIABLES
C               *PSSV*  -  INPUT SURFACE SKIN VARIABLES
C               *PCV*   -  INPUT CLOUD VARIABLES
C               *PSQWV*  - OUTPUT SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C               *PSQQ*   - OUTPUT SQRT(SEC(VIEW PATH AT SURFACE))*PSQWV
C               *PXXM*   - OUTPUT FUNCS OF PROFILE FOR MIXED GAS CALC.
C               *PXXW*   - OUTPUT FUNCS OF PROFILE FOR WATER VAP CALC.
C               *PXXO*   - OUTPUT FUNCS OF PROFILE FOR OZONE CALC.
C               *PXXCW*  - OUTPUT FUNCS OF PROFILE FOR CLOUD LIQ. CALC.
C               *KFLCW*  - OUTPUT FLAG TO SWITCH ON CLOUD WATER CALC.
C          ALSO PUTS OUTPUTS IN *COMMON*S * /GEOPTH/, /SURF/, /PRFVAR/,*
C          * /IRCLD/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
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
C          L.PHALIPPOU    *ECMWF*       30/03/95.
C
C     MODIFICATIONS.
C     --------------
C          12/8/92.  FOR VERSION 2.  MOVES OUTPUTS TO ARGUMENTS.
C          23/6/93.  FOR RTATOV
C          30/03/95. FOR SSM/I GEOMETRY AND WIND
C          27/08/98.  LOOP OPTIMISATION (E. GERARD
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sgeocon.h"
#include "Sgeopth.h"
#include "Ssurf.h"
#include "Sprfvar.h"
#include "Sircld.h"
C
      REAL PPRES(*),PANGL(*),PAZIS(*),PANGS(*),PANGA(*)
      INTEGER KSURF(*),KCLD(*)
      REAL PAV(JPLAPF,JPNAV,*),PSAV(JPNSAV,*),
     *PSSV(JPNSSV,*),PCV(JPNCV,*)
      REAL PSQWV(JPLEV,*),PSQQ(JPLEV,*),PXXM(JPCOFM,JPLEV,*),
     *PXXW(JPCOFW,JPLEV,*),PXXO(2,*),PXXCW(2,JPLEV,*)
      DATA DTR/0.0174533/           ! DEGS TO RADS = PI/180
      DATA ZANGMX/89./,ZPTHMX/1.0E6/
      DATA ZTOTOC/476207./   ! = 4.670E6/9.80665 =
C                            ! CONVERTS HPA*(KG/KG) TO DOBSON UNITS
C
C     -----------------------------------------------------------------
C*         1.   UNPACK PROFILE VECTOR.
C               ------ ------- ------
 100  CONTINUE
      DO 130 J=1,KNPF
           DO 110 JL=1,KLAPF
                TEMP(JL,J)=PAV(JL,1,J)
                WMIX(JL,J)=PAV(JL,2,J)*1000.  ! KG/KG TO G/KG
                OMIX(JL,J)=PAV(JL,3,J)        ! KG/KG
                CLW(JL,J)=PAV(JL,4,J)         ! CLOUD LIQUID STRUCTURE
 110       CONTINUE
 130  CONTINUE
C 
      DO 140 J=1,KNPF
           SURFP(J)=PSAV(1,J)
           SURFW(J)=PSAV(2,J)
C          PSAV(3,J) is not used for now           
           TA(J)=PSAV(4,J)
           WMIXS(J)=PSAV(5,J)*1000.       ! G/KG  NOT CURRENTLY USED
           OMIXS(J)=PSAV(6,J)
           CLWS(J)=PSAV(7,J)     
C           
           TS(J)=PSSV(1,J)
           EMSMW(1,J)=PSSV(2,J)
           EMSMW(2,J)=PSSV(3,J)
           EMSMW(3,J)=PSSV(4,J)
           EMSMW(4,J)=PSSV(5,J)
           EMSIR(J)=PSSV(6,J)
C           
           CLDF(J)=PCV(1,J)
           CLDPT(J)=PCV(2,J)
           CLDPB(J)=PCV(3,J)
           CLDER(J)=PCV(4,J)
 140  CONTINUE
C
      KFLCW=1                             ! CLOUD ALWAYS EXIST
C
C 
C     -----------------------------------------------------------------
C*         2.   SET UP PROFILE-DEPENDENT 'KNOWN' QUANTITIES.
C               --- -- ----------------- ------- ----------
 200  CONTINUE
C
C*         2.1  SATELLITE AND SOLAR GEOMETRY.
C
      DO 210 J=1,KNPF
           XINC(J)=ASIN(SIN(PANGL(J)*DTR)*RATOE(KSAT)) !INCIDENCE ANGLE
           XPATH(J)=1./COS(XINC(J))           ! VIEW ANGLE PATH FACTOR
           SQTPTH(J)=SQRT(XPATH(J))           ! .. AND ITS SQUARE ROOT
           XPATH1(J)=XPATH(J)-1.              ! .. AND PATH FACTOR - 1
C
C          Azimuth angle between (-wind) and the boresight direction:
C          function of PAZIS and the wind direction PSAV(2,J).
C          set to zero for now (not used)
           XAZI(J)=0.
C           
           IF (PANGS(J).LE.ZANGMX) THEN
                XPATHS(J)=1./COS(PANGS(J)*DTR)     ! SOLAR PATH FACTOR
           ELSE                          ! IF SUN NEAR/BELOW HORIZON,
                XPATHS(J)=ZPTHMX         ! SET TO VERY LARGE VALUE
           ENDIF
           XAZIMS(J)=COS(PANGA(J)*DTR)
 210  CONTINUE
C
C*         2.2  SET UP SURFACE TYPE INFO.
C
      DO 220 J=1,KNPF
           NSTYP(J)=KSURF(J)
 220  CONTINUE
C
C*         1.3  SET UP CLOUD TYPE INFO.
C
      DO 230 J=1,KNPF
           NCTYP(J)=KCLD(J)
 230  CONTINUE
C
C     -----------------------------------------------------------------
C*         3.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 300  CONTINUE
C
C*         3.1  EXTRAPOLATE UPPER LEVEL HUMIDITY.
C
C     CALL SEXTHUM(KNPF)                          ! NO LONGER DONE HERE
C
C*         3.2  SET SURFACE PRESSURE PARAMETERS.
C
      CALL SPRSLEV(SURFP,NLVSF,FRCPS,KNPF,KLAPF,PPRES)
C
C*         3.3  SET CLOUD PRESSURE PARAMETERS.
C
      CALL SPRSLEV(CLDPT,NLVCT,FRCPT,KNPF,KLAPF,PPRES)
      CALL SPRSLEV(CLDPB,NLVCB,FRCPB,KNPF,KLAPF,PPRES)
C
C*         3.4  INTEGRATE OZONE PROFILE.
C               (DOWN TO LOWEST PRESSURE LEVEL FOR CONSISTENCY)
C                NOT NEEDED FOR SSM/I
      DO 320 J=1,KNPF
C           ZTOTO=OMIX(1,J)*PPRES(1)
C           DO 310 JL=2,KLAPF
C                ZTOTO=ZTOTO+0.5*(OMIX(JL,J)+OMIX(JL-1,J))*
C     *                  (PPRES(JL)-PPRES(JL-1))
C 310       CONTINUE
           TOTO(J)=0.
 320  CONTINUE
C
C     -----------------------------------------------------------------
C*         4.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 400  CONTINUE
      CALL SPRFTAU(KNPF,KLAPF,PSQWV,PSQQ,PXXM,PXXW,PXXO,PXXCW,KFLCW)
C
C     -----------------------------------------------------------------
C
      RETURN
      END



