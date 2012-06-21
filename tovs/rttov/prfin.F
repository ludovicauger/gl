      SUBROUTINE PRFIN(PPRES,PAV,PSAV,PSSV,PCV,PEMIS,
     * KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,KNCHPF,
     * PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,
     * SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,
     * XPATH,XPATH1,SQTPTH,XPATHS,SNAD2,CNAD2,CZEN,CZEN2,SZEN2,
     * FRACPC,NLEVCD,
     * TEMP,WMIX,OZON,CLDW,TA,WMIXS,TS,SURFP,CLDP,CLDF,EMIS,
     * NLEVSF,FRACPS,NSTYPE,SURFW,
     * IERR)
C
C**** *PRFIN* - SETS UP PROFILE VARIABLES FOR *RT* CALCULATIONS.
C
C     PURPOSE.
C     --------
C          TO SET UP PROFILE-DEPENDENT VARIABLES FOR SUBSEQUENT
C          *RT* CALCULATIONS BY OTHER SUBROUTINES OF RTTOV.
C          A CHECK IS MADE THAT THE PROFILE IS WITHIN REASONABLE LIMITS
C
C**   INTERFACE.
C     ----------
C      CALL PRFIN(PPRES,PAV,PSAV,PSSV,PCV,PEMIS,KNPF,KLENPF,
C     * KNAV,KNSAV,KNSSV,KNCV,KNCHPF,PANGL,PANGA,PANGS,PANGSA,PGRODY,
C     * KSURF,KSAT,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,IERR)
C
C   Input
C   -----
C          PPRES(KLENPF)  pressure levels (hPa) of atmospheric profile vectors
C          PAV(KLENPF,KNAV,KNPF)         atmospheric profile variables
C          PSAV(KNSAV,KNPF)              surface air variables
C          PSSV(KNSSV,KNPF)              surface skin variables
C          PCV(KNCV,KNPF)           cloud variables (do we keep this option?)
C          PEMIS(KNCHPF)           surface emissivities
C          KNPF           number of profiles(no restriction affects memory requirements)
C          KLENPF         length of atmospheric profile vectors 
C          KNAV           number of atmospheric profile variables 
C          KNSAV          number of surface air variables 
C          KNSSV          number of surface skin variables
C          KNCV           number of cloud variables 
C          KNCHPF         number of channels*profiles
C          PANGL(KNPF)    satellite local zenith angle (deg) (in 1B dataset)
C          PANGA(KNPF)    satellite local azimuth angle (deg) (in 1B dataset)
C          PANGS(KNPF)    solar zenith angle at surface (deg) (in 1B dataset)
C          PANGSA(KNPF)   relative satellite solar azimuth angle.
C          PGRODY(6)      grody type microwave emissivity coeffs
C          KSURF(KNPF)    surface type index
C          KSAT           satellite index (see RTTVI)
C
C   Output
C   ------
C          SQWVAP         SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C          SQOZON         SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C          SQQ            SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C          SQQA           SQWVAP*PATH
C          SQQO           SQRT(SEC(VIEW PATH AT SURFACE))*SQOOZN
C          XXM            FUNCS OF PROFILE FOR MIXED GAS CALC.
C          XXW            FUNCS OF PROFILE FOR WATER VAP CALC.
C          XXO            FUNCS OF PROFILE FOR OZONE CALC.
C          IERR           SET TO 10-19 IF PROFILE OUTSIDE LIMITS
C                         SET TO 20-29 IF PROFILE IS UNPHYSICAL
C          ALSO PUTS OUTPUTS IN *COMMONS * /GEOPTH/, /SURF/, /PRFVAR/,*
C          * /IRCLD/ * /GRODY/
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
C
C     MODIFICATIONS.
C     --------------
C          12/8/92.  FOR VERSION 2.  MOVES OUTPUTS TO ARGUMENTS.
C          10/12/96  EXTENDED PROFILE VECTOR TO INCLUDE STRAT WV AND OZONE
C                    AND INPUT IS NOW Q NOT LNQ
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "geocon.h"
#include "grody.h"
#include "prflim.h"
#include "prfcon.h"
#include "xxtau.h"
C
      INTEGER, INTENT(IN) :: KNPF,KNCHPF
      REAL PANGL(KNPF),PANGS(KNPF),PANGA(KNPF),PANGSA(KNPF)
      REAL PPRES(NJPLEV),PEMIS(KNCHPF)
      REAL PAV(NJPLEV,NJPNAV,KNPF),PSAV(NJPNSAV,KNPF)
      REAL PCV(NJPNCV,KNPF),PSSV(NJPNSSV,KNPF),PGRODY(6,KNPF)
      INTEGER KSURF(KNPF)
      INTEGER IERR(KNPF,NJPNSAT),IERRL
      REAL XPATH(JPPF),XPATH1(JPPF),SQTPTH(JPPF),XPATHS(JPPF)
      REAL SNAD2(JPPF),CNAD2(JPPF),CZEN(JPPF),CZEN2(JPPF)
      REAL SZEN2(JPPF)
      REAL FRACPC(JPPF)
      INTEGER NLEVCD(JPPF)
      REAL TEMP(JPLEV,JPPF),WMIX(JPLEV,JPPF),OZON(JPLEV,JPPF),
     *CLDW(JPLEV,JPPF),TA(JPPF),WMIXS(JPPF),
     *TS(JPPF),SURFP(JPPF),CLDP(JPPF),CLDF(JPPF),
     *EMIS(JPCHPF)
      REAL FRACPS(JPPF),SURFW(JPPF)
      INTEGER NLEVSF(JPPF),NSTYPE(JPPF)
      DATA ZANGMX/89./,ZPTHMX/1.0E6/
C      
      IERR(:,:) = 0
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE-DEPENDENT 'KNOWN' QUANTITIES.
C               --- -- ----------------- ------- ----------
 100  CONTINUE
C
C*         1.1  SATELLITE AND SOLAR GEOMETRY.
C
      DO 110 J=1,KNPF
           ZA=SIN(PANGL(J)*DEG2RAD)           ! SINE ZENITH ANG
           CZEN(J)=COS(PANGL(J)*DEG2RAD)      ! COSINE ZENITH ANG
           SZEN2(J)=ZA*ZA                     ! SQUARE OF SINE ZENITH ANGLE
           CZEN2(J)=1.0-SZEN2(J)              ! SQUARE OF COS ZENITH ANGLE
           XPATH(J)=1./SQRT(1.-ZA*ZA)         ! VIEW ANGLE PATH FACTOR
           SQTPTH(J)=SQRT(XPATH(J))           ! .. AND ITS SQUARE ROOT
           XPATH1(J)=XPATH(J)-1.              ! .. AND PATH FACTOR - 1
           SNADA=ZA/RATOE(KSAT)               ! SINE NADIR ANGLE
           SNAD2(J)= SNADA*SNADA              ! SINE NADIR ANGLE SQUARED
           CNAD2(J)= 1.0-SNAD2(J)             ! COS NADIR ANGLE SQUARED
C
           IF (PANGS(J).LE.ZANGMX) THEN
                XPATHS(J)=1./COS(PANGS(J)*DEG2RAD)     ! SOLAR PATH FACTOR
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
C*         2.   UNPACK PROFILE VECTORS.
C               ------ ------- -------
 200  CONTINUE
      DO 280 J=1,KNPF
C....check input pressure consistent with RT model for first profile
           DO 205 JL = 1 , KLENPF
               IF(ABS(PPRES(JL)-XPRES(JL)) .GT. 0.1)THEN
                 IERR(J,KSAT) = 20
                 RETURN
               ENDIF
 205       CONTINUE
C....temperature      
           DO 210 JL=1,KLENPF
               TEMP(JL,J) = PAV(JL,1,J)         ! Temp degK
 210       CONTINUE
C....water vapour
           DO 220 JL=1,KLENPF
               WMIX(JL,J) = PAV(JL,2,J)*1000. !Water vapour mass mix 
 220       CONTINUE                               !ratio kg/kg --> g/kg       
C....ozone
           DO 230 JL=1,KLENPF              ! ozone profile kg/kg -->ppmv
               OZON(JL,J) = PAV(JL,3,J)*RCNV 
 230       CONTINUE
C...cloud liquid water  
           DO 240 JL=1,KLENPF              ! Cloud liquid water (kg/kg)
               CLDW(JL,J) = PAV(JL,4,J) 
 240       CONTINUE
C...surface variables     
        TA(J)    = PSAV(1,J)             ! 2m temp  
        WMIXS(J) = PSAV(2,J)*1000.       ! 2m q (g/kg)
        TS(J)    = PSSV(1,J)             ! skin temp
        SURFP(J) = PSAV(3,J)             ! surface pressure hPa
        SURFW(J) = SQRT(PSAV(4,J)*PSAV(4,J)+PSAV(5,J)*PSAV(5,J))!10m wind speed (m/s)
        IF (PSAV(4,J).EQ.0.) THEN
          IF (PSAV(5,J).GE.0.) THEN
            THETA=PI/2.
          ELSE
            THETA=-PI/2.
          ENDIF
        ELSE
          THETA=ATAN(PSAV(5,J)/PSAV(4,J))
          IF (PSAV(4,J).LT.0.)THETA=THETA+PI
        ENDIF
        D=MOD(630.-THETA/DEG2RAD,360.)
C        SURFD(J) = D                     ! Surface wind direction (deg)
C...cloud variables        
        CLDP(J)  = PCV(1,J)              ! cloud top pressure (hPa)
        CLDF(J)  = PCV(2,J)              ! cloud fraction (0-1)
C.. transfer grody parameters to common
        DO 270 JN = 1 , 6
          RGRODY(JN,J) = PGRODY(JN,J)        
 270    CONTINUE
 280  CONTINUE
C
C..surface emissivity for each channel
      DO 260 J = 1 , KNCHPF
        EMIS(J) = PEMIS(J)               ! surface emissivity (0-1)
 260  CONTINUE
C     -----------------------------------------------------------------
C*         3    PERFORM CHECK OF PROFILE PARAMETERS.
C               ------- ----- -- ------- -----------
 300  CONTINUE
      DO 350 J=1,KNPF  ! Start profile loop-----------------------
C
C  Check surface pressure within limits
      IF ((SURFP(J) .GT. 1100.0) .OR. (SURFP(J).LT.400.0)) THEN
        IERR(J,KSAT) = 26
      ENDIF
C  Check surface temps within hard limits, else fail
      IF ((TA(J).GT.400.0) .OR. (TA(J).LT.150.0) .OR.
     *    (TS(J).GT.400.0) .OR. (TS(J).LT.150.0)) THEN
        IERR(J,KSAT) = 21
      ENDIF
C
C  Check surface water vapour within reasonable limits 
C      IF(WMIXS(J).GT.QMAX(JPLEV,KSAT).OR.
C     * WMIXS(J).LT.QMIN(JPLEV,KSAT))THEN
C        WRITE(0,*)' BAD SURFACE Q ',WMIXS(J)
C        IERR(J,KSAT) = 15
C      ENDIF
C  Check surface water vapour within physical limits 
       IF(WMIXS(J).LT.0..OR.WMIXS(J).GT.50.)THEN
         IERR(J,KSAT) = 25
       ENDIF
C  Check surface wind speed within physical limits 
      IF(SURFW(J).LT.0..OR.SURFW(J).GT.100.)THEN
        IERR(J,KSAT) = 27
      ENDIF
C 
      IERRL=0
      DO 330 JL = 1 , KLENPF  ! Start level loop---------------------
C         
C  Check temperature profile within soft limits for rttov
        IF ((XPRES(JL).LE.SURFP(J)) .AND.
     *   ((TEMP(JL,J).GT.TMAX(JL,KSAT)).OR.
     *   (TEMP(JL,J).LT.TMIN(JL,KSAT))))THEN
          IERRL=11
        ENDIF
C  Check temperature profile within hard limits
        IF ((XPRES(JL).LE.SURFP(J)) .AND.
     *   ((TEMP(JL,J).GT.400.0) .OR. (TEMP(JL,J).LT.150.0))) THEN
          IERRL=21
        ENDIF
C         
C  Check water vapour profile within soft limits for rttov
C       IF ((XPRES(JL).LE.SURFP(J)) .AND.
C    *   ((WMIX(JL,J).GT.QMAX(JL,KSAT)).OR.
C    *   (WMIX(JL,J).LT.QMIN(JL,KSAT))))THEN
C         WRITE(0,*)' BAD Q LEVEL ',JL,WMIX(JL,J)
C         IERRL=12
C       ENDIF
C  Check water vapour profile within hard limits for rttov
        IF ((XPRES(JL).LE.SURFP(J)) .AND.
     *   ((WMIX(JL,J).LT.0.).OR.(WMIX(JL,J).GT.50.)))THEN
          IERRL=22
        ENDIF
C         
C  Check ozone profile within soft limits for rttov
        IF ((XPRES(JL).LE.SURFP(J)) .AND.
     * ((OZON(JL,J).GT.OZMAX(JL,KSAT)).OR.
     * (OZON(JL,J).LT.OZMIN(JL,KSAT))))THEN
          IERRL=13
        ENDIF
C  Check ozone profile within hard limits for rttov
        IF ((XPRES(JL).LE.SURFP(J)) .AND.
     * ((OZON(JL,J).LT.0.).OR.(OZON(JL,J).GT.20)))THEN
          IERRL=23
        ENDIF
 330  CONTINUE  ! end level loop ------------------------------------
      IERR(J,KSAT)=IERRL
 350  CONTINUE  ! end profile loop ----------------------------------
C
C     -----------------------------------------------------------------
C*         4.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 400  CONTINUE
C
C*         4.1  SET SURFACE PRESSURE PARAMETERS.
C
      CALL PRSLEV(SURFP,NLEVSF,FRACPS,KNPF)
C
C*         4.2  SET CLOUD PRESSURE PARAMETERS.
C
      CALL PRSLEV(CLDP,NLEVCD,FRACPC,KNPF)
C
C*         4.3  SET MICROWAVE CLOUD PARAMETERS.
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C*         5.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 500  CONTINUE
      CALL PRFTAU(KNPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,
     * XPATH,XPATH1,SQTPTH,KSAT,
     * TEMP,WMIX,OZON)

C
C     -----------------------------------------------------------------
C
      RETURN
      END



