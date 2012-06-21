      SUBROUTINE PRFINTL(PAV,PSAV,PSSV,PCV,PEMIS,
     *  KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,KNCHPF,
     *  PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT,
     *  SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,PSAV5,
     *  SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5,
     *  XPATH,XPATH1,SQTPTH,
     *  FRACPC,NLEVC5,
     *  TEMP,WMIX,OZON,CLDW,TA,WMIXS,TS,SURFP,CLDP,CLDF,EMIS,
     *  NLEVS5,SURFW5,FRACPS,SURFW)
C
C**** *PRFINTL* - TL OF SET-UP FOR PROFILE VARIABLES FOR *RT* CALCS.
C
C     PURPOSE.
C     --------
C          TL OF ROUTINE
C          TO SET UP PROFILE-DEPENDENT VARIABLES FOR SUBSEQUENT
C          *RT* CALCULATIONS BY OTHER SUBROUTINES OF RTTOV.
C
C**   INTERFACE.
C     ----------
C          *CALL* *PRFINTL(PAV,PSAV,PSSV,PCV,PEMIS, *
C     * KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,KNCHPF, *
C     * PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KSAT, *
C     * SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO, *
C     * PSAV5,SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)*
C
C   Input
C   -----                                        
C          PAV(KLENPF,KNAV,KNPF)  TL of atmospheric profile variables
C          PSAV(KNSAV,KNPF)       TL of surface air variables
C          PSSV(KNSSV,KNPF)       TL of surface skin variables
C          PCV(KNCV,KNPF)         TL of cloud variables 
C          PEMIS(KNCHPF)          TL of surface emissivities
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
C          PSAV5(KNSAV,KNPF)  surface air variables
C          SQWVA5         SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C          SQOZO5         SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C          SQQ5           SQRT(SEC(VIEW PATH AT SURF)*SQWVAP
C          SQQA5          PATH*SQWVAP
C          SQQO5          SQRT(SEC(VIEW PATH AT SURF)*SQOZON
C          XXM5           FUNCS OF PROFILE FOR MIXED GAS CALC.
C          XXW5           FUNCS OF PROFILE FOR WATER VAP CALC.
C          XXO5           FUNCS OF PROFILE FOR OZONE CALC.
C
C   Output
C   ------
C          SQWVAP         TL of SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C          SQOZON         TL of SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C          SQQ            TL of SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C          SQQA           TL of SQWVAP*PATH
C          SQQO           TL of SQRT(SEC(VIEW PATH AT SURFACE))*SQOOZN
C          XXM            TL of FUNCS OF PROFILE FOR MIXED GAS CALC.
C          XXW            TL of FUNCS OF PROFILE FOR WATER VAP CALC.
C          XXO            TL of FUNCS OF PROFILE FOR OZONE CALC.
C
C          ALSO INPUT FROM *COMMON*S * /PRFVAR/, /SURF/, /IRCLD/ *.
C          ALSO OUTPUTS IN *COMMON*S * /SURFTL/, /PRFVARTL/,*
C          * /IRCLDTL/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          PRSLEVTL:  TL OF FINDING PARAMS LOCATING A GIVEN PRESSURE
C                     ON AN ARRAY OF FIXED PRESSURE LEVELS
C          PRFTAUTL:  TL OF SET-UP OF PROFILE VARIABLES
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
C          12/8/92.  FOR VERSION 2.  MOVE SOME OUTPUTS TO ARGUMENTS.
C           8/7/97   ADDED OZONE AND EXTENDED WATER VAPOUR AND INPUT
C                    WATER VAPOUR NOW IN Q
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "geocon.h"
#include "grody.h"
#include "xxtautl.h"
C
C      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
      INTEGER, INTENT(IN) :: KNPF,KNCHPF
      REAL PANGL(KNPF),PANGS(KNPF),PANGA(KNPF),PANGSA(KNPF)
      REAL PEMIS(KNCHPF)
      REAL PAV(NJPLEV,NJPNAV,KNPF),PSAV(NJPNSAV,KNPF)
      REAL PSAV5(NJPNSAV,KNPF)
      REAL PCV(NJPNCV,KNPF),PSSV(NJPNSSV,KNPF),PGRODY(6,KNPF)
      INTEGER KSURF(KNPF)
      REAL XPATH(JPPF),XPATH1(JPPF),SQTPTH(JPPF)
      REAL FRACPC(JPPF)
      INTEGER NLEVC5(JPPF)
      REAL TEMP(JPLEV,JPPF),WMIX(JPLEV,JPPF),OZON(JPLEV,JPPF),
     *CLDW(JPLEV,JPPF),TA(JPPF),WMIXS(JPPF),
     *TS(JPPF),SURFP(JPPF),CLDP(JPPF),CLDF(JPPF),
     *EMIS(JPCHPF)
      INTEGER NLEVS5(JPPF)
      REAL SURFW5(JPPF)
      REAL FRACPS(JPPF),SURFW(JPPF)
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
C          NO TL REQUIRED
C
C*         1.2  SET UP SURFACE TYPE INFO.
C
C          NO TL REQUIRED
C
C     -----------------------------------------------------------------
C*         2.   UNPACK PROFILE VECTOR.
C               ------ ------- ------
 200  CONTINUE
      DO 280 J=1,KNPF
C....temperature profile......      
           DO 210 JL = 1,KLENPF
                TEMP(JL,J)=PAV(JL,1,J)         ! TEMP DEGK
 210       CONTINUE
C....water vapour profile...........
           DO 220 JL = 1,KLENPF
                WMIX(JL,J) = PAV(JL,2,J)*1000. ! WATER VAPOUR KG/KG-->g/kg
 220       CONTINUE
C.........ozone profile.......
           DO 230 JL = 1,KLENPF
                OZON(JL,J) = PAV(JL,3,J)*RCNV    ! OZONE KG/KG-->PPMV
 230       CONTINUE
C...cloud liquid water  
           DO 240 JL=1,KLENPF              ! Cloud liquid water (kg/kg)
               CLDW(JL,J) = PAV(JL,4,J) 
 240       CONTINUE
C 
C....surface variables 
           TA(J)   =  PSAV(1,J)             ! 2m temp
           WMIXS(J)=  0.                    !NOT CURRENTLY USED
           TS(J)   = PSSV(1,J)              ! skin temp
           SURFP(J) = PSAV(3,J)             ! surface pressure hPa
           IF ( SURFW5(J) > 0. ) THEN
            SURFW(J) = 
     &      (PSAV(4,J)*PSAV5(4,J)+PSAV(5,J)*PSAV5(5,J))/SURFW5(J) !10m wind speed (m/s)
           ELSE
            SURFW(J) = 0.
           ENDIF
C           SURFD(J) = 0.                    ! No TL of surf wind direction (deg)   
C...cloud variables        
           CLDP(J)  = PCV(1,J)              ! cloud top pressure (hPa)
           CLDF(J)  = PCV(2,J)              ! cloud fraction (0-1)
C.. transfer grody parameters to common
           DO 270 JN = 1 , 6
             RGRODY(JN,J) = PGRODY(JN,J)    ! No TL of these yet     
 270       CONTINUE
 280  CONTINUE       !---------- End of profile loop
C
C..surface emissivity for each channel
      DO 260 J = 1 , KNCHPF
        EMIS(J) = PEMIS(J)               ! surface emissivity (0-1)
 260  CONTINUE
C     -----------------------------------------------------------------
C*         3    NO CHECK OF PROFILE PARAMETERS. for TL
C               --------------------------------------
 300  CONTINUE
                  
C
C     -----------------------------------------------------------------
C*         4.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 400  CONTINUE
C
C*         4.1  SET SURFACE PRESSURE PARAMETERS.
C
      CALL PRSLEVTL(SURFP,NLEVS5,FRACPS,KNPF)
C
C*         4.2  SET CLOUD PRESSURE PARAMETERS.
C
      CALL PRSLEVTL(CLDP,NLEVC5,FRACPC,KNPF)
C
C*         4.3  SET MICROWAVE CLOUD PARAMETERS.
C               NOT YET CODED.
C
C     -----------------------------------------------------------------
C*         5.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 500  CONTINUE
      CALL PRFTAUTL(KNPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,
     *                   SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5,
     *                   XPATH,XPATH1,SQTPTH,
     *                   TEMP,WMIX,OZON)
C
C     -----------------------------------------------------------------
C
      RETURN
      END

