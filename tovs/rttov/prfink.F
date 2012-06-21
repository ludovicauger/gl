      SUBROUTINE PRFINK(PAV,PSAV,PSSV,PCV,PEMIS,
     *  KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,KNCHPF,
     *  PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KPROF,KSAT,
     *  SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,PSAV5,
     *  SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)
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
C          *CALL* *PRFINK(PAV,PSAV,PSSV,PCV,PEMIS,
C     *  KNPF,KLENPF,KNAV,KNSAV,KNSSV,KNCV,KNCHPF,
C     *  PANGL,PANGA,PANGS,PANGSA,PGRODY,KSURF,KPROF,KSAT,
C     *  SQWVAP,SQOZON,SQQ,SQQA,SQQO,XXM,XXW,XXO,PSAV5,
C     *  SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)
C
C
C   Output
C   ------                                        
C          PAV(KLENPF,KNAV,KNCHPF)K of atmospheric profile variables
C          PSAV(KNSAV,KNCHPF)     K of surface air variables
C          PSSV(KNSSV,KNCHPF)     K of surface skin variables
C          PCV(KNCV,KNCHPF)       K of cloud variables 
C          PEMIS(KNCHPF)          K of surface emissivities
C   Input
C   -----
C          SQWVAP         K of SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C          SQOZON         K of SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C          SQQ            K of SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C          SQQA           K of SQWVAP*PATH
C          SQQO           K of SQRT(SEC(VIEW PATH AT SURFACE))*SQOOZN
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
C          KPROF(KNCHPF)  Profile number index
C          KSAT           satellite index (see RTTVI)
C          XXM            K of FUNCS OF PROFILE FOR MIXED GAS CALC.
C          XXW            K of FUNCS OF PROFILE FOR WATER VAP CALC.
C          XXO            K of FUNCS OF PROFILE FOR OZONE CALC.
C          PSAV5(KNSAV,KNCHPF) surface air variables
C          SQWVA5         SQRT(TOTAL COLUMN WV ABOVE EACH LEVEL)
C          SQOZO5         SQRT(TOTAL COLUMN OZ ABOVE EACH LEVEL)
C          SQQ5           SQRT(SEC(VIEW PATH AT SURFACE))*SQWVAP
C          SQQA5          SQWVAP*PATH
C          SQQO5          SQRT(SEC(VIEW PATH AT SURFACE))*SQOOZN
C          XXM5           FUNCS OF PROFILE FOR MIXED GAS CALC.
C          XXW5           FUNCS OF PROFILE FOR WATER VAP CALC.
C          XXO5           FUNCS OF PROFILE FOR OZONE CALC.
C
C
C          TAKES INPUTS FROM *COMMON*S * /SURFK/, /PRFVARK/,*
C          * /IRCLDK/, /RTTEMPK/, /PRFVAR/, /SURF/, /IRCLD/ *.
C
C     METHOD.
C     -------
C          SEE REFERENCES.
C
C     EXTERNALS.
C     ----------
C          EXTHUMK:  K OF EXTRAPOLATION OF UPPER LEVEL HUM PROFILE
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
C
C     MODIFICATIONS.
C     --------------
C          12/8/92.  FOR VERSION 2.  MOVE INPUTS TO ARGUMENTS.
C           8/7/97   ADDED OZONE AND EXTENDED WATER VAPOUR AND INPUT
C                    WV NOW IN Q
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "geocon.h"
#include "geopth.h"
#include "surfk.h"
#include "grody.h"
#include "prfvark.h"
#include "ircldk.h"
#include "xxtauk.h"
C
      INTEGER, INTENT(IN) :: KNPF,KNCHPF
      REAL PANGL(KNPF),PANGS(KNPF),PANGA(KNPF),PANGSA(KNPF)
      REAL PEMIS(KNCHPF)
      REAL PAV(NJPLEV,NJPNAV,KNCHPF),PSAV(NJPNSAV,KNCHPF)
      REAL PCV(NJPNCV,KNCHPF),PSSV(NJPNSSV,KNCHPF)
      REAL PSAV5(NJPNSAV,KNCHPF)
      REAL PGRODY(6,KNPF)
      INTEGER KSURF(KNPF),KPROF(KNCHPF)
      DATA ZANGMX/89./,ZPTHMX/1.0E6/
C
C     -----------------------------------------------------------------
C*         4.   SET UP PROFILE VARIABLES FOR TRANSMITTANCE CALC.
C               --- -- ------- --------- --- ------------- ----
 400  CONTINUE
 
      CALL PRFTAUK(KNPF,KPROF,KNCHPF,SQWVAP,SQOZON,SQQ,SQQA,SQQO,
     * XXM,XXW,XXO,SQWVA5,SQOZO5,SQQ5,SQQA5,SQQO5,XXM5,XXW5,XXO5)
C
C     -----------------------------------------------------------------
C*         3.   SET RELATED PROFILE PARAMETERS.
C               --- ------- ------- ----------
 300  CONTINUE
C
C*         3.3  SET MICROWAVE CLOUD PARAMETERS.
C               NOT YET CODED.
C
C*         3.2  SET CLOUD PRESSURE PARAMETERS.
C
      CALL PRSLEVK(CLDP,NLEVC5,FRACPC,KNPF,KPROF,KNCHPF)
C
C*         3.1  SET SURFACE PRESSURE PARAMETERS.
C
      CALL PRSLEVK(SURFP,NLEVS5,FRACPS,KNPF,KPROF,KNCHPF)
C     -----------------------------------------------------------------
C*         2.   UNPACK PROFILE VECTOR.
C               ------ ------- ------
 200  CONTINUE
      PSAV(:,:)=0. 
      DO 280 J=1,KNCHPF
           IP = KPROF(J)
C...temperature profile.......
           DO 210 JL=1,KLENPF
                PAV(JL,1,J)=TEMP(JL,J)         ! temp in degK
 210       CONTINUE
C....water vapour profile......
           DO 220 JL=1,KLENPF
                PAV(JL,2,J)=WMIX(JL,J)*1000. ! water in g/kg --> kg/kg  
 220       CONTINUE
C.....ozone profile......
           DO 230 JL=1,KLENPF
                PAV(JL,3,J)=OZON(JL,J)*RCNV  !ozone in ppmv --> kg/kg
 230       CONTINUE
C...cloud liquid water  
           DO 240 JL=1,KLENPF              ! Cloud liquid water (kg/kg)
              PAV(JL,4,J) = CLDW(JL,J) 
 240       CONTINUE
C
          PSAV(1,J) = TA(J)                ! 2m temp
          PSAV(2,J) = 0.                   !NOT CURRENTLY USED
          PSSV(1,J) = TS(J)                ! skin temp
          PSAV(3,J) = SURFP(J)             ! surface pressure hPa
          IF ( SURFW5(IP) > 0. ) THEN
            PSAV(4,J) = PSAV(4,J)+SURFW(J)*PSAV5(4,IP)/SURFW5(IP) ! u vec wind 
            PSAV(5,J) = PSAV(5,J)+SURFW(J)*PSAV5(5,IP)/SURFW5(IP) ! v vec wind
          ENDIF
C          
C...cloud variables        
          PCV(1,J) = CLDP(J)       ! cloud top pressure (hPa)
          PCV(2,J) = CLDF(J)       ! cloud fraction (0-1)
 280  CONTINUE       !---------- End of profile loop
C
C..surface emissivity for each channel
      DO 260 J = 1 , KNCHPF
        PEMIS(J) = EMIS(J)          ! surface emissivity (0-1)
 260  CONTINUE
C.. zero grody parameters to common
            PGRODY(:,:) = 0.          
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



