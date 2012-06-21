      SUBROUTINE RTTVI(KERR,KIDSAT,KNSAT,KTYPE,KINST,KPPF)
C
C**** *RTTVI* - INITIALISATION ROUTINE FOR RTTOV.
C
C     PURPOSE.
C     --------
C          INITIALISATION FOR TOVS RT ROUTINE, RTTOV.
C          TO BE CALLED BEFORE FIRST CALL TO RTTOV.
C
C**   INTERFACE.
C     ----------
C          *CALL* *RTTVI(KERR,KIDSAT,KNSAT,KTYPE,KINST,KPPF)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *KIDSAT* - INPUT ARRAY OF SATELLITE IDs TO BE PROCESSED
C                          TIROS-N=5, NOAA-6=6, NOAA-7=7, ETC
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED
C                          (Max of 3 for TOVS, 2 for DMSP, 2 for METEOSAT
C                           4 for GOES and 1 for GMS)
C               *KTYPE* -  SATELLITE TYPE NOAA=1, DMSP=2 METEOSAT=3, GOES=4
C               *KINST* -  SATELLITE INSTRUMENT 1=SOUNDER 2=IMAGER
C               *KPPF * -  MAX NO. PROFILES PROCESSED IN PARALLEL
C              
C          PUTS OUTPUT IN *COMMON*S * /PRFCON/, /EMISIR/,  *
C
C     METHOD.
C     -------
C          SEE REFERNCES.
C
C     EXTERNALS.
C     ----------
C          TOVCF  -  INITIALISES TOVS DATA.
C          EUMCF  -  INITIALISES METEOSAT DATA.
C          GOESCF  -  INITIALISES GOES DATA.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        10/01/91.
C
C     MODIFICATIONS.
C     --------------
C          13/8/92.  FOR VERSION 2. INPUT SAT IDS REQUIRED AND
C                    STORE ONLY DATA FOR THESE.
C          11/7/96  MODIFIED TO INCLUDE METEOSAT & GOES
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "cparam.h"
#include "prfcon.h"
#include "emisir.h"
#include "geocon.h"
C
      REAL ZPRES(40)
      INTEGER KIDSAT(*)
      DATA ZPRES/.1,.2,.5,1.,1.5,2.,3.,4.,5.,7.,
     *           10.,15.,20.,25.,30.,50.,60.,70.,85.,100.,
     *           115.,135.,150.,200.,250.,300.,350.,400.,430.,475.,
     *           500.,570.,620.,670.,700.,780.,850.,920.,950.,1000./
C          INDICES DEFINING REGION OF WATER VAPOUR EXTRAPOLATION
      DATA INLVW1/18/,INLVW2/25/,ILEVW/20/
      DATA ZWMIN/0.003/              ! STRATOSPHERIC MIXING RATIO IN G/KG
      DATA IPLEV/40/,INDMAX/12/
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE CONSTANTS.
C               --- -- ------- ---------
 100  CONTINUE
      KERR=0
      KPPF=JPPF
      CALL SUCOMTOVS
C
C*         1.1  SET UP PRESSURE LEVEL CONSTANTS
C
      IF (IPLEV.NE.JPLEV) THEN
           KERR=1
           RETURN
      ENDIF
      DO 112 J=1,IPLEV
           XPRES(J)=ZPRES(J)
           XPRES2(J)=XPRES(J)*XPRES(J)
 112  CONTINUE
      DPRES(1)=XPRES(1)
      DO 114 J=2,IPLEV
           DPRES(J)=XPRES(J)-XPRES(J-1)
 114  CONTINUE
C
C*         1.2  SET UP UPPER LEVEL HUMIDITY CONSTANTS
C
      NLEVW1=INLVW1       ! LEVELS BOUNDING REGION OF ..
      NLEVW2=INLVW2       ! EXTRAPOLATION AROUND TROPOPAUSE
C          CONSTANTS DEFINING P**3 FALL OFF AROUND TROPOPAUSE
      DO 130 J=NLEVW1,NLEVW2
           WPRES3(J)=(XPRES(J)/XPRES(NLEVW2+1))**3
 130  CONTINUE
      WMIN=ZWMIN               ! MIN STRATOSPHERIC VALUE
      NLEVW=ILEVW              ! TOP LEVEL FOR WV TRANSMITTANCE CALC
C
C     -----------------------------------------------------------------
C*         2.   SET UP DATA FOR NEW SATELLITE.
C               --- -- ---- --- --- ---------
 200  CONTINUE
C 
      IF (KNSAT.GT.JPNSAT) THEN
           KERR=11
           RETURN
      ENDIF
C
C*    2.2  SET UP SATELLITE-SPECIFIC DATA FOR TOVS/METEOSAT/GOES
C
      IF(KTYPE.EQ.1.AND.KINST.EQ.1)CALL TOVCF(KERR,KIDSAT,KNSAT) !TOVS
      IF(KTYPE.EQ.3.AND.KINST.EQ.2)CALL EUMCF(KERR,KIDSAT,KNSAT) ! IR/WV
      IF(KTYPE.EQ.4.AND.KINST.EQ.1)CALL GOESCF(KERR,KIDSAT,KNSAT) !GOES IR
C
C     -----------------------------------------------------------------
C
      RETURN
      END


