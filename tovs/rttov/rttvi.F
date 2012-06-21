      SUBROUTINE RTTVI(KERR,KPPF,KPNSAT,KPLEV,KPCH,KPCHUS,
     &           KPNAV,KPNSAV,KPNSSV,KPNCV,
     &           NSERIES,NSATID,NSUBTYPE,
     &           KSERIES,KSATID,KSUBTYPE,JPTSERIES_USED,
     &           JPTSATID_USED,JPTSUBTYPE_USED,
     &           PRESLEV,OTMIN,OTMAX,OQMIN,OQMAX,OOZMIN,OOZMAX,
     &           IVCH)

C     ROUTINE
C     -------
C     RTTVI

C     PURPOSE.
C     --------
C          INITIALISATION FOR TOVS RT ROUTINE, RTTOV.
C          TO BE CALLED BEFORE FIRST CALL TO RTTOV.
C          ALLOWS IFS ARRAYS TO BE ALLOCATED CORRECT SIZE.
C

C     INTERFACE.
C     ----------
C     CALL RTTVI(KERR,KPPF,KPNSAT,KPLEV,KPCH,KPCHUS,
C    &           KPNAV,KPNSAV,KPNSSV,KPNCV,
C    &           NSERIES,NSATID,NSUBTYPE,
C    &           KSERIES,KATID,KSUBTYPE,JPTSERIES_USED,
C    &           JPTSATID_USED,JPTSUBTYPE_USED)
C    &           PRESLEV,OTMIN,OTMAX,OQMIN,OQMAX,OOZMIN,OOZMAX,IVCH)
C

C     INPUT
C     -----

C     NSERIES                                  - NUMBER OF SATELLITE SERIES REQUESTED
C     NSATID(JPTSERIES_USED)                   - NUMBER OF SATELLITE ID'S FOR EACH SERIES
C     NSUBTYPE(JPTSERIES_USED)                 - NUMBER OF SUBTYPES FOR EACH SERIES
C     KSERIES(JPTSERIES_USED)                  - LIST OF REQUESTED SERIES
C     KSATID(JPTSERIES_USED,JPTSATID_USED)     - LIST OF REQUESTED SATID'S FOR EACH SERIES
C     KSUBTYPE(JPTSERIES_USED,JPTSUBTYPE_USED) - LIST OF REQUIRED SUBTYPES FOR EACH SERIES
C     JPTSERIES_USED    - MAXIMUM NUMBER OF SERIES
C     JPTSATID_USED     - MAXIMUM NUMBER OF SATELLITES PER SERIES
C     JPTSUBTYPE_USED   - MAXIMUM NUMBER OF SUBTYPES FOR EACH SERIES

C     OUTPUT
C     ------
C     KERR    - ERROR FLAG, RETURNS KERR /= 0 IF ERROR
C     KPPF   - MAX NO. PROFILES PROCESSED IN PARALLEL
C     KPNSAT - MAX NO. OF SATELLITES
C     KPLEV  - NO OF RT LEVELS
C     KPCH   - MAX NO. OF CHANNELS  
C     KPCHUS - MAX NO. OF CHANNELS USED 
C     KPNAV  = MAX NO OF PROFILE VARIABLES 
C     KPNSAV  = MAX NO OF SURFACE VARIABLES 
C     KPNSSV  = MAX NO OF SKIN VARIABLES 
C     KPNCV  = MAX NO OF CLOUD VARIABLES 
C     PRESLEV = 43 PRESSURE LEVELS FOR RTTOV
C     OTMIN   = MIN TEMP ARRAY
C     OTMAX   = MAX TEMP ARRAY
C     OQMIN   = MIN Q ARRAY
C     OQMAX   = MAX Q ARRAY
C     OOZMIN  = MIN OZONE ARRAY
C     OOZMAX  = MAX OZONE ARRAY
C     IVCH    = ARRAY PER SATELLITE OF VALID CHANNEL NUMBERS
C
C     PUTS OUTPUT IN COMMONS  /PRFCON/, /EMISIR/,

C     METHOD.
C     -------
C     SEE REFERNCES.

C     EXTERNALS.
C     ----------
C     TOVCF   -  INITIALISES TOVS DATA.
C     SSMCF   -  INITIALISES SSM/I DATA.
C     EUMCF   -  INITIALISES METEOSAT DATA.
C     GOESCF  -  INITIALISES GOES DATA.

C     REFERENCE.
C     ----------
C     ECMWF TECH MEM 176.

C     AUTHOR.
C     -------
C     J.R.EYRE       *ECMWF*        10/01/91.

C     MODIFICATIONS.
C     --------------
C     13/8/92.  FOR VERSION 2. INPUT SAT IDS REQUIRED AND
C               STORE ONLY DATA FOR THESE.
C     11/7/96   MODIFIED TO INCLUDE METEOSAT & GOES
C     9/12/96   WATER VAPOUR TRANSMITTANCE EXTENDED TO LEVEL 1
C     6/12/97   Rose Munro - Modified for multiple satellite series,
C     6/12/97   Rose Munro - Modified for multiple satellite series,
C                            id's and subtypes
C     18/3/98   Roger Saunders - Modified to generalise no. of levels
C     18/8/98   Roger Saunders - ADDED KEY ARRAY SIZES TO OUTPUT
C     06/4/99   Roger Saunders - Added ssm/i
C
      IMPLICIT LOGICAL(L),CHARACTER*8(C)

C     Dummy Variables
C     ---------------

      INTEGER :: KERR, KPPF
      INTEGER :: JPTSERIES_USED,JPTSATID_USED,JPTSUBTYPE_USED
      INTEGER :: NSATID(JPTSERIES_USED),NSUBTYPE(JPTSERIES_USED)
      INTEGER :: KSERIES(JPTSERIES_USED)
      INTEGER :: KSATID(JPTSERIES_USED,JPTSATID_USED)
      INTEGER :: KSUBTYPE(JPTSERIES_USED,JPTSUBTYPE_USED)

C     Local Variables
C     ---------------

      INTEGER :: ISERIES,ISATID,ISUBTYPE,NO_ID
      INTEGER :: REF_IND
C
C     COMMON BLOCKS
C     -------------
C     SEE COMMON DECK.

#include "cparam.h"
#include "prfcon.h"
#include "prflim.h"
#include "geocon.h"
#include "prfref.h"

      INTEGER :: IVCH(JPCH,JPNSAT)
      REAL PRESLEV(JPLEV),OTMIN(JPLEV),OTMAX(JPLEV),OQMIN(JPLEV)
      REAL OQMAX(JPLEV),OOZMIN(JPLEV),OOZMAX(JPLEV)
      DATA ILEVW/1/  
      DATA ZWMIN/0.002/        ! MIN STRATOSPHERIC MIXING RATIO IN G/KG
      DATA ZOZMIN/0.001/       ! MIN OZONE MIXING RATIO IN PPMV
      DATA INDMAX/12/
      
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE CONSTANTS.
C               --- -- ------- ---------
 100  CONTINUE
C
      IVCH(:,:) = 0 
      KERR = 0
      KPPF   = JPPF
      KPNSAT = JPNSAT
      KPLEV = JPLEV
      KPCH = JPCH
      KPCHUS = JPCHUS
      KPNAV = JPNAV
      KPNSAV = JPNSAV
      KPNSSV = JPNSSV
      KPNCV = JPNCV
C      
      IPLEV = JPLEV
      CALL SUCOMTOVS
C      
C*         1.   SET UP DATA FOR ALL SATELLITES.
C               --- -- ---- --- --- ----------
 200  CONTINUE
C
C     1.1 Set up Sat ids FOR TOVS/METEOSAT/GOES
C
      NO_ID = 0
      DO ISERIES = 1, NSERIES
        IF (KSERIES(ISERIES) == 1) THEN
          NO_ID = NO_ID + NSATID(ISERIES)
        ELSE
          NO_ID = NO_ID + NSATID(ISERIES) * NSUBTYPE(ISERIES)
        END IF
      END DO

      IF (NO_ID > JPNSAT) THEN
        KERR=11
        RETURN
      END IF
C
C*    1.2  SET UP SATELLITE-SPECIFIC DATA FOR TOVS/METEOSAT/GOES
C

      MSAT = 0
      REF_IND = 0
      DO ISERIES = 1, NSERIES

        DO ISUBTYPE = 1, NSUBTYPE(ISERIES)

          SELECT CASE(KSERIES(ISERIES))
          CASE(1)
            IF (ISUBTYPE == 1) 
     &      CALL TOVCF(KERR,MSAT,
     &      KSATID(ISERIES,1:NSATID(ISERIES)),NSATID(ISERIES),IVCH) ! TOVS
            REF_IND = MSAT
          CASE(2)
!######################################################################
            MSAT = MSAT + NSATID(ISERIES) ! remove this line and uncomment 
!            next 2 when IFS for DMSP sorted out (Roger Saunders)
!#######################################################################
!            CALL SSMCF(KERR,MSAT,
!     &      KSATID(ISERIES,1:NSATID(ISERIES)),NSATID(ISERIES),IVCH) ! SSM/I
!           IF (REF_IND == 0) REF_IND = MSAT
          CASE(3)
            CALL EUMCF(KERR,MSAT,
     &      KSATID(ISERIES,1:NSATID(ISERIES)),NSATID(ISERIES),IVCH)  ! METO
            IF (REF_IND == 0) REF_IND = MSAT
          CASE(4)
            CALL GOESCF(KERR,MSAT,
     &      KSATID(ISERIES,1:NSATID(ISERIES)),NSATID(ISERIES),IVCH)  ! GOES
            IF (REF_IND == 0) REF_IND = MSAT
          END SELECT

        END DO
      END DO
C
C     -----------------------------------------------------------------
CC
C*         2.1  SET UP PRESSURE LEVEL CONSTANTS AND LIMITS AND OUTPUT
C               ARRAY FOR IFS
C
      IF (REF_IND == 0) THEN
        IF (( NSERIES == 1 ) .AND. ( KSERIES(1) == 2 )) THEN
          RETURN
        ELSE              
          CALL ABOR1('TOVSCODE - RTTVI: REFERENCE PROFILES INDEX ZERO')
        ENDIF
      ENDIF

      DO 112 J=1,IPLEV
           XPRES(J)=PREF(J,REF_IND)
           XPRES2(J)=XPRES(J)*XPRES(J)
           PRESLEV(J) = PREF(J,REF_IND)*100.
           OTMIN(J) = TMIN(J,REF_IND)
           OTMAX(J) = TMAX(J,REF_IND)
           OQMIN(J) = QMIN(J,REF_IND)
           OQMAX(J) = QMAX(J,REF_IND)
           OOZMIN(J) = OZMIN(J,REF_IND)
           OOZMAX(J) = OZMAX(J,REF_IND)
 112  CONTINUE
      DPRES(1)=XPRES(1)
      DO 114 J=2,IPLEV
           DPRES(J)=XPRES(J)-XPRES(J-1)
 114  CONTINUE
C
C*         2.2  SET UP UPPER LEVEL HUMIDITY/OZONE CONSTANTS
C
      WMIN=ZWMIN               ! MIN STRATOSPHERIC VALUE
      OZMIN1=ZOZMIN            ! MIN OZONE MIXING RATIO
      NLEVW=ILEVW              ! TOP LEVEL FOR WV TRANSMITTANCE CALC
C
C*         2.3 CONVERT PROFILE LIMITS 
C
      DO 125 ISAT = 1 , MSAT
      DO 115 JL = 1 , JPLEV
        QMAX(JL,ISAT) = QMAX(JL,ISAT)*1000.          ! convert to g/kg
        QMIN(JL,ISAT) = QMIN(JL,ISAT)*1000.          ! convert to g/kg
        OZMAX(JL,ISAT) = OZMAX(JL,ISAT)*RCNV         ! convert to ppmv
        OZMIN(JL,ISAT) = OZMIN(JL,ISAT)*RCNV         ! convert to ppmv
 115  CONTINUE
 125  CONTINUE
C        
C     -----------------------------------------------------------------
C
      RETURN
      END SUBROUTINE RTTVI
