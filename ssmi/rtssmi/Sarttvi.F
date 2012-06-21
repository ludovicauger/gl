      SUBROUTINE SARTTVI(KIO,KERR,KIDSAT,KNSAT)
C
C**** *ARTTVI* - INITIALISATION ROUTINE 
C
C     PURPOSE.
C     --------
C          INITIALISATION FOR RT ROUTINE
C          TO BE CALLED BEFORE FIRST CALL STO RTSSMI
C
C**   INTERFACE.
C     ----------
C          *CALL* *ARTTVI(KERR,KIDSAT,KNSAT)*
C               *KERR*  -  ERROR FLAG, RETURNS *KERR.NE.*0 IF ERROR.
C               *KIDSAT* - INPUT ARRAY OF SATELLITES TO BE PROCESSED
C                          TIROS-N=5, NOAA-6=6, NOAA-7=7, ETC
C               *KNSAT* -  NUMBER OF SATELLITES TO BE PROCESSED
C          PUTS OUTPUT IN *COMMON*S * /PRFCON/, /EMISIR/, /GEOCON/ *
C
C     METHOD.
C     -------
C          SEE REFERNCES.
C
C     EXTERNALS.
C     ----------
C          TOVCF  -  INITIALISES SATELLITE-SPECIFIC DATA FOR TOVS.
C          ATOVCF  -  INITIALISES SATELLITE-SPECIFIC DATA FOR ATOVS.
C          SSMICF  -  INITIALISES SATELLITE-SPECIFIC DATA FOR SSM/I.
C
C     REFERENCE.
C     ----------
C          ECMWF TECH MEM 176.
C
C     AUTHOR.
C     -------
C          J.R.EYRE       *ECMWF*        10/01/91.
C          L.PHALIPPOU    *ECMWF*        27/03/95
C
C     MODIFICATIONS.
C     --------------
C          13/8/92.  FOR VERSION 2. INPUT SAT IDS REQUIRED AND
C                    STORE ONLY DATA FOR THESE.
C          06/7/93.  FOR RTATOV.
C          11/1/95.  CHANGE NAME TO ARTTVI.
C          27/03/95  CHANGES FOR SSM/I (L.P)
C
      USE YOMCHAN
      IMPLICIT LOGICAL(L),CHARACTER*8(C)
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "Scparam.h"
#include "Sprfcon.h"
#include "Semisir.h"
#include "Sgeocon.h"
#include "Sssmifrq.h"
C
      INTEGER KIO
      REAL ZPRES(40)
      REAL ZHTSAT1(12),ZHTSAT2(12)
      INTEGER KIDSAT(*)
C          PRESSURE LEVELS FOR TRANSMITTANCE CALCULATION.
      DATA ZPRES/.1,.2,.5,1.,1.5,2.,3.,4.,5.,7.,
     *           10.,15.,20.,25.,30.,50.,60.,70.,85.,100.,
     *           115.,135.,150.,200.,250.,300.,350.,400.,430.,475.,
     *           500.,570.,620.,670.,700.,780.,850.,920.,950.,1000./
      DATA ZHTSAT1/12*870./    ! for SSM/I
      DATA ZHTSAT2/12*350./    ! for TMI
C          INDICES DEFINING REGION OF WATER VAPOUR EXTRAPOLATION
      DATA ILEVW/20/
      DATA REARTH/6371.03/               ! RADIUS OF EARTH
      DATA IPLEV/40/,INDMAX/15/
C
C     -----------------------------------------------------------------
C*         1.   SET UP PROFILE CONSTANTS.
C               --- -- ------- ---------
 100  CONTINUE
      KERR=0
C
C*         1.1  SET UP PRESSURE LEVEL CONSTANTS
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
C*         1.2  SET UP IR EMISSIVITIES
C
      IF (KNSAT.GT.JPNSAT) THEN
           KERR=11
           RETURN
      ENDIF
      DO 126 JSAT=1,KNSAT
           DO 124 J1=1,JPST
                DO 122 J2=1,NCHAN
                     EMSIR0(J2,J1,JSAT)=1.  ! TEMPORARY
C                                           ! FOR ALL SURF TYPES AND CHANS
 122            CONTINUE
 124       CONTINUE
 126  CONTINUE
C
C *        1.3  SET UP CONSTANTS FOR TRANSMITTANCE CALC.
C
      NLEVW=ILEVW         ! TOP LEVEL FOR WV TRANSMITTANCE CALC
C
C     -----------------------------------------------------------------
C*         2.   SET UP DATA FOR NEW SATELLITE.
C               --- -- ---- --- --- ---------
 200  CONTINUE
C
C*         2.1  SET UP SATELLITE GEOMETRY CONSTANTS
C
C               (SAT INDEX: TIROS-N=1, NOAA-6=2, ETC)
      DO 210 JSAT=1,KNSAT
           IF (JPISET.EQ.0) THEN
                ISAT=KIDSAT(JSAT)-4           ! FOR TOVS: SAT NO = 5-14
           ELSE IF (JPISET.EQ.1) THEN
                ISAT=KIDSAT(JSAT)-14          ! FOR ATOVS: SAT NO = 15+
           ELSE IF (JPISET.EQ.2) THEN
                ISAT=KIDSAT(JSAT)             ! SSM/I: SAT NO 
           ELSE
                KERR=20
                RETURN
           ENDIF
           IF (ISAT.GT.INDMAX) THEN
                KERR=21
                RETURN
           ENDIF
           IF (NCHAN.EQ.7) HTSAT(JSAT)=ZHTSAT1(ISAT) ! SATELLITE HEIGHT (SSM/I)
           IF (NCHAN.EQ.9) HTSAT(JSAT)=ZHTSAT2(ISAT) ! SATELLITE HEIGHT (TMI)
           RATOE(JSAT)=(REARTH+HTSAT(JSAT))/REARTH
 210  CONTINUE
C
C*         2.2  SET UP SATELLITE-SPECIFIC DATA
C
      IF (JPISET.EQ.0) THEN
c           CALL STOVCF(KERR,KIDSAT,KNSAT)     ! TOVS
      ELSEIF (JPISET.EQ.1) THEN
c           CALL SATOVCF(KERR,KIDSAT,KNSAT)    ! ATOVS
      ELSEIF (JPISET.EQ.2) THEN
           CALL SSSMICF(KIO,KERR,KIDSAT,KNSAT)    ! SSM/I
           IF (KERR.NE.0) THEN
             WRITE(6,*) '***ARTTVI : ERROR IN ARTTVI ', KERR
             STOP
           ENDIF
      ELSE
           KERR=22
           RETURN
      ENDIF
C
C     -----------------------------------------------------------------
C
      RETURN
      END

