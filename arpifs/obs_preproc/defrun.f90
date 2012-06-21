      SUBROUTINE DEFRUN

!**** SUBROUTINE DEFRUN - DEFINE RUN CONTROL PARAMETERS

!        D. VASILJEVIC   ECMWF     27/02/90

!     PURPOSE
!     -------
!        DEFINE ANALYSIS RUN CONTROL PARAMETERS

!**   INTERFACE
!     ---------
!        DEFRUN IS CALLED FROM SUBROUTINE SUOBS

!     METHOD
!     ------
!        DEFAULT VALUES ARE ASSIGNED TO THE RUN CONTROL PARAMETERS.
!     THE NAMELIST NAMANA IS THEN READ, PERMITTING THE USER TO OVERRIDE
!     THE DEFAULTS. THE NAMELIST VALUES ARE THEN CHECKED FOR
!     CONSISTENCY.

!     EXTERNALS
!     ---------
!
!     MODIFICATIONS
!     -------------
!     97-10-30 Per Unden - add variational quality control for TEMP T
!     98-05-11 Elias Holm - add variational quality control for ozone thickness
!     98-05-15 Erik Andersson - Changed BgQC limits, in namelist.

!     ------------------------------------------------------------------

      USE PARDIMO  , ONLY : JPNOTP   ,JPXSOBT  ,JPXVAR   ,JPXAREA
      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NOBFNUM
      USE YOMCT0   , ONLY : NCONF    ,LCANARI  ,LSCREEN
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMANA   , ONLY : ALATNB   ,ALATSB   ,ALONWB   ,ALONEB   ,
     &            ALEVINF  ,ALEVSUP
      USE YOMANCS  , ONLY : RMDI     ,RSQRT2PI
      USE YOMOBS   , ONLY : LOBAPR   ,LSPLOB   ,LOBCLN   ,LSLREJ   ,
     &            LSLRW10  ,LSLRT2   ,LSLRRH2  ,LHDREJ   ,LHDRW10  ,
     &            LHDRT2   ,LHDRRH2  ,LSCASUR  ,LPRTGOM  ,NOCTRQ   ,
     &            NTIMSL   ,NUMTIM   ,NOBSHOR  ,NSUSDO   ,RDINLAT  ,
     &            RDISLAT  ,RDIWLON  ,RDIELON  ,LOBSSU   ,LMFSCRE  ,
     &            LMFSCREEN,LCAPACH
      USE QACOBS   , ONLY : OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON
      USE YOMCMA   , ONLY : NMXVAR   ,NDEPLISL ,NDEPLIST ,NODEPT
      USE YOMCOSJO , ONLY : NOTAREA  ,NOTVAR   ,NOTSOBT  ,NITERQC  ,
     &            NODRQC1  ,NODRQC2  ,NQCPRTF  ,RAQC     ,RLQC     ,
     &            RQCPRTL  ,RTCEFT   ,RTCPART  ,LVARQCG  ,LVARQC   ,
     &            LQSCATT  ,LTC      ,NTCOBS   ,NTCOBS_L ,NTCLOC   ,
     &            LRSVCZ   ,RRSZPART ,RBGQC    ,
     &            LAUSC    ,RAUSCPART,RAUSCEFD ,
     &            NAUSCOBS ,NAUSCOBS_L,NAUSCLOC,NAUSCMAX ,
     &            LATSC    ,RATSCPART,RATSCEFD ,
     &            NATSCOBS ,NATSCOBS_L,NATSCLOC,NATSCMAX
      USE YOMSCC   , ONLY : LSCDPR   ,LSCRE4D  ,LSIGL    ,RMIND_TOV,
     &            RFIND_TOV,RMIND_SSMI,RFIND_SSMI,RMIND_SATOB,
     &            RFIND_SATOB,LSUMUPTOVS
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &                      NTEMP    ,NPILOT   ,NSATEM   ,NSCATT   ,
     &                      NPAOB    ,NRARAD

      IMPLICIT LOGICAL(L)

#include "namana.h"
#include "namobs.h"
#include "nacobs.h"
#include "namjo.h"
#include "namscc.h"
!     VARQC Statement Functions to obtain A-Parameter from
!     dimension-less rejection limit (ZREJLIM from namelist), AND L.
!     RAW_VARQC is for wind data, RA_VARQC for all else.
      REAL RA_VARQC,RAW_VARQC,ZREJLIM,ZL
      RA_VARQC(ZREJLIM,ZL)=1./((RSQRT2PI/(2.*ZL))/3.
     &                        *EXP(ZREJLIM*ZREJLIM/2.)+1.)
      RAW_VARQC(ZREJLIM,ZL)=1.-SQRT(1.-1./((RSQRT2PI/(2.*ZL))**2./3.
     &                             *EXP(ZREJLIM*ZREJLIM/2.)+1.))


!*       1.       DEFINE DEFAULT VALUES
!                 ---------------------

!          1.1   DEFINE AREA WITHIN WHICH OBS. ARE USED IN THE FRENCH O.I.

      OBNLAT= 90.
      OBSLAT=-90.
      OBWLON=-180.
      OBELON= 180.

!*         1.2   ARE DIAGNOSTICS REQUESTED? IF SO, FOR WHAT AREA?

      LOBAPR=.FALSE.
      LOBSSU=.FALSE.
      RDINLAT=999.
      RDISLAT=999.
      RDIWLON=999.
      RDIELON=999.
      NOCTRQ=999

!*         1.3   DEFINE ANALYSIS AREA

      ALATNB=  90.
      ALATSB= -90.
      ALONWB=-180.
      ALONEB= 180.

!*         1.4   DEFINE DEPARTURES/UPDATES TO BE SAVED

      DO JDEP = 0,NDEPLISL
        NDEPLIST(JDEP) = 0
      ENDDO

      IF(NCONF.EQ.151)     THEN
        NDEPLIST(0)=1
      ENDIF

!     NDEPNO = 0
!     NSUSDO   SETUP OF THE OBSERVATION ERROR STD DEVIATION
      NSUSDO = 0
!     LOBCLN   CLEAN THE NON WANTED WAGONS OF THE OBS ARRAY
      LOBCLN =.FALSE.
!     LCAPACH  USE APACHE in UPPERAIR for TEMP and PILOT
      LCAPACH=.NOT. LECMWF

!*         1.5   OBSERVATION INTERPOLATION TECHNIQUE

      NOBSHOR = 203

!*         1.6   SEA/LAND REJECTION SWITCH

      LSLREJ = .TRUE.
      LSLRW10= .TRUE.
      LSLRT2 = .TRUE.
      LSLRRH2= .FALSE.
      LHDREJ = .TRUE.
      LHDRW10= .TRUE.
      LHDRT2 = .TRUE.
      LHDRRH2= .TRUE.


!*          1.7.1 USE FOR SCAT THE SAME OBS OPERATOR AS FOR SYNOP WINDS
      LSCASUR = .TRUE.

!*          1.7.2 USE OF QUADRATIC COST FUNCTION FOR SCATT
      LQSCATT = .FALSE.

!*          1.7.3 DIAGNOSTIC PRINT OF GOM ARRAYS
      LPRTGOM = .TRUE.

!*         1.8  LVARQCG : VAR-QC GLOBAL SWITCH, AND
!*              LVARQC  : SWITCH, BY VARIABLE AND OBS. TYPES
!*              RAQC    : GROSS ERR PROB. BY VARIABLE AND OBS. TYPES
!*              RLQC    : RANGE OF POSSIBLE VALUES, IN STD DEVIATIONS
!*              RBGQC :  Background check limits. Flag 1,2,3
      LVARQCG=LECMWF
      LVARQC(:,:) = .FALSE.
      RAQC  (:,:) = RMDI
      RLQC  (:,:) = RMDI
      RBGQC (:,:,:) = RMDI

!* Default limits for the Background check.
      DO JOTP=1,JPNOTP
        RBGQC ( 1,JOTP,1:3) = (/8.0,18.0,20.0/)
        RBGQC ( 2,JOTP,1:3) = (/8.0,18.0,20.0/)
        RBGQC (20,JOTP,1:3) = (/8.0,18.0,20.0/)
        RBGQC ( 7,JOTP,1:3) = (/6.5,13.0,15.6/)
        RBGQC ( 8,JOTP,1:3) = (/12.25,25.0,36.0/)
        RBGQC (16,JOTP,1:3) = (/12.25,25.0,36.0/)
        RBGQC (10,JOTP,1:3) = (/9.0,16.0,25.0/)
        RBGQC (19,JOTP,1:3) = (/9.0,16.0,25.0/)
        RBGQC ( 9,JOTP,1:3) = (/2.25,5.06,7.56/)
        RBGQC (23,JOTP,1:3) = (/9.0,16.0,25.0/)
        RBGQC (24,JOTP,1:3) = (/9.0,16.0,25.0/)
      ENDDO

!*          1.8.1 SYNOP
!* U-component
      LVARQC( 1,1) = .TRUE.
      RAQC  ( 1,1) = 0.00001
      RLQC  ( 1,1) = 5.0
      RBGQC ( 1,1,1:3) = (/8.0,18.0,20.0/)

!* V-component
      LVARQC( 2,1) = .TRUE.
      RAQC  ( 2,1) = 0.00001
      RLQC  ( 2,1) = 5.0
      RBGQC ( 2,1,1:3) = (/8.0,18.0,20.0/)

!* Temperature
      RBGQC ( 7,1,1:3) = (/6.5,13.0,15.6/)

!* Height
      LVARQC( 8,1) = .TRUE.
      RAQC  ( 8,1) = 0.01
      RLQC  ( 8,1) = 5.0
      RBGQC ( 8,1,1:3) = (/12.25,25.0,36.0/)

!* Relative Humidity
      LVARQC(10,1) = .TRUE.
      RAQC  (10,1) = 0.01
      RLQC  (10,1) = 5.0
      RBGQC (10,1,1:3) = (/9.0,16.0,25.0/)

!* Surface Pressure
      LVARQC(16,1) = .TRUE.
      RAQC  (16,1) = 0.01
      RLQC  (16,1) = 5.0
      RBGQC (16,1,1:3) = (/12.25,25.0,36.0/)

!*          1.8.2 AIREP
!* U-component
      LVARQC( 1,2) = .TRUE.
      RAQC  ( 1,2) = 0.00006
      RLQC  ( 1,2) = 5.0
      RBGQC ( 1,2,1:3) = (/8.0,18.0,20.0/)*0.5

!* V-component
      LVARQC( 2,2) = .TRUE.
      RAQC  ( 2,2) = 0.00006
      RLQC  ( 2,2) = 5.0
      RBGQC ( 2,2,1:3) = (/8.0,18.0,20.0/)*0.5

!* Temperature
      LVARQC( 7,2) = .TRUE.
      RAQC  ( 7,2) = 0.02
      RLQC  ( 7,2) = 5.0
      RBGQC ( 7,2,1:3) = (/6.5,13.0,15.6/)*1.6/1.3

!*          1.8.3 SATOB
!* U-component
      LVARQC( 1,3) = .TRUE.
      RAQC  ( 1,3) = 0.05
      RLQC  ( 1,3) = 2.00
      RBGQC ( 1,3,1:3) = (/8.0,18.0,20.0/)*0.1

!* V-component
      LVARQC( 2,3) = .TRUE.
      RAQC  ( 2,3) = 0.05
      RLQC  ( 2,3) = 2.00
      RBGQC ( 2,3,1:3) = (/8.0,18.0,20.0/)*0.1

!*          1.8.4 DRIBU
!* U-component
      LVARQC( 1,4) = .TRUE.
      RAQC  ( 1,4) = 0.005
      RLQC  ( 1,4) = 5.0
      RBGQC ( 1,4,1:3) = (/8.0,18.0,20.0/)*0.50

!* V-component
      LVARQC( 2,4) = .TRUE.
      RAQC  ( 2,4) = 0.005
      RLQC  ( 2,4) = 5.0
      RBGQC ( 2,4,1:3) = (/8.0,18.0,20.0/)*0.50

!* Temperature
      RBGQC ( 7,4,1:3) = (/6.5,13.0,15.6/)

!* Height
      LVARQC( 8,4) = .TRUE.
      RAQC  ( 8,4) = 0.1
      RLQC  ( 8,4) = 5.0
      RBGQC ( 8,4,1:3) = (/12.25,25.0,36.0/)*0.9

!* Surface Pressure
      LVARQC(16,4) = .TRUE.
      RAQC  (16,4) = 0.1
      RLQC  (16,4) = 5.0
      RBGQC (16,4,1:3) = (/12.25,25.0,36.0/)*0.9

!*          1.8.5 TEMP
!* U-component
      LVARQC( 1,5) = .TRUE.
      RAQC  ( 1,5) = 0.001
      RLQC  ( 1,5) = 5.0
      RBGQC ( 1,5,1:3) = (/8.0,18.0,20.0/)

!* V-component
      LVARQC( 2,5) = .TRUE.
      RAQC  ( 2,5) = 0.001
      RLQC  ( 2,5) = 5.0
      RBGQC ( 2,5,1:3) = (/8.0,18.0,20.0/)

!* Temperature
      LVARQC( 7,5) = .TRUE.
      RAQC  ( 7,5) = 0.011
      RLQC  ( 7,5) = 5.0
      RBGQC ( 7,5,1:3) = (/6.5,13.0,15.6/)

!* Height
      LVARQC( 8,5) = .TRUE.
      RAQC  ( 8,5) = 0.001
      RLQC  ( 8,5) = 5.0
      RBGQC ( 8,5,1:3) = (/12.25,25.0,36.0/)

!* Relative Humidity
      LVARQC(10,5) = .TRUE.
      RAQC  (10,5) = 0.01
      RLQC  (10,5) = 5.0
      RBGQC (10,5,1:3) = (/9.0,16.0,25.0/)

!* Specific Humidity
      LVARQC(19,5) = .TRUE.
      RAQC  (19,5) = 0.01
      RLQC  (19,5) = 5.0
      RBGQC (19,5,1:3) = (/9.0,16.0,25.0/)

!*          1.8.6 PILOT
!* U-component
      LVARQC( 1,6) = .TRUE.
      RAQC  ( 1,6) = 0.001
      RLQC  ( 1,6) = 5.0
      RBGQC ( 1,6,1:3) = (/8.0,18.0,20.0/)*0.8

!* V-component
      LVARQC( 2,6) = .TRUE.
      RAQC  ( 2,6) = 0.001
      RLQC  ( 2,6) = 5.0
      RBGQC ( 2,6,1:3) = (/8.0,18.0,20.0/)*0.8

!*          1.8.7 SATEM/TOVS
!* Thickness
      RBGQC ( 9,7,1:3) = (/2.25,5.06,7.56/)

!* Radiances
      LVARQC(13,7)=.TRUE.
      RAQC  (13,7)=0.01
      RLQC  (13,7)=5.0
      RBGQC (13,7,1:3) = (/9.0,16.0,25.0/)

!* Total SSMI PWC
      LVARQC(23,7)=.TRUE.
      RAQC  (23,7)=0.40
      RLQC  (23,7)=3.0
      RBGQC (23,7,1:3) = (/9.0,16.0,25.0/)

!* Total ozone
      LVARQC(24,7)=.FALSE.
      RAQC  (24,7)=0.0
      RLQC  (24,7)=5.0
      RBGQC (24,7,1:3) = (/9.0,16.0,25.0/)

!*          1.8.8 PAOB
!* Height
      LVARQC( 8,8) = .TRUE.
      RAQC  ( 8,8) = 0.1
      RLQC  ( 8,8) = 5.0
      RBGQC ( 8,8,1:3) = (/12.25,25.0,36.0/)*0.7

!* Surface Pressure
      LVARQC(16,8) = .TRUE.
      RAQC  (16,8) = 0.1
      RLQC  (16,8) = 5.0
      RBGQC (16,8,1:3) = (/12.25,25.0,36.0/)*0.7

!*          1.8.9 SCAT
!* Ambiguous wind
      LVARQC(20,9) = .TRUE.
      RAQC  (20,9) = 0.008
      RLQC  (20,9) = 5.0
      RBGQC (20,9,1:3) = (/8.0,18.0,20.0/)*1000.

!*         1.9 OTHER VAR_QC PARAMETERS

      NITERQC = 40
      NODRQC1 = 1
      NODRQC2 = 3
      NQCPRTF = 10
      RQCPRTL = 0.75

!*         1.10 CORRELATION OF OBSERVATION ERRORS

!*          1.10.1 VERTICAL CORRELATION

      LRSVCZ=.TRUE.
      RRSZPART=0.8

!*          1.10.2 TIME CORRELATION

      LTC=.TRUE.
      RTCEFT=6.*60.*60.
      RTCPART=0.3
      NTCOBS=0
      NTCOBS_L=0
      NTCLOC=0

!*          1.10.3 SPATIAL CORRELATION-wind

      LAUSC=.FALSE.
      RAUSCPART=0.1
      RAUSCEFD=200000.
      NAUSCOBS=0
      NAUSCOBS_L=0
      NAUSCLOC=0
      NAUSCMAX=0

!*          1.10.4 SPATIAL CORRELATION-temperature

      LATSC=.FALSE.
      RATSCPART=0.1
      RATSCEFD=200000.
      NATSCOBS=0
      NATSCOBS_L=0
      NATSCLOC=0
      NATSCMAX=0

!*         1.11 OBSERVATION SCREENING CONTROL PARAMETERS

!*          1.11.1 SCREENING DIAGNOSTIC PRINTOUT

      LSCDPR = .FALSE.

!*          1.11.2 SCREENING IN 4D-MODE

      LSCRE4D = .TRUE.

!*          1.11.3 USE SIGNIFICANT LEVELS. U,V,T,Q - NOT Z.

      LSIGL = .TRUE.

!*          1.11.4 SUM UP 211 AND 212 TOVS TO 7 LAYERS.

      LSUMUPTOVS = .FALSE.


!*          1.11.5 Thinning of satellite obs

      RMIND_TOV  = 0.6
      RFIND_TOV  = 2.5
      RMIND_SSMI = 0.6
      RFIND_SSMI = 2.5
      RMIND_SATOB = 0.6
      RFIND_SATOB = 1.25

!*          1.11.6 METEO-FRANCE SCREENING ADITIONALS SWITCHES

      LMFSCREEN = .FALSE.

      IF ( LECMWF ) THEN
        LMFSCRE = .FALSE.
      ELSE
        LMFSCRE = LSCREEN
      ENDIF

!     ------------------------------------------------------------------

!        2.       OVERRIDE DEFAULT VALUES
!                 -----------------------

!*          2.0   FOR SCREENING, USE ALL DATA

      IF(LSCREEN) THEN
        DO JOBT  = 1, JPNOTP
          DO JSOBT = 1, NMXSOBT
            NOTSOBT(JSOBT,JOBT) = 0
          ENDDO
          DO JAREA = 1, NMXAREA
            NOTAREA(JAREA,JOBT) = 0
          ENDDO
          DO JVAR = 1, NMXVAR
            NOTVAR(JVAR,JOBT) = 0
          ENDDO
        ENDDO
      ENDIF

!*          2.1   READ NAMELIST NAMANA, NAMJO, NAMOBS, NAMSCC

      CALL POSNAM(NULNAM,'NAMANA')
      READ(NULNAM,NAMANA)
      CALL POSNAM(NULNAM,'NAMJO')
      READ(NULNAM,NAMJO )
      CALL POSNAM(NULNAM,'NAMOBS')
      READ(NULNAM,NAMOBS)
      CALL POSNAM(NULNAM,'NAMSCC')
      READ(NULNAM,NAMSCC)
      IF (LCANARI) THEN
        CALL POSNAM(NULNAM,'NACOBS')
        READ(NULNAM,NACOBS)
      ENDIF

!     ------------------------------------------------------------------

!        3.       CHECK VALUES FOR CONSISTENCY
!                 ----------------------------
      IF ( LMFSCRE(NSYNOP) .OR. LMFSCRE(NAIREP) .OR.
     &     LMFSCRE(NSATOB) .OR. LMFSCRE(NDRIBU) .OR.
     &     LMFSCRE(NTEMP ) .OR. LMFSCRE(NPILOT) .OR.
     &     LMFSCRE(NSATEM) .OR. LMFSCRE(NSCATT) .OR.
     &     LMFSCRE(NPAOB ) .OR. LMFSCRE(NRARAD)      ) 
     &  LMFSCREEN = .TRUE.

      IF ( LCANARI ) THEN

!*          3.1   CHECK FOR VALID OBSERVATION AREA BOUNDARY

        IF ( OBNLAT.GT.  90.01 .OR. OBNLAT.LT. -90.01 .OR.
     &       OBSLAT.GT.  90.01 .OR. OBSLAT.LT. -90.01 .OR.
     &       OBWLON.LT.-180.01 .OR. OBWLON.GT. 180.01 .OR.
     &       OBELON.LT.-180.01 .OR. OBELON.GT. 180.01      ) THEN
          WRITE(NULOUT,9901)
          WRITE(NULOUT,'('' INVALID OBSERVATION AREA BOUNDARY'')')
          WRITE(NULOUT,'('' OBNLAT = '',F20.6)') OBNLAT
          WRITE(NULOUT,'('' OBSLAT = '',F20.6)') OBSLAT
          WRITE(NULOUT,'('' OBWLON = '',F20.6)') OBWLON
          WRITE(NULOUT,'('' OBELON = '',F20.6)') OBELON
          CALL ENDRUN
          STOP
        ENDIF

!*          3.2   CHECK FOR EMPTY OBSERVATION AREA

        IF ( OBNLAT.LE.OBSLAT .OR. OBWLON.EQ.OBELON ) THEN
          WRITE(NULOUT,9902)
          WRITE(NULOUT,'('' OBSERVATION AREA EMPTY'',/,
     &     '' NO OBSERVATIONS WILL BE USED IN THE ANALYSIS'')')
          WRITE(NULOUT,'('' OBNLAT = '',F20.6)') OBNLAT
          WRITE(NULOUT,'('' OBSLAT = '',F20.6)') OBSLAT
          WRITE(NULOUT,'('' OBWLON = '',F20.6)') OBWLON
          WRITE(NULOUT,'('' OBELON = '',F20.6)') OBELON
          WRITE(NULOUT,9902)
        ENDIF

      ENDIF

!*          3.3   CHECK FOR VALID DIAGNOSTICS AREA
      IF(LOBAPR)            THEN
        IF(RDINLAT.GT.  90.01 .OR. RDINLAT.LT. -90.01 .OR.
     &     RDISLAT.GT.  90.01 .OR. RDISLAT.LT. -90.01 .OR.
     &     RDIWLON.LT.-180.01 .OR. RDIWLON.GT. 180.01 .OR.
     &     RDIELON.LT.-180.01 .OR. RDIELON.GT. 180.01 .OR.
     &     RDINLAT.LE.RDISLAT .OR. RDIWLON.EQ.RDIELON     ) THEN
          WRITE(NULOUT,'(''0INVALID DIAGNOSTIC PRINT AREA'')')
          WRITE(NULOUT,'('' RDINLAT = '',F20.6)') RDINLAT
          WRITE(NULOUT,'('' RDISLAT = '',F20.6)') RDISLAT
          WRITE(NULOUT,'('' RDIWLON = '',F20.6)') RDIWLON
          WRITE(NULOUT,'('' RDIELON = '',F20.6)') RDIELON
          WRITE(NULOUT,'('' DIAGNOSTIC PRINT SWITCHED OFF'')')
          LOBAPR=.FALSE.
        ENDIF

!       IF (RDIWLON.GT.180.) RDIWLON=RDIWLON-360.
!       IF (RDIELON.GT.180.) RDIELON=RDIELON-360.
      ENDIF

!*          3.4   CHECK FOR VALID ANALYSIS AREA
      IF(ALATNB.GT.  90.01 .OR. ALATNB.LT.-90.01 .OR.
     &   ALATSB.GT.  90.01 .OR. ALATSB.LT.-90.01 .OR.
     &   ALONWB.LT.-180.01 .OR. ALONWB.GT.180.01 .OR.
     &   ALONEB.LT.-180.01 .OR. ALONEB.GT.180.01 .OR.
     &   ALATNB.LE.ALATSB  .OR. ALONWB.EQ.ALONEB     ) THEN
        WRITE(NULOUT,9901)
        WRITE(NULOUT,'(''0INVALID ANALYSIS AREA'')')
        WRITE(NULOUT,'('' ALATNB = '',F20.6)') ALATNB
        WRITE(NULOUT,'('' ALATSB = '',F20.6)') ALATSB
        WRITE(NULOUT,'('' ALONWB = '',F20.6)') ALONWB
        WRITE(NULOUT,'('' ALONEB = '',F20.6)') ALONEB
        CALL ABOR1('DEFRUN:INVALID ANALYSIS AREA')
      ENDIF
      IF (.NOT.LCANARI) THEN
        IF(ALONWB.LT.0.) ALONWB=ALONWB+360.
        IF(ALONEB.LT.0.) ALONEB=ALONEB+360.
      ENDIF

!*          3.5   CHECK FOR TOTAL NO. OF DEPAR.
      ITOTDEP = 0
      DO JDEP = 0 , NDEPLISL
        ITOTDEP = ITOTDEP + NDEPLIST(JDEP)
      ENDDO
      IF(ITOTDEP.GT.NODEPT)     THEN
        WRITE(NULOUT,'(''0INVALID NUMBER OF OBS. DEP. REQUIRED'')')
        WRITE(NULOUT,'('' NO. REQUIRED: '',I5)') ITOTDEP
        WRITE(NULOUT,'('' NO. ALLOWED : '',I5)') NODEPT
        CALL ABOR1('DEFRUN:INVALID NUMBER OF OBS. DEP. REQUIRED')
      ENDIF

!*        3.6 CHECK LQSCATT

      IF (LQSCATT .AND. NCONF/100 .NE.1) THEN
        WRITE(NULOUT,'(''0LQSCATT=.T. REQUIRES NCONF/100=1'')')
        CALL ABOR1('DEFRUN:LQSCATT=.T. REQUIRES NCONF/100=1')
      ENDIF

!*        3.7 CHECK VAR-QC PARAMETERS
!             IF GLOBAL SWITCH (LVARQCG) IS OFF, SET ALL LVARQC FALSE

      LVARQC(:,:) = LVARQC(:,:) .AND. LVARQCG

!*        3.8 PRINT NAMELISTS

      WRITE(NULOUT,'('' NAMELIST NAMANA '')')
      WRITE(NULOUT,'(''ALATNB ='',F10.3,'' ALATSB ='',F10.3,
     &  '' ALONWB ='',F10.3,'' ALONEB ='',F10.3)') ALATNB, ALATSB,
     &  ALONWB, ALONEB

      WRITE(NULOUT,'(1X,/,'' NAMELIST NAMJO '')')
      IF(JPNOTP.GT.10) WRITE(NULOUT,
     &  '('' WARNING, ONLY FIRST 10 VARIABLES PRINTED '',
     &    '' JPNOTP='',I5)') JPNOTP

      WRITE(NULOUT,'(/,'' OBSERVATION TYPE:   '',10(1X,I5)
     &       ,/,21X,10(1x,5(''-'')))') (JOTP,JOTP=1,MIN(JPNOTP,10))
      DO JAREA=1,JPXAREA
        WRITE(NULOUT,'('' NOTAREA FOR AREA='',I3,10(1X,I5))')
     &     JAREA,(NOTAREA(JAREA,JOTP),JOTP=1,MIN(JPNOTP,10))
      ENDDO

      WRITE(NULOUT,'(/,'' OBSERVATION TYPE:   '',8X,10(1X,I5)
     &       ,/,29X,10(1x,5(''-'')))') (JOTP,JOTP=1,MIN(JPNOTP,10))
      DO JSOBT=1,JPXSOBT
        WRITE(NULOUT,'('' NOTSOBT FOR SUB.OBS-TYPE='',I3,10(1X,I5))')
     &     JSOBT,(NOTSOBT(JSOBT,JOTP),JOTP=1,MIN(JPNOTP,10))
      ENDDO

      IPRT=0
      DO JVAR=1,JPXVAR
        LLPRT=.FALSE.
        DO JOTP=1,JPNOTP
          LLPRT=LLPRT .OR. NOTVAR(JVAR,JOTP).NE.-1
        ENDDO
        IF(.NOT.LLPRT) CYCLE
        IPRT=IPRT+1
        IF(MOD(IPRT-1,5).EQ.0)
     &    WRITE(NULOUT,'(/,'' OBSERVATION TYPE:'',10(1X,I8)
     &       ,/,18X,10(1x,8(''-'')))') (JOTP,JOTP=1,MIN(JPNOTP,10))
        WRITE(NULOUT,'('' VAR='',I3,''   NOTVAR='',10(1X,I8))')
     &        JVAR,(NOTVAR(JVAR,JOTP),JOTP=1,MIN(JPNOTP,10))
        IF(LSCREEN) THEN
          WRITE(NULOUT,'('' VAR='',I3,''     RAQC='',10(1X,F8.6))')
     &          JVAR,(RAQC(JVAR,JOTP),JOTP=1,MIN(JPNOTP,10))
          WRITE(NULOUT,'('' VAR='',I3,''     RLQC='',10(1X,F8.1)/)')
     &          JVAR,(RLQC(JVAR,JOTP),JOTP=1,MIN(JPNOTP,10))
          WRITE(NULOUT,'('' VAR='',I3,'' RBGQC(1)='',10(1X,F8.1)/)')
     &          JVAR,(RBGQC(JVAR,JOTP,1),JOTP=1,MIN(JPNOTP,10))
          WRITE(NULOUT,'('' VAR='',I3,'' RBGQC(2)='',10(1X,F8.1)/)')
     &          JVAR,(RBGQC(JVAR,JOTP,2),JOTP=1,MIN(JPNOTP,10))
          WRITE(NULOUT,'('' VAR='',I3,'' RBGQC(3)='',10(1X,F8.1)/)')
     &          JVAR,(RBGQC(JVAR,JOTP,3),JOTP=1,MIN(JPNOTP,10))
        ELSE
          WRITE(NULOUT,'('' VAR='',I3,''   LVARQC='',10(1X,L8))')
     &          JVAR,(LVARQC(JVAR,JOTP),JOTP=1,MIN(JPNOTP,10))
        ENDIF
      ENDDO

      WRITE(NULOUT,
     &  '('' LQSCATT ='',L2,'' LVARQCG ='',L2,'' RQCPRTL ='',F8.3
     &   ,'' NITERQC ='',I4,'' NODRQC1 ='',I4,'' NODRQC2 ='',I4
     &   ,'' NQCPRTF ='',I4)')
     &       LQSCATT,LVARQCG,RQCPRTL,NITERQC,NODRQC1,NODRQC2,NQCPRTF
      WRITE(NULOUT,
     &  '('' RADIOSONDE HEIGHT VERTICAL CORRELATION: LRSVCZ ='',L2
     &   ,'' RRSZPART ='',F10.1)')
     &       LRSVCZ,RRSZPART
      WRITE(NULOUT,
     &  '('' SYNOP/DRIBU TIME CORRELATION: LTC ='',L2
     &   ,'' RTCEFT ='',F10.1,'' RTCPART ='',F8.3)')
     &       LTC,RTCEFT,RTCPART
      WRITE(NULOUT,
     &  '('' AIREP WIND SPATIAL CORRELATION: LAUSC ='',L2
     &   ,'' RAUSCPART ='',F10.1,'' RAUSCEFD ='',F10.1)')
     &       LAUSC,RAUSCPART,RAUSCEFD
      WRITE(NULOUT,
     &  '('' AIREP TEMPERATURE SPATIAL CORRELATION: LATSC ='',L2
     &   ,'' RATSCPART ='',F10.1,'' RATSCEFD ='',F10.1)')
     &       LATSC,RATSCPART,RATSCEFD

      WRITE(NULOUT,'(1X,/,'' NAMELIST NAMOBS '')')
      WRITE(NULOUT,
     &  '('' LOBAPR ='',L2,'' LOBSSU ='',L2,'' LOBCLN ='',L2
     &   ,'' LCAPACH='',L2,'' RDINLAT ='',F10.3,'' RDISLAT ='',F10.3,
     &   ,'' RDIWLON ='',F10.3,'' RDIELON ='',F10.3)')
     &      LOBAPR,LOBSSU,LOBCLN,LCAPACH,RDINLAT,RDISLAT,RDIWLON,RDIELON
      WRITE(NULOUT,
     &  '('' NOCTRQ ='',I4,'' NTIMSL ='',I4,'' NUMTIM ='',I4
     &   ,'' LSPLOB ='',L2,'' NOBFNUM ='',I4,'' LSLREJ ='',L2
     &   ,'' LSLRW10 ='',L2,'' LSLRT2 ='',L2,'' LSLRRH2 ='',L2)') 
     &       NOCTRQ,NTIMSL,NUMTIM,LSPLOB,NOBFNUM,LSLREJ,LSLRW10
     &      ,LSLRT2,LSLRRH2
      WRITE(NULOUT,
     &  '('' LSCASUR ='',L2,'' LPRTGOM ='',L2,'' NOBSHOR ='',I5
     &   ,'' NSUSDO ='',I4)') 
     &       LSCASUR,LPRTGOM,NOBSHOR,NSUSDO
      WRITE(NULOUT,'('' NDEPLIST '')')
      WRITE(NULOUT,'(40(1X,I2))') NDEPLIST(:)
      WRITE(NULOUT,'('' LMFSCRE = '',10L2)') LMFSCRE
      WRITE(NULOUT,'('' LMFSCREEN = '',L2)') LMFSCREEN

      WRITE(NULOUT,'('' NAMELIST NAMSCC '')')
      WRITE(NULOUT,
     &  '('' LSCDPR ='',L2,'' LSCRE4D    ='',L2,
     &    '' LSIGL  ='',L2,'' LSUMUPTOVS ='',L2)')
     &       LSCDPR,LSCRE4D,LSIGL,LSUMUPTOVS
      WRITE(NULOUT,
     &  '('' RMIND_TOV    ='',F10.3,'' RFIND_TOV   ='',F10.3,
     &    '' RMIND_SSMI   ='',F10.3,'' RFIND_SSMI  ='',F10.3
     &    '' RMIND_SATOB  ='',F10.3,'' RFIND_SATOB ='',F10.3)')
     &       RMIND_TOV,RFIND_TOV
     &      ,RMIND_SSMI,RFIND_SSMI
     &      ,RMIND_SATOB,RFIND_SATOB

      RETURN

 9901 FORMAT('0ERROR IN SUBROUTINE DEFRUN')
 9902 FORMAT(///,'***   ***   ***   ***   ***   ***   ***   ***',///)

      END SUBROUTINE DEFRUN
