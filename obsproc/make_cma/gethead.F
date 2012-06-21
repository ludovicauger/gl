      SUBROUTINE GETHEAD(KOBTYP ,KCDTYP ,KOTSQNO,KCDSQNO,
     &                   KHEADER,PHEADER,
     &                   KHEADFL,KHEADOL,KHEADERL        )  

!**** SUBROUTINE GETHEAD - FILL UP CMA REPORT HEADER WITH DEFAULTS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PRESET CMA REPORT HEADER DEFAULTS

!**   INTERFACE
!     ---------

!     SUBROUTINE GETHEAD(KOBTYP ,KCDTYP ,KOTSQNO,KCDSQNO,
!    1                   KHEADER,PHEADER,
!    2                   KHEADFL,KHEADOL,KHEADERL        )  
!     WHERE:
!           KOBTYP  = OBSERVATION TYPE IN QUESTION
!           KCDTYP  = OBSERVATION CODE TYPE IN QUESTION
!           KOTSQNO = OBSERVATION TYPE SQ. NO.
!           KCDSQNO = OBSERVATION CODE TYPE SQ. NO.
!           KHEADER = OBSERVATION HEADER ARRAY
!           PHEADER = OBSERVATION HEADER ARRAY
!           KHEADFL = OBS. HEADER FIXED PART LENGTH
!           KHEADOL = OBS. HEADER OBS./CODE TYPE HEADER LEN.
!           KHEADERL= OBSERVATION HEADER ARRAY LENGTH

!        GETHEAD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        FIRST FIXED HEADER PART IS CREATED. AFTER THIS OPTIONAL
!     (OBSERVATION TYPE DEPENDENT) PART IS COMPLETED.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXHEL   ,NO1DVLV  ,NO1DVVA  ,NO1DVLVS ,
     &            NO1DVVAS ,NOMODUV  ,NOMODSV  ,LMODPRF  ,LMPSYNOP ,
     &            LMPAIREP ,LMPSATOB ,LMPDRIBU ,LMPTEMP  ,LMPPILOT ,
     &            LMPSATEM ,LMPPAOB  ,LMPSCAT
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,EPSMAC
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NGTHR1   ,NGTHR2   ,
     &            NSSMI    ,NPAOB    ,NSCATT   ,NRARAD
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMFIHL  ,NCMFCHL  ,NCMRLN   ,
     &            NCMIRLN  ,NCMHLN   ,NCMIHLN  ,NCMHFLN  ,NCMFHILN ,
     &            NCMFHCLN ,NCMOHILN ,NCMBLN   ,NCMBILN  ,NCMBFL   ,
     &            NCMBFIL  ,NCMBRL   ,NCMBRIL  ,NCMBTL   ,NCMBTIL  ,
     &            NCMONM   ,NCMOTP   ,NCMOCH   ,NCMDAT   ,NCMETM   ,
     &            NCMNLV   ,NCMRFL   ,NCMRST   ,NCMREV1  ,NCMRBLE  ,
     &            NCMBOX   ,NCMSTD   ,NCMSID   ,NCMSID2  ,NCMSID3  ,
     &            NCMSID4  ,NCMSID5  ,NCMSID6  ,NCMSID7  ,NCMSID8  ,
     &            NCMLAT   ,NCMLON   ,NCMALT   ,NCMMOR   ,NCMTLA   ,
     &            NCMTLO   ,NCMOHIL  ,NCMINS   ,NCMREV2  ,NCMMOPR  ,
     &            NCMSBCMM ,NCMSBIUP ,NCMSBDPT ,NCMSOE   ,NCMCHU   ,
     &            NCMDPT   ,NCMSLC   ,NCMVS1   ,NCMOZO   ,NCMVS2   ,
     &            NCMPP1   ,NCMCLC   ,NCMVS3   ,NCMLSQ   ,NCMHLS   ,
     &            NCMSKT   ,NCMPP2   ,NCMVS4   ,NCM1DIT  ,NCM1DER  ,
     &            NCM1DCU  ,NCM1DCU1 ,NCM1DPF  ,NCM11DIN ,NCM11DFI ,
     &            NCM11DS  ,NCM1DBP  ,NCM1DAP  ,NCM1DBST ,NCM1DAST ,
     &            NCM1DB2T ,NCM1DA2T ,NCM1DB2Q ,NCM1DA2Q ,NCM1DBME ,
     &            NCM1DAME ,NCM1DBTO ,NCM1DATO ,NCM1DBCP ,NCM1DACP ,
     &            NCM1DBCA ,NCM1DACA ,NCM11DL  ,NCM1DVP  ,NCM1DVT1 ,
     &            NCM1DVT2 ,NCM1DVQ1 ,NCM1DVQ2 ,NCMSCSAT ,NCMSCCNO ,
     &            NCMSCPFL ,NCMORNO  ,NCMSLNO  ,NCMPNAS  ,NCMTOS   ,
     &            NCMVSG   ,NCME1LA  ,NCME1LO  ,NCME1TQ  ,NCME1DA  ,
     &            NCME1TI  ,NCME1TS  ,NCME1VS  ,NCME1BT1 ,NCME1BT2 ,
     &            NCME2LA  ,NCME2LO  ,NCME2TQ  ,NCME2DA  ,NCME2TI  ,
     &            NCME2TS  ,NCME2VS  ,NCME2BT1 ,NCME2BT2 ,NCME3LA  ,
     &            NCME3LO  ,NCME3TQ  ,NCME3DA  ,NCME3TI  ,NCME3TS  ,
     &            NCME3VS  ,NCME3BT1 ,NCME3BT2 ,NCM11DSS ,NCM11DLS ,
     &            NCMSSMST ,NCM1DSTQ ,NCM1DNIT ,NCM1DFIN ,NCMIES   ,
     &            NCMSSISI ,NCM1DERR ,NCMSSERR ,NCM1DREP ,NCM1DREW ,
     &            NCM1DREC ,NCMIEREP ,NCMIEREW ,NCMIEREC ,NCM1BPS  ,
     &            NCM1BSTS ,NCM1B2TS ,NCM1B2QS ,NCM1BPWS ,NCM1BCLS ,
     &            NCM1BSUS ,NCM1BSVS ,NCM1A2QS ,NCM1APWS ,NCM1ACLS ,
     &            NCM1ASWS ,NCMSIPWS ,NCMSICLS ,NCMSISWS ,NCM1DVPS ,
     &            NCM1DVBT ,NCM1DVAT ,NCM1DVBQ ,NCM1DVAQ ,NCM1DVBC ,
     &            NCM1DVAC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMFIBL  ,NCMRBLN  ,NCMRBIN  ,
     &            NCMTBLN  ,NCMTBLNI
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PHEADER(NMXHEL)

!-----------------------------------------------------------------------

      INTEGER
     & KHEADER(NMXHEL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             CMA REPORT HEADER (FIXED PART)
!                       ------------------------------


!*          1.1         INTEGER SECTION


!*          1.1.1       TOTAL REPORT'S LENGTH (SET NOW TO TOTAL HEADER
!                       LEN.)

      KHEADER(NCMRLN  ) = KHEADERL

!*          1.1.2       TOTAL INTEGER SECTION REPORT'S LENGTH (SET NOW
!                       TO TOTAL INTEGER SECTION HEADER LEN.)

      KHEADER(NCMIRLN ) = NCMFIHL + NCMOHIL(KCDSQNO,KOTSQNO)

!*          1.1.3       TOTAL LENGTH OF REPORT'S HEADER

      KHEADER(NCMHLN  ) = KHEADERL

!*          1.1.4       TOTAL INTEGER SECTION LENGTH OF REPORT'S HEADER

      KHEADER(NCMIHLN ) = NCMFIHL + NCMOHIL(KCDSQNO,KOTSQNO)

!*          1.1.5       TOTAL FIXED HEADER PART LENGTH

      KHEADER(NCMHFLN ) = NCMFHL

!*          1.1.6       FIXED PART INTEGERS SECTION LENGTH

      KHEADER(NCMFHILN) = NCMFIHL

!*          1.1.7       FIXED PART CHARACTER SECTION LENGTH

      KHEADER(NCMFHCLN) = NCMFCHL

!*          1.1.8       OPTIONAL PART INTEGERS SECTION LENGTH

      KHEADER(NCMOHILN) = NCMOHIL(KCDSQNO,KOTSQNO)

!*          1.1.9       TOTAL LENGTH OF REPORT'S BODY ENTRY

      KHEADER(NCMBLN ) = NCMFBL + NCMRBLN + NCMTBLN(KCDSQNO,KOTSQNO)

!*          1.1.10      TOTAL INTEGER SECTION LENGTH OF REPORT'S
!                       BODY ENTRY

      KHEADER(NCMBILN) = NCMFIBL + NCMRBIN + NCMTBLNI(KCDSQNO,KOTSQNO)

!*          1.1.11      FIXED PART (INTEGERS+REALS) LENGTH

      KHEADER(NCMBFL ) = NCMFBL

!*          1.1.12      FIXED PART (INTEGERS) LENGTH

      KHEADER(NCMBFIL) = NCMFIBL

!*          1.1.13      RUN DEPENDENT (INTEGERS+REALS) LENGTH

      KHEADER(NCMBRL ) = NCMRBLN

!*          1.1.14      RUN DEPENDENT (INTEGERS) LENGTH

      KHEADER(NCMBRIL) = NCMRBIN

!*          1.1.15      TYPE DEPENDENT PART (INTEGERS+REALS) LENGTH

      KHEADER(NCMBTL ) = NCMTBLN (KCDSQNO,KOTSQNO)

!*          1.1.16      TYPE DEPENDENT PART (INTEGERS) LENGTH

      KHEADER(NCMBTIL) = NCMTBLNI(KCDSQNO,KOTSQNO)

!*          1.1.17      CMA REPORT SEQUENCE NO.

      KHEADER(NCMONM ) = NMDI

!*          1.1.18      OBSERVATION TYPE

      KHEADER(NCMOTP ) = NMDI

!*          1.1.19      OBSERVATION CHARACTERSITICS

      KHEADER(NCMOCH ) = 0

!*          1.1.20      OBS. DATE

      KHEADER(NCMDAT ) = 0

!*          1.1.21      OBS. EXACT TIME

      KHEADER(NCMETM ) = 0

!*          1.1.22      NO. OF BODY ENTRIES

      KHEADER(NCMNLV ) = 0

!*          1.1.23      OBSERVATION REPORT FLAGS

      KHEADER(NCMRFL ) = 0

!*          1.1.24      OBSERVATION REPORT STATUS

      KHEADER(NCMRST ) = 0

!*          1.1.25      OBSERVATION REPORT EVENTS (PART 1)

      KHEADER(NCMREV1) = 0

!*          1.1.26      OBSERVATION REPORT BLACKLIST EVENTS

      KHEADER(NCMRBLE) = 0

!*          1.1.27      SORTING BOX

      KHEADER(NCMBOX ) =  NMDI

!*          1.1.28      SITE DEPENDENT WORD

      KHEADER(NCMSTD ) =  NMDI

!*          1.2         CHARACTER SECTION


!*          1.2.1       STATION ID (CHARACTER NO. 1)

      KHEADER(NCMSID ) = 0

!*          1.2.2       STATION ID (CHARACTER NO. 2)

      KHEADER(NCMSID2) = 0

!*          1.2.3       STATION ID (CHARACTER NO. 3)

      KHEADER(NCMSID3) = 0

!*          1.2.4       STATION ID (CHARACTER NO. 4)

      KHEADER(NCMSID4) = 0

!*          1.2.5       STATION ID (CHARACTER NO. 5)

      KHEADER(NCMSID5) = 0

!*          1.2.6       STATION ID (CHARACTER NO. 6)

      KHEADER(NCMSID6) = 0

!*          1.2.7       STATION ID (CHARACTER NO. 7)

      KHEADER(NCMSID7) = 0

!*          1.2.8       STATION ID (CHARACTER NO. 8)

      KHEADER(NCMSID8) = 0

!*          1.3         REAL SECTION


!*          1.3.1       OBSERVATION LATITUDE

      PHEADER(NCMLAT ) = RMDI

!*          1.3.2       OBSERVATION LONGITUDE

      PHEADER(NCMLON ) = RMDI

!*          1.3.3       OBSERVATION ALTITUDE

      PHEADER(NCMALT ) = RMDI

!*          1.3.4       MODEL OROGRAPHY AT OBS. POINT

      PHEADER(NCMMOR ) = RMDI

!*          1.3.5       TRANSFORMED LAT.

      PHEADER(NCMTLA ) =  RMDI

!*          1.3.6       TRANSFORMED LON.

      PHEADER(NCMTLO ) =  RMDI
!*
!-----------------------------------------------------------------------


!        2.             CMA REPORT HEADER; OPTIONAL OBS. TYPE
!                       -------------------------------------
!                       DEPENDENT PART
!                       --------------

      IOFFSET = KHEADFL

!*          2.1         INTEGER SECTION


!*          2.1.0       COMMON OPTIONAL PART FOR ALL TYPES


!*          2.1.0.1     INSTRUMENT SPECIFICATION

      IINSWR  = NCMINS (KCDSQNO,KOTSQNO)
      KHEADER(IOFFSET+IINSWR ) = 0

!*          2.1.0.2     REPORT EVENTS (PART 2)

      IREV2WR = NCMREV2(KCDSQNO,KOTSQNO)
      KHEADER(IOFFSET+IREV2WR) = 0

!*          2.1.1       SYNOP

      IF(KOBTYP.EQ.NSYNOP)            THEN

!*          2.1.2       AIREP

      ELSEIF(KOBTYP.EQ.NAIREP)       THEN

!*          2.1.3       SATOB

      ELSEIF(KOBTYP.EQ.NSATOB)       THEN

!*          2.1.4       DRIBU

      ELSEIF(KOBTYP.EQ.NDRIBU)       THEN

!*          2.1.5       TEMP

      ELSEIF(KOBTYP.EQ.NTEMP )       THEN

!*          2.1.6       PILOT

      ELSEIF(KOBTYP.EQ.NPILOT)       THEN

!*          2.1.7       SATEM (SATEM/LOW RES.TOVS/HIGH RES.TOVS/SSMI)

      ELSEIF(KOBTYP.EQ.NSATEM)       THEN

!*          2.1.7.1     HIGH RES. TOVS

        IF(KCDTYP.EQ.NGTHR2.OR.
     &   KCDTYP.EQ.NGTHR1    )       THEN

!*          2.1.7.2     SSMI

        ELSEIF(KCDTYP.EQ.NSSMI )       THEN

!*          2.1.7.3     SATEM/LOW RES.TOVS

        ELSE
        ENDIF

!*          2.1.8       PAOB

      ELSEIF(KOBTYP.EQ.NPAOB )       THEN

!*          2.1.9       SCATTEROMETR

      ELSEIF(KOBTYP.EQ.NSCATT)       THEN

!*          2.1.9.1     CELL NO.

        KHEADER(IOFFSET+NCMSCCNO ) = NMDI

!*          2.1.9.2     PRODUCT FLAG

        KHEADER(IOFFSET+NCMSCPFL ) = 0

!*          2.1.10      RAW RADIANCE

      ELSEIF(KOBTYP.EQ.NRARAD)       THEN

!*          2.1.11      UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEAD'')')
        WRITE(NOUT,'('' OBS. TYPE NOT KNOWN:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF

!*          2.2         REAL SECTION

      LLDOIT = .FALSE.

!*          2.2.1       SYNOP

      IF(KOBTYP.EQ.NSYNOP)            THEN

!*          2.2.1.1     MODEL PROFILE

        IF(LMODPRF.AND.LMPSYNOP)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.2       AIREP

      ELSEIF(KOBTYP.EQ.NAIREP)       THEN

!*          2.2.2.1     MODEL PROFILE

        IF(LMODPRF.AND.LMPAIREP)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.3       SATOB

      ELSEIF(KOBTYP.EQ.NSATOB)       THEN

!*          2.2.3.1     CLOUD MOTION COMP. METHOD

        PHEADER(IOFFSET+NCMSBCMM) = RMDI

!*          2.2.3.2     INS. DATA USED IN PROC.

        PHEADER(IOFFSET+NCMSBIUP) = RMDI

!*          2.2.3.3     DATA PROC. TECHNIQUE USED

        PHEADER(IOFFSET+NCMSBDPT) = RMDI

!*          2.2.3.4     MODEL PROFILE

        IF(LMODPRF.AND.LMPSATOB)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.4       DRIBU

      ELSEIF(KOBTYP.EQ.NDRIBU)       THEN

!*          2.2.4.1     MODEL PROFILE

        IF(LMODPRF.AND.LMPDRIBU)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.5       TEMP

      ELSEIF(KOBTYP.EQ.NTEMP )       THEN

!*          2.2.5.1     MODEL PROFILE

        IF(LMODPRF.AND.LMPTEMP )         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.6       PILOT

      ELSEIF(KOBTYP.EQ.NPILOT)       THEN

!*          2.2.6.1     MODEL PROFILE

        IF(LMODPRF.AND.LMPPILOT)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.7       SATEM (SSMI)

      ELSEIF(KOBTYP.EQ.NSATEM)       THEN

!*          2.2.7.0     SSMI

        IF(KCDTYP.EQ.NSSMI      )        THEN

!*          2.2.7.1     ORBIT NO.

          PHEADER(IOFFSET+NCMORNO) = RMDI

!*          2.2.7.2     SCAN LINE NO.

          PHEADER(IOFFSET+NCMSLNO) = RMDI

!*          2.2.7.3     POSITION NUMBER ALONG SCAN

          PHEADER(IOFFSET+NCMPNAS) = RMDI

!*          2.2.7.4     TYPE OF SURFACE

          PHEADER(IOFFSET+NCMTOS ) = RMDI

!*          2.2.7.5     VERTICAL SIGNIFICANCE

          PHEADER(IOFFSET+NCMVSG ) = RMDI

!*          2.2.7.6     FIRST EXTRA POINT PARAMETERS

          PHEADER(IOFFSET+NCME1LA) = RMDI
          PHEADER(IOFFSET+NCME1LO) = RMDI
          PHEADER(IOFFSET+NCME1TS) = RMDI
          PHEADER(IOFFSET+NCME1VS) = RMDI
          PHEADER(IOFFSET+NCME1BT1)= RMDI
          PHEADER(IOFFSET+NCME1BT2)= RMDI

!*          2.2.7.7     SECOND EXTRA POINT PARAMETERS

          PHEADER(IOFFSET+NCME2LA) = RMDI
          PHEADER(IOFFSET+NCME2LO) = RMDI
          PHEADER(IOFFSET+NCME2TS) = RMDI
          PHEADER(IOFFSET+NCME2VS) = RMDI
          PHEADER(IOFFSET+NCME2BT1)= RMDI
          PHEADER(IOFFSET+NCME2BT2)= RMDI

!*          2.2.7.8     THIRD EXTRA POINT PARAMETERS

          PHEADER(IOFFSET+NCME3LA) = RMDI
          PHEADER(IOFFSET+NCME3LO) = RMDI
          PHEADER(IOFFSET+NCME3TS) = RMDI
          PHEADER(IOFFSET+NCME3VS) = RMDI
          PHEADER(IOFFSET+NCME3BT1)= RMDI
          PHEADER(IOFFSET+NCME3BT2)= RMDI

!*          2.2.7.9     FIRST EXTRA TIME PARAMETERS

          PHEADER(IOFFSET+NCME1TQ) = RMDI
          PHEADER(IOFFSET+NCME1DA) = RMDI
          PHEADER(IOFFSET+NCME1TI) = RMDI

!*          2.2.7.10    SECOND EXTRA TIME PARAMETERS

          PHEADER(IOFFSET+NCME2TQ) = RMDI
          PHEADER(IOFFSET+NCME2DA) = RMDI
          PHEADER(IOFFSET+NCME2TI) = RMDI

!*          2.2.7.11    THIRD EXTRA TIME PARAMETERS

          PHEADER(IOFFSET+NCME3TQ) = RMDI
          PHEADER(IOFFSET+NCME3DA) = RMDI
          PHEADER(IOFFSET+NCME3TI) = RMDI

!*          2.2.7.12    1D VAR/SSMI RELATED PARAMETERS
!                        1. SSMI SURFACE TYPE
!                        2. 1D VAR SURFACE TYPE QC
!                        3. 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                        4. 1D VAR FAILURE INDICATOR
!                        5. 1D VAR ESTIMATE OF SCATTERING
!                        6. SSMI INDEPENDENT SCATTERING INDEX
!                        7. 1D VAR ESTIMATE OF RAIN RATE      
!                        8. SSMI INDEPENDENT ESTIMATE OF RAIN RATE
!                        9. 1D VAR RETRIEVED ERROR FOR TPW
!                       10. 1D VAR RETRIEVED ERROR FOR WIND SPEED
!                       11. 1D VAR RETRIEVED ERROR FOR CLOUD LIQUIED
!                           WATER PATH
!                       12. INDEPENDENT ESTIMATE OF ERROR FOR TPW
!                       13. INDEPENDENT ESTIMATE OF ERROR FOR WIND
!                           SPEED
!                       14. INDEPENDENT ESTIMATE OF ERROR FOR CLOUD
!                           LIQUIED WATER PATH

          PHEADER(IOFFSET+NCMSSMST)= RMDI
          PHEADER(IOFFSET+NCM1DSTQ)= RMDI
          PHEADER(IOFFSET+NCM1DNIT)= RMDI
          PHEADER(IOFFSET+NCM1DFIN)= RMDI
          PHEADER(IOFFSET+NCMIES  )= RMDI
          PHEADER(IOFFSET+NCMSSISI)= RMDI
          PHEADER(IOFFSET+NCM1DERR)= RMDI
          PHEADER(IOFFSET+NCMSSERR)= RMDI
          PHEADER(IOFFSET+NCM1DREP)= RMDI
          PHEADER(IOFFSET+NCM1DREW)= RMDI
          PHEADER(IOFFSET+NCM1DREC)= RMDI
          PHEADER(IOFFSET+NCMIEREP)= RMDI
          PHEADER(IOFFSET+NCMIEREW)= RMDI
          PHEADER(IOFFSET+NCMIEREC)= RMDI

!*          2.2.7.13    1D VAR SINGLE LEVEL VARIABLES
!                       - BACKGROUND SURFACE PRESSURE
!                       - BACKGROUND SKIN TEMPERATURE
!                       - BACKGROUND 2M TEMPERATURE
!                       - BACKGROUND 2M SPECIFIC HUMIDITY
!                       - BACKGROUND PWC
!                       - BACKGROUND CLOUD LIQUIED WATER
!                       - BACKGROUND 10M U COMPONENT
!                       - BACKGROUND 10M V COMPONENT
!                       - 1D VAR ADJUSTED 2M SPECIFIC HUMIDITY
!                       - 1D VAR ADJUSTED PWC
!                       - 1D VAR ADJUSTED CLOUD LIQUIED WATER
!                       - 1D VAR ADJUSTED 10M U WIND SPEED
!                       - SSM/I INDEPENDENT ESTIMATED 2M Q
!                       - SSM/I INDEPENDENT ESTIMATED PWC
!                       - SSM/I INDEPENDENT ESTIMATED CL. LIQ. WATER
!                       - SSM/I INDEPENDENT ESTIMATED 10M WIND SPEED

          IPONIT1D = IOFFSET + NCM11DSS - 1
          PHEADER(IPONIT1D+NCM1BPS )= RMDI
          PHEADER(IPONIT1D+NCM1BSTS)= RMDI
          PHEADER(IPONIT1D+NCM1B2TS)= RMDI
          PHEADER(IPONIT1D+NCM1B2QS)= RMDI
          PHEADER(IPONIT1D+NCM1BPWS)= RMDI
          PHEADER(IPONIT1D+NCM1BCLS)= RMDI
          PHEADER(IPONIT1D+NCM1BSUS)= RMDI
          PHEADER(IPONIT1D+NCM1BSVS)= RMDI
          PHEADER(IPONIT1D+NCM1A2QS)= RMDI
          PHEADER(IPONIT1D+NCM1APWS)= RMDI
          PHEADER(IPONIT1D+NCM1ACLS)= RMDI
          PHEADER(IPONIT1D+NCM1ASWS)= RMDI
          PHEADER(IPONIT1D+NCMSIPWS)= RMDI
          PHEADER(IPONIT1D+NCMSICLS)= RMDI
          PHEADER(IPONIT1D+NCMSISWS)= RMDI

!*          2.2.7.14    1D VAR LEVELS X 7 VARIABLES:
!                       1. P
!                       2. T (BACKGROUND)
!                       3. T (1D VAR ADJUSTED)
!                       4. Q (BACKGROUND)
!                       5. Q (1D VAR ADJUSTED)
!                       6. CLOUD LIQUIED WATER (BACKGROUND)
!                       7. CLOUD LIQUIED WATER (1D VAR ADJUSTED)

          IPONIT1D = IOFFSET + NCM11DLS - 1
          DO JLEV = 1 , NO1DVLVS
            ILEV = JLEV - 1
            PHEADER(IPONIT1D+NCM1DVPS+ILEV*NO1DVVAS)= RMDI
            PHEADER(IPONIT1D+NCM1DVBT+ILEV*NO1DVVAS)= RMDI
            PHEADER(IPONIT1D+NCM1DVAT+ILEV*NO1DVVAS)= RMDI
            PHEADER(IPONIT1D+NCM1DVBQ+ILEV*NO1DVVAS)= RMDI
            PHEADER(IPONIT1D+NCM1DVAQ+ILEV*NO1DVVAS)= RMDI
            PHEADER(IPONIT1D+NCM1DVBC+ILEV*NO1DVVAS)= RMDI
            PHEADER(IPONIT1D+NCM1DVAC+ILEV*NO1DVVAS)= RMDI
          ENDDO

!*          2.2.7.15    MODEL PROFILE

          IF(LMODPRF.AND.LMPSATEM)         THEN
            LLDOIT = .TRUE.
          ENDIF

!*          2.2.8       SATEM (HIGH RES. TOVS)

        ELSEIF(KCDTYP.EQ.NGTHR2.OR.
     &   KCDTYP.EQ.NGTHR1    )       THEN

!*          2.2.8.1     SOLAR ELEVATION

          PHEADER(IOFFSET+NCMSOE ) = RMDI

!*          2.2.8.2     SATELLITE CHANNEL(S) USED IN COMPUTATION

          PHEADER(IOFFSET+NCMCHU ) = RMDI

!*          2.2.8.3     SATELLITE DATA PROCESSING TECHNIQUE USED

          PHEADER(IOFFSET+NCMDPT ) = RMDI

!*          2.2.8.4     SATELLITE LOCATION COUNTER

          PHEADER(IOFFSET+NCMSLC ) = RMDI

!*          2.2.8.5     VERTICAL SIGNIFICANCE 1

          PHEADER(IOFFSET+NCMVS1 ) = RMDI

!*          2.2.8.6     OZON

          PHEADER(IOFFSET+NCMOZO ) = RMDI

!*          2.2.8.7     VERTICAL SIGNIFICANCE 2

          PHEADER(IOFFSET+NCMVS2 ) = RMDI

!*          2.2.8.8     PRESSURE 1

          PHEADER(IOFFSET+NCMPP1 ) = RMDI

!*          2.2.8.9     CLOUD COVER

          PHEADER(IOFFSET+NCMCLC ) = RMDI

!*          2.2.8.10    VERTICAL SIGNIFICANCE 3

          PHEADER(IOFFSET+NCMVS3 ) = RMDI

!*          2.2.8.11    LAND/SEA QUALIFIER

          PHEADER(IOFFSET+NCMLSQ ) = RMDI

!*          2.2.8.12    HEIGHT OF LAND SURFACE

          PHEADER(IOFFSET+NCMHLS ) = RMDI

!*          2.2.8.13    SKIN TEMPERATURE

          PHEADER(IOFFSET+NCMSKT ) = RMDI

!*          2.2.8.14    PRESSURE 2

          PHEADER(IOFFSET+NCMPP2 ) = RMDI

!*          2.2.8.15    VERTICAL SIGNIFICANCE 4

          PHEADER(IOFFSET+NCMVS4 ) = RMDI

!*          2.2.8.16    1D VAR ITERRATION NUMBER

          PHEADER(IOFFSET+NCM1DIT) = RMDI

!*          2.2.8.17    1D VAR ERROR(S)

          PHEADER(IOFFSET+NCM1DER) = RMDI

!*          2.2.8.18    1D VAR SATELLITE CHANNEL(S) USED

          PHEADER(IOFFSET+NCM1DCU )= RMDI
          PHEADER(IOFFSET+NCM1DCU1)= RMDI

!*          2.2.8.19    PRESAT SUMMARY FLAGS

          PHEADER(IOFFSET+NCM1DPF) = RMDI

!*          2.2.8.20    1D VAR NO. OF ITERATIONS FOR CONVERGENCE

          PHEADER(IOFFSET+NCM11DIN)= RMDI

!*          2.2.8.21    1D VAR FAILURE INDICATOR

          PHEADER(IOFFSET+NCM11DFI)= RMDI
!                         1. BACKGROUND SURFACE PRESSURE
!                         2. 1D VAR ADJUSTED SURFACE PRESSURE
!                         3. BACKGROUND SKIN TEMPERATURE
!                         4. 1D VAR ADJUSTED SKIN TEMPERATURE
!                         5. BACKGROUND 2M TEMPERATURE
!                         6. 1D VAR ADJUSTED 2M TEMPERATURE
!                         7. BACKGROUND 2M SEPCIFIC HUMIDITY
!                         8. 1D VAR ADJUSTED 2M SEPCIFIC HUMIDITY
!                         9. BACKGROUND MICROWAVE SUR. EMISS.
!                        10. 1D VAR ADJUSTED MICROWAVE SUR. EMISS.
!                        11. BACKGROUND TOTOAL COLUMN OZONE
!                        12. 1D VAR ADJUSTED TOTOAL COLUMN OZONE
!                        13. BACKGROUND CLOUD TOP PRESSURE
!                        14. 1D VAR ADJUSTED CLOUD TOP PRESSURE
!                        15. BACKGROUND CLOUD AMOUNT
!                        16. 1D VAR ADJUSTED CLOUD AMOUNT

          IPONIT1D = IOFFSET + NCM11DS - 1
          PHEADER(IPONIT1D+NCM1DBP ) = RMDI
          PHEADER(IPONIT1D+NCM1DAP ) = RMDI
          PHEADER(IPONIT1D+NCM1DBST) = RMDI
          PHEADER(IPONIT1D+NCM1DAST) = RMDI
          PHEADER(IPONIT1D+NCM1DB2T) = RMDI
          PHEADER(IPONIT1D+NCM1DA2T) = RMDI
          PHEADER(IPONIT1D+NCM1DB2Q) = RMDI
          PHEADER(IPONIT1D+NCM1DA2Q) = RMDI
          PHEADER(IPONIT1D+NCM1DBME) = RMDI
          PHEADER(IPONIT1D+NCM1DAME) = RMDI
          PHEADER(IPONIT1D+NCM1DBTO) = RMDI
          PHEADER(IPONIT1D+NCM1DATO) = RMDI
          PHEADER(IPONIT1D+NCM1DBCP) = RMDI
          PHEADER(IPONIT1D+NCM1DACP) = RMDI
          PHEADER(IPONIT1D+NCM1DBCA) = RMDI
          PHEADER(IPONIT1D+NCM1DACA) = RMDI

!*          2.2.8.23    1D VAR LEVELS X 5 VARIABLES(1. P
!                                                   2. T
!                                                   3. T
!                                                   4. Q
!                                                   5. Q)

          IPONIT1D = IOFFSET + NCM11DL - 1
          DO JLEV = 1 , NO1DVLV  
            ILEV = JLEV - 1

            IPPPOIN = NCM1DVP + ILEV*NO1DVVA
            PHEADER(IPONIT1D+IPPPOIN) = RMDI

            IPPPOIN = NCM1DVT1+ ILEV*NO1DVVA
            PHEADER(IPONIT1D+IPPPOIN) = RMDI

            IPPPOIN = NCM1DVT2+ ILEV*NO1DVVA
            PHEADER(IPONIT1D+IPPPOIN) = RMDI

            IPPPOIN = NCM1DVQ1+ ILEV*NO1DVVA
            PHEADER(IPONIT1D+IPPPOIN) = RMDI

            IPPPOIN = NCM1DVQ2+ ILEV*NO1DVVA
            PHEADER(IPONIT1D+IPPPOIN) = RMDI

          ENDDO

!*          2.2.8.24    MODEL PROFILE


          IF(LMODPRF.AND.LMPSATEM)         THEN
            LLDOIT = .TRUE.
          ENDIF

!*          2.2.9       SATEM/LOW RES. TOVS

        ELSE

!*          2.2.9.1     MODEL PROFILE

          IF(LMODPRF.AND.LMPSATEM)         THEN
            LLDOIT = .TRUE.
          ENDIF
        ENDIF

!*          2.2.10      PAOB

      ELSEIF(KOBTYP.EQ.NPAOB )       THEN

!*          2.2.10.1    MODEL PROFILE

        IF(LMODPRF.AND.LMPPAOB )         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.11      SCATTEROMETR

      ELSEIF(KOBTYP.EQ.NSCATT)       THEN

!*          2.2.11.1    SATELLITE TRACK

        PHEADER(IOFFSET+NCMSCSAT ) = RMDI

!*          2.2.11.2    MODEL PROFILE

        IF(LMODPRF.AND.LMPSCAT )         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.12      RAW RADIANCE

      ELSEIF(KOBTYP.EQ.NRARAD)       THEN

!*          2.2.12.1    MODEL PROFILE

        IF(LMODPRF.AND.LMPSYNOP)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.13      UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEAD'')')
        WRITE(NOUT,'('' OBS. TYPE NOT KNOWN:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF

!*          2.2.14      COMMON OPTIOANL PART FOR ALL TYPES


!*          2.2.14.1    MODEL PROFILE

      IF(LLDOIT)         THEN
        IPOINTMP = IOFFSET + NCMMOPR(KCDSQNO,KOTSQNO) - 1

!*          2.2.14.2    SURFACE VATRIABLES

        DO JMS = 1 , NOMODSV
          PHEADER(IPOINTMP+JMS) = RMDI
        ENDDO

!*          2.2.14.3    UPPERAIR VATRIABLES

        IPOINTMP = IPOINTMP + NOMODSV
        DO JMU = 1 , NOMODUV*NOMODSV
          PHEADER(IPOINTMP+JMU) = RMDI
        ENDDO
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE GETHEAD
