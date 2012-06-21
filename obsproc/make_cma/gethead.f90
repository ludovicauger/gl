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


      USE YOMCMA   , ONLY : NMXHEL   ,NO1DVLV  ,NO1DVVA  ,NO1DVLVA ,
     &            NO1DVLVS ,NO1DVVAS ,NOMODUV  ,NOMODSV  ,LMODPRF  ,
     &            LMPSYNOP ,LMPAIREP ,LMPSATOB ,LMPDRIBU ,LMPTEMP  ,
     &            LMPPILOT ,LMPSATEM ,LMPPAOB  ,LMPSCAT  ,
     &            LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,
     &                      LTOBICO  ,
     &            LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,
     &            LATOVOH  ,LATPASS  ,LAT1DVA  ,LAT1DSL  ,LAT1DUL  ,
     &                      LATBICO
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,EPSMAC
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NGTHRB   ,NGTHR1   ,
     &            NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,NRARAD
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
     &            NCM11DS  ,NCM1DBP  ,NCM1DAP  ,NCM1DBST ,NCM1DAST
       USE YOMCMHDR , ONLY :
     &            NCM1DB2T ,NCM1DA2T ,NCM1DB2Q ,NCM1DA2Q ,NCM1DBME ,
     &            NCM1DAME ,NCM1DBTO ,NCM1DATO ,NCM1DBCP ,NCM1DACP ,
     &            NCM1DBCA ,NCM1DACA ,NCM11DL  ,NCM1BCP1 ,NCM1BCP2 ,
     &            NCM1BCP3 ,NCM1BCP4 ,NCM1BCP5 ,NCM1BCP6 ,NCM1BCP7 ,
     &            NCM1BCP8 ,NCM1BCP9 ,NCM1BCP10,NCM1BCP11,NCM1BCP12,
     &            NCM1BCP13,NCM1BCP14,NCM1BCP15,NCM1BCP16,
     &            NCMSSIA  ,
     &            NCMSCLA  ,NCMFOVA  ,NCMSTHA  ,NCMSAZA  ,NCMSABA  ,
     &            NCMSOZA  ,NCMSOBA  ,NCMCLCA  ,NCMVS3A  ,NCMLSQA  ,
     &            NCMHLSA  ,NCMSKTA  ,NCMPP2A  ,NCMVS4A  ,NCM1DITA ,
     &            NCM1DERA ,NCM1DCUA ,NCM1DCU1A,NCM1DPFA ,NCM11DINA,
     &            NCM11DFIA,NCM11DSA ,NCM1DBPA ,NCM1DAPA ,NCM1DBSTA,
     &            NCM1DASTA,NCM1DB2TA,NCM1DA2TA,NCM1DB2QA,NCM1DA2QA,
     &            NCM1DBMEA,NCM1DAMEA,NCM1DBTOA,NCM1DATOA,NCM1DBCPA,
     &            NCM1DACPA,NCM1DBCAA,NCM1DACAA,NCM11DLA ,NCM1BCP1A,
     &            NCM1BCP2A,NCM1BCP3A,NCM1BCP4A,NCM1BCP5A,NCM1BCP6A,
     &            NCM1BCP7A,NCM1BCP8A,
     &            NCM1BCP9A,NCM1BCP10A,NCM1BCP11A,NCM1BCP12A,
     &            NCM1BCP13A,NCM1BCP14A,NCM1BCP15A,NCM1BCP16A
       USE YOMCMHDR , ONLY :
     &            NCMSCSAT ,NCMSCCNO ,NCMSCPFL ,NCMORNO  ,NCMSLNO  ,
     &            NCMPNAS  ,NCMTOS   ,NCMVSG   ,NCME1LA  ,NCME1LO  ,
     &            NCME1TQ  ,NCME1DA  ,NCME1TI  ,NCME1TS  ,NCME1VS  ,
     &            NCME1BT1 ,NCME1BT2 ,NCME2LA  ,NCME2LO  ,NCME2TQ  ,
     &            NCME2DA  ,NCME2TI  ,NCME2TS  ,NCME2VS  ,NCME2BT1 ,
     &            NCME2BT2 ,NCME3LA  ,NCME3LO  ,NCME3TQ  ,NCME3DA  ,
     &            NCME3TI  ,NCME3TS  ,NCME3VS  ,NCME3BT1 ,NCME3BT2 ,
     &            NCM11DSS ,NCM11DLS ,NCMSSMST ,NCM1DSTQ ,NCM1DNIT ,
     &            NCM1DFIN ,NCMIES   ,NCMSSISI ,NCM1DERR ,NCMSSERR ,
     &            NCM1DREP ,NCM1DREW ,NCM1DREC ,NCMIEREP ,NCMIEREW ,
     &            NCMIEREC ,NCM1BPS  ,NCM1BSTS ,NCM1B2TS ,NCM1B2QS ,
     &            NCM1BPWS ,NCM1BCLS ,NCM1BSUS ,NCM1BSVS ,NCM1A2QS ,
     &            NCM1APWS ,NCM1ACLS ,NCM1ASWS ,NCMSIPWS ,NCMSICLS ,
     &            NCMSISWS ,NCMZAN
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

!*          2.1.7       SATEM (SATEM/LOW RES.TOVS/HIGH RES.TOVS/SSMI/
!                              TRMM)

      ELSEIF(KOBTYP.EQ.NSATEM)       THEN

!*          2.1.7.1     HIGH RES. TOVS

        IF(KCDTYP.EQ.NGTHR2.OR.
     &   KCDTYP.EQ.NGTHR1    )       THEN

!*          2.1.7.2     LEVEL-1C RADIANCES

        ELSEIF(KCDTYP.EQ.NGTHRB)      THEN

!*          2.1.7.3     SSMI/TRMM

        ELSEIF(KCDTYP.EQ.NSSMI )      THEN

!*          2.1.7.4     SATEM/LOW RES.TOVS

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

!*          2.2.7       SATEM

      ELSEIF(KOBTYP.EQ.NSATEM)       THEN

!*          2.2.7.1     SSMI/TRMM

        IF(KCDTYP.EQ.NSSMI      )        THEN
          IF(LSSMIOH)                      THEN

!*          2.2.7.1.0   MANDATORY PARAMETERS
!                        1.     ORBIT NO.
!                        2.     SCAN LINE NO.
!                        3.     POSITION NUMBER ALONG SCAN
!                        4.     TYPE OF SURFACE
!                        5.     VERTICAL SIGNIFICANCE
!                        6.     VERTICAL SIGNIFICANCE

            PHEADER(IOFFSET+NCMORNO) = RMDI
            PHEADER(IOFFSET+NCMSLNO) = RMDI
            PHEADER(IOFFSET+NCMPNAS) = RMDI
            PHEADER(IOFFSET+NCMTOS ) = RMDI
            PHEADER(IOFFSET+NCMVSG ) = RMDI
            PHEADER(IOFFSET+NCMZAN ) = RMDI

!*          2.2.7.1.1   PASSED ON PARAMETERS
!                        1.     ORBIT NO.
!                        2.     SCAN LINE NO.
!                        3.     POSITION NUMBER ALONG SCAN
!                        4.     TYPE OF SURFACE
!                        5.     VERTICAL SIGNIFICANCE
!                        6.-14. FIRST EXTRA POINT/TIME PARAMETERS
!                       15.-23. SECOND EXTRA POINT/TIME PARAMETERS
!                       23.-32. THIRD EXTRA POINT/TIME PARAMETERS

            IF(LSSPASS)                 THEN
              PHEADER(IOFFSET+NCME1LA) = RMDI
              PHEADER(IOFFSET+NCME1LO) = RMDI
              PHEADER(IOFFSET+NCME1TQ) = RMDI
              PHEADER(IOFFSET+NCME1DA) = RMDI
              PHEADER(IOFFSET+NCME1TI) = RMDI
              PHEADER(IOFFSET+NCME1TS) = RMDI
              PHEADER(IOFFSET+NCME1VS) = RMDI
              PHEADER(IOFFSET+NCME1BT1)= RMDI
              PHEADER(IOFFSET+NCME1BT2)= RMDI
              PHEADER(IOFFSET+NCME2LA) = RMDI
              PHEADER(IOFFSET+NCME2LO) = RMDI
              PHEADER(IOFFSET+NCME2TQ) = RMDI
              PHEADER(IOFFSET+NCME2DA) = RMDI
              PHEADER(IOFFSET+NCME2TI) = RMDI
              PHEADER(IOFFSET+NCME2TS) = RMDI
              PHEADER(IOFFSET+NCME2VS) = RMDI
              PHEADER(IOFFSET+NCME2BT1)= RMDI
              PHEADER(IOFFSET+NCME2BT2)= RMDI
              PHEADER(IOFFSET+NCME3LA) = RMDI
              PHEADER(IOFFSET+NCME3LO) = RMDI
              PHEADER(IOFFSET+NCME3TQ) = RMDI
              PHEADER(IOFFSET+NCME3DA) = RMDI
              PHEADER(IOFFSET+NCME3TI) = RMDI
              PHEADER(IOFFSET+NCME3TS) = RMDI
              PHEADER(IOFFSET+NCME3VS) = RMDI
              PHEADER(IOFFSET+NCME3BT1)= RMDI
              PHEADER(IOFFSET+NCME3BT2)= RMDI
            ENDIF

!*          2.2.7.1.2   1D VAR SSMI/TRMM RELATED PARAMETERS
!                        1. SSMI/TRMM SURFACE TYPE
!                        2. 1D VAR SURFACE TYPE QC
!                        3. 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                        4. 1D VAR FAILURE INDICATOR
!                        5. 1D VAR ESTIMATE OF SCATTERING
!                        6. SSMI/TRMM INDEPENDENT SCATTERING INDEX
!                        7. 1D VAR ESTIMATE OF RAIN RATE      
!                        8. SSMI/TRMM INDEPENDENT ESTIMATE OF RAIN RATE
!                        9. 1D VAR RETRIEVED ERROR FOR TPW
!                       10. 1D VAR RETRIEVED ERROR FOR WIND SPEED
!                       11. 1D VAR RETRIEVED ERROR FOR CLOUD LIQUIED
!                           WATER PATH
!                       12. INDEPENDENT ESTIMATE OF ERROR FOR TPW
!                       13. INDEPENDENT ESTIMATE OF ERROR FOR WIND
!                           SPEED
!                       14. INDEPENDENT ESTIMATE OF ERROR FOR CLOUD
!                           LIQUIED WATER PATH

            IF(LSS1DVA)               THEN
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
            ENDIF

!*          2.2.7.1.3   1D VAR SINGLE LEVEL VARIABLES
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

            IF(LSS1DSL)               THEN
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
            ENDIF

!*          2.2.7.1.4   1D VAR LEVELS X 7 VARIABLES:
!                       1. P
!                       2. T (BACKGROUND)
!                       3. T (1D VAR ADJUSTED)
!                       4. Q (BACKGROUND)
!                       5. Q (1D VAR ADJUSTED)
!                       6. CLOUD LIQUIED WATER (BACKGROUND)
!                       7. CLOUD LIQUIED WATER (1D VAR ADJUSTED)

            IF(LSS1DUL)               THEN
              IPONIT1D = IOFFSET + NCM11DLS - 1
              DO JLEV = 1 , NO1DVLVS
                ILEV = JLEV - 1
!                 PHEADER(IPONIT1D+NCM1DVPS+ILEV*NO1DVVAS)= RMDI
!                 PHEADER(IPONIT1D+NCM1DVBT+ILEV*NO1DVVAS)= RMDI
!                 PHEADER(IPONIT1D+NCM1DVAT+ILEV*NO1DVVAS)= RMDI
!                 PHEADER(IPONIT1D+NCM1DVBQ+ILEV*NO1DVVAS)= RMDI
!                 PHEADER(IPONIT1D+NCM1DVAQ+ILEV*NO1DVVAS)= RMDI
!                 PHEADER(IPONIT1D+NCM1DVBC+ILEV*NO1DVVAS)= RMDI
!                 PHEADER(IPONIT1D+NCM1DVAC+ILEV*NO1DVVAS)= RMDI
                DO JVAR = 1 , NO1DVLVS
                  IPPPOIN = JVAR + ILEV*NO1DVVAS
                  PHEADER(IPONIT1D+IPPPOIN)= RMDI
                ENDDO
              ENDDO
            ENDIF

!*          2.2.7.1.5   MODEL PROFILE

            IF(LMODPRF.AND.LMPSATEM)         THEN
              LLDOIT = .TRUE.
            ENDIF
          ENDIF

!*          2.2.7.2     SATEM (HIGH RES. TOVS)

        ELSEIF(KCDTYP.EQ.NGTHR2.OR.
     &   KCDTYP.EQ.NGTHR1    )       THEN
          IF(LTOVSOH)                         THEN

!*          2.2.7.2.1   PASSED ON PAREMETERS
!                        1. SOLAR ELEVATION
!                        2. SATELLITE CHANNEL(S) USED IN COMPUTATION
!                        3. SATELLITE DATA PROCESSING TECHNIQUE USED
!                        4. SATELLITE LOCATION COUNTER
!                        5. VERTICAL SIGNIFICANCE 1
!                        6. OZON
!                        7. VERTICAL SIGNIFICANCE 2
!                        8. PRESSURE 1
!                        9. CLOUD COVER
!                       10. VERTICAL SIGNIFICANCE 3
!                       11. LAND/SEA QUALIFIER
!                       12. HEIGHT OF LAND SURFACE
!                       13. SKIN TEMPERATURE
!                       14. PRESSURE 2
!                       15. VERTICAL SIGNIFICANCE 4

            IF(LTOPASS)                         THEN
              PHEADER(IOFFSET+NCMSOE ) = RMDI
              PHEADER(IOFFSET+NCMCHU ) = RMDI
              PHEADER(IOFFSET+NCMDPT ) = RMDI
              PHEADER(IOFFSET+NCMSLC ) = RMDI
              PHEADER(IOFFSET+NCMVS1 ) = RMDI
              PHEADER(IOFFSET+NCMOZO ) = RMDI
              PHEADER(IOFFSET+NCMVS2 ) = RMDI
              PHEADER(IOFFSET+NCMPP1 ) = RMDI
              PHEADER(IOFFSET+NCMCLC ) = RMDI
              PHEADER(IOFFSET+NCMVS3 ) = RMDI
              PHEADER(IOFFSET+NCMLSQ ) = RMDI
              PHEADER(IOFFSET+NCMHLS ) = RMDI
              PHEADER(IOFFSET+NCMSKT ) = RMDI
              PHEADER(IOFFSET+NCMPP2 ) = RMDI
              PHEADER(IOFFSET+NCMVS4 ) = RMDI
            ENDIF

!*          2.2.7.2.3   1D VAR RELATED PARAMETERS
!                        1.      1D VAR ITERRATION NUMBER
!                        2.      1D VAR ERROR(S)
!                        3.- 4.  1D VAR SATELLITE CHANNEL(S) USED
!                        5.       PRESAT SUMMARY FLAGS
!                        6.      1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                        7.      1D VAR FAILURE INDICATOR

            IF(LTO1DVA)                         THEN
              PHEADER(IOFFSET+NCM1DIT) = RMDI
              PHEADER(IOFFSET+NCM1DER) = RMDI
              PHEADER(IOFFSET+NCM1DCU )= RMDI
              PHEADER(IOFFSET+NCM1DCU1)= RMDI
              PHEADER(IOFFSET+NCM1DPF) = RMDI
              PHEADER(IOFFSET+NCM11DIN)= RMDI
              PHEADER(IOFFSET+NCM11DFI)= RMDI
            ENDIF

!*          2.2.7.2.4   1D VAR SINGLE LEVEL VALUES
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

            IF(LTO1DSL)                         THEN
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
            ENDIF

!*          2.2.7.2.5   1D VAR LEVELS X 5 VARIABLES(1. P
!                                                   2. T
!                                                   3. T
!                                                   4. Q
!                                                   5. Q
!                                                   6. O
!                                                   7. O)

            IF(LTO1DUL)                         THEN
              IPONIT1D = IOFFSET + NCM11DL - 1
              DO JLEV = 1 , NO1DVLV  
                ILEV = JLEV - 1

!                 IPPPOIN = NCM1DVP + ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVT1+ ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVT2+ ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVQ1+ ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVQ2+ ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVO1+ ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVO2+ ILEV*NO1DVVA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI
                DO JVAR = 1 , NO1DVVA  
                  IPPPOIN = JVAR + ILEV*NO1DVVA
                  PHEADER(IPONIT1D+IPPPOIN) = RMDI
                ENDDO

              ENDDO
            ENDIF

!*          2.2.7.2.6   BIAS SECTION

            IF(LTOBICO)                         THEN
              PHEADER(IOFFSET+NCM1BCP1) = RMDI
              PHEADER(IOFFSET+NCM1BCP2) = RMDI
              PHEADER(IOFFSET+NCM1BCP3) = RMDI
              PHEADER(IOFFSET+NCM1BCP4) = RMDI
              PHEADER(IOFFSET+NCM1BCP5) = RMDI
              PHEADER(IOFFSET+NCM1BCP6) = RMDI
              PHEADER(IOFFSET+NCM1BCP7) = RMDI
              PHEADER(IOFFSET+NCM1BCP8) = RMDI
              PHEADER(IOFFSET+NCM1BCP9) = RMDI
              PHEADER(IOFFSET+NCM1BCP10) = RMDI
              PHEADER(IOFFSET+NCM1BCP11) = RMDI
              PHEADER(IOFFSET+NCM1BCP12) = RMDI
              PHEADER(IOFFSET+NCM1BCP13) = RMDI
              PHEADER(IOFFSET+NCM1BCP14) = RMDI
              PHEADER(IOFFSET+NCM1BCP15) = RMDI
              PHEADER(IOFFSET+NCM1BCP16) = RMDI
            ENDIF

!*          2.2.7.2.7   MODEL PROFILE


            IF(LMODPRF.AND.LMPSATEM)         THEN
              LLDOIT = .TRUE.
            ENDIF
          ENDIF

!*          2.2.9       SATEM (LEVEL-1C RADIANCES)

        ELSEIF(KCDTYP.EQ.NGTHRB)           THEN
          IF(LATOVOH)                         THEN

!*          2.2.9.1     PASSED ON PAREMETERS
!                        1. SATELLITE SENSOR INDICATOR
!                        2. SCAN LINE NUMBER                        
!                        3. FIELD OF VIEW                             
!                        4. STATION HEIGHT            
!                        5. SATELLITE ZENITH ANGLE 
!                        6. SATELLITE BEARING
!                        7. SOLAR ZENITH ANGLE     
!                        8. SOLAR BEARING 
!                        9. CLOUD COVER
!                       10. VERTICAL SIGNIFICANCE 3
!                       11. LAND/SEA QUALIFIER
!                       12. HEIGHT OF LAND SURFACE
!                       13. SKIN TEMPERATURE
!                       14. PRESSURE 2
!                       15. VERTICAL SIGNIFICANCE 4

            IF(LATPASS)                         THEN
              PHEADER(IOFFSET+NCMSSIA ) = RMDI
              PHEADER(IOFFSET+NCMSCLA ) = RMDI
              PHEADER(IOFFSET+NCMFOVA ) = RMDI
              PHEADER(IOFFSET+NCMSTHA ) = RMDI
              PHEADER(IOFFSET+NCMSAZA ) = RMDI
              PHEADER(IOFFSET+NCMSABA ) = RMDI
              PHEADER(IOFFSET+NCMSOZA ) = RMDI
              PHEADER(IOFFSET+NCMSOBA ) = RMDI
              PHEADER(IOFFSET+NCMCLCA ) = RMDI
              PHEADER(IOFFSET+NCMVS3A ) = RMDI
              PHEADER(IOFFSET+NCMLSQA ) = RMDI
              PHEADER(IOFFSET+NCMHLSA ) = RMDI
              PHEADER(IOFFSET+NCMSKTA ) = RMDI
              PHEADER(IOFFSET+NCMPP2A ) = RMDI
              PHEADER(IOFFSET+NCMVS4A ) = RMDI
            ENDIF

!*          2.2.9.2     1D VAR RELATED PARAMETERS
!                        1.     1D VAR ITERRATION NUMBER
!                        2.     1D VAR ERROR(S)
!                        3.- 4. 1D VAR SATELLITE CHANNEL(S) USED
!                        5.     PRESAT SUMMARY FLAGS
!                        6.     1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                        7.     1D VAR FAILURE INDICATOR

            IF(LAT1DVA)                         THEN
              PHEADER(IOFFSET+NCM1DITA) = RMDI
              PHEADER(IOFFSET+NCM1DERA) = RMDI
              PHEADER(IOFFSET+NCM1DCUA )= RMDI
              PHEADER(IOFFSET+NCM1DCU1A)= RMDI
              PHEADER(IOFFSET+NCM1DPFA) = RMDI
              PHEADER(IOFFSET+NCM11DINA)= RMDI
              PHEADER(IOFFSET+NCM11DFIA)= RMDI
            ENDIF

!*          2.2.9.3     1D VAR SINGLE LEVEL VALUES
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

            IF(LAT1DSL)                         THEN
              IPONIT1D = IOFFSET + NCM11DSA - 1
              PHEADER(IPONIT1D+NCM1DBPA ) = RMDI
              PHEADER(IPONIT1D+NCM1DAPA ) = RMDI
              PHEADER(IPONIT1D+NCM1DBSTA) = RMDI
              PHEADER(IPONIT1D+NCM1DASTA) = RMDI
              PHEADER(IPONIT1D+NCM1DB2TA) = RMDI
              PHEADER(IPONIT1D+NCM1DA2TA) = RMDI
              PHEADER(IPONIT1D+NCM1DB2QA) = RMDI
              PHEADER(IPONIT1D+NCM1DA2QA) = RMDI
              PHEADER(IPONIT1D+NCM1DBMEA) = RMDI
              PHEADER(IPONIT1D+NCM1DAMEA) = RMDI
              PHEADER(IPONIT1D+NCM1DBTOA) = RMDI
              PHEADER(IPONIT1D+NCM1DATOA) = RMDI
              PHEADER(IPONIT1D+NCM1DBCPA) = RMDI
              PHEADER(IPONIT1D+NCM1DACPA) = RMDI
              PHEADER(IPONIT1D+NCM1DBCAA) = RMDI
              PHEADER(IPONIT1D+NCM1DACAA) = RMDI
            ENDIF

!*          2.2.9.4     1D VAR LEVELS X 5 VARIABLES(1. P
!                                                   2. T
!                                                   3. T
!                                                   4. Q
!                                                   5. Q)

            IF(LAT1DUL)                         THEN
              IPONIT1D = IOFFSET + NCM11DLA - 1
              DO JLEV = 1 , NO1DVLVA  
                ILEV = JLEV - 1

!                 IPPPOIN = NCM1DVPA + ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVT1A+ ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVT2A+ ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVQ1A+ ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVQ2A+ ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVO2A+ ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI

!                 IPPPOIN = NCM1DVO2A+ ILEV*NO1DVVAA
!                 PHEADER(IPONIT1D+IPPPOIN) = RMDI
                DO JVAR = 1 , NO1DVLVA 
                  IPPPOIN = JVAR + ILEV*NO1DVLVA
                  PHEADER(IPONIT1D+IPPPOIN) = RMDI
                ENDDO

              ENDDO
            ENDIF

!*          2.2.9.2.5   BIAS SECTION

            IF(LATBICO)                         THEN
              PHEADER(IOFFSET+NCM1BCP1A) = RMDI
              PHEADER(IOFFSET+NCM1BCP2A) = RMDI
              PHEADER(IOFFSET+NCM1BCP3A) = RMDI
              PHEADER(IOFFSET+NCM1BCP4A) = RMDI
              PHEADER(IOFFSET+NCM1BCP5A) = RMDI
              PHEADER(IOFFSET+NCM1BCP6A) = RMDI
              PHEADER(IOFFSET+NCM1BCP7A) = RMDI
              PHEADER(IOFFSET+NCM1BCP8A) = RMDI
              PHEADER(IOFFSET+NCM1BCP9A) = RMDI
              PHEADER(IOFFSET+NCM1BCP10A) = RMDI
              PHEADER(IOFFSET+NCM1BCP11A) = RMDI
              PHEADER(IOFFSET+NCM1BCP12A) = RMDI
              PHEADER(IOFFSET+NCM1BCP13A) = RMDI
              PHEADER(IOFFSET+NCM1BCP14A) = RMDI
              PHEADER(IOFFSET+NCM1BCP15A) = RMDI
              PHEADER(IOFFSET+NCM1BCP16A) = RMDI
            ENDIF

!*          2.2.9.6     MODEL PROFILE

            IF(LMODPRF.AND.LMPSATEM)         THEN
              LLDOIT = .TRUE.
            ENDIF
          ENDIF

!*          2.2.10      SATEM/LOW RES. TOVS

        ELSE

!*          2.2.10.1    MODEL PROFILE

          IF(LMODPRF.AND.LMPSATEM)         THEN
            LLDOIT = .TRUE.
          ENDIF
        ENDIF

!*          2.2.11      PAOB

      ELSEIF(KOBTYP.EQ.NPAOB )       THEN

!*          2.2.11.1    MODEL PROFILE

        IF(LMODPRF.AND.LMPPAOB )         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.12      SCATTEROMETR

      ELSEIF(KOBTYP.EQ.NSCATT)       THEN

!*          2.2.12.1    SATELLITE TRACK

        PHEADER(IOFFSET+NCMSCSAT ) = RMDI

!*          2.2.12.2    MODEL PROFILE

        IF(LMODPRF.AND.LMPSCAT )         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.13      RAW RADIANCE

      ELSEIF(KOBTYP.EQ.NRARAD)       THEN

!*          2.2.13.1    MODEL PROFILE

        IF(LMODPRF.AND.LMPSYNOP)         THEN
          LLDOIT = .TRUE.
        ENDIF

!*          2.2.14      UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETHEAD'')')
        WRITE(NOUT,'('' OBS. TYPE NOT KNOWN:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF

!*          2.2.15      COMMON OPTIOANL PART FOR ALL TYPES


!*          2.2.15.1    MODEL PROFILE

      IF(LLDOIT)         THEN
        IPOINTMP = IOFFSET + NCMMOPR(KCDSQNO,KOTSQNO) - 1

!*          2.2.15.2    SURFACE VATRIABLES

        DO JMS = 1 , NOMODSV
          PHEADER(IPOINTMP+JMS) = RMDI
        ENDDO

!*          2.2.15.3    UPPERAIR VATRIABLES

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
