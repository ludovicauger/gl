      SUBROUTINE SUCMAHO(KMDI)

!**** SUBROUTINE SUCMAHO - CMA HEADER (OPTIONAL PART) FORMAT

!        D. VASILJEVIC     ECMWF    30/08/1994

!**   PURPOSE
!     -------

!        SET CMA HEADER OPTIONAL PART (OBS./CODE TYPE DEPENDENT)
!     FORMAT

!**   INTERFACE
!     ---------

!        CALL SUCMAHO(KMDI)
!     WHERE:
!            KMDI = MISSING IND.

!        SUCMAHO IS CALLED BY SUCMAF

!**   METHOD
!     ------

!        CMA HEADER OPTIONAL PART (OBS./CODE TYPE DEPENDENT) FORMAT
!     IS DEFINED.

!**   EXTERNALS
!     ---------

!        SUCMAHOP - CMA OPTIONAL PART OF HEADER PACKED INFO. FORMAT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT   ,NO1DVLV  ,NO1DVVA  ,
     &            NO1DVSLV ,NO1DVLVS ,NO1DVVAS ,NO1DSLVS ,NOMODLV  ,
     &            NOMODUV  ,NOMODSV  ,LMODPRF  ,LMPSYNOP ,LMPAIREP ,
     &            LMPSATOB ,LMPDRIBU ,LMPTEMP  ,LMPPILOT ,LMPSATEM ,
     &            LMPPAOB  ,LMPSCAT  ,LMPRRAWR
      USE YOMCMHDR , ONLY : NCMOHL   ,NCMOHIL  ,NCMINS   ,NCMREV2  ,
     &            NCMMOPR  ,NCMSBCMM ,NCMSBIUP ,NCMSBDPT ,NCMSOE   ,
     &            NCMCHU   ,NCMDPT   ,NCMSLC   ,NCMVS1   ,NCMOZO   ,
     &            NCMVS2   ,NCMPP1   ,NCMCLC   ,NCMVS3   ,NCMLSQ   ,
     &            NCMHLS   ,NCMSKT   ,NCMPP2   ,NCMVS4   ,NCM1DIT  ,
     &            NCM1DER  ,NCM1DCU  ,NCM1DCU1 ,NCM1DPF  ,NCM11DIN ,
     &            NCM11DFI ,NCM11DS  ,NCM1DBP  ,NCM1DAP  ,NCM1DBST ,
     &            NCM1DAST ,NCM1DB2T ,NCM1DA2T ,NCM1DB2Q ,NCM1DA2Q ,
     &            NCM1DBME ,NCM1DAME ,NCM1DBTO ,NCM1DATO ,NCM1DBCP ,
     &            NCM1DACP ,NCM1DBCA ,NCM1DACA ,NCM11DL  ,NCM1DVP  ,
     &            NCM1DVT1 ,NCM1DVT2 ,NCM1DVQ1 ,NCM1DVQ2 ,NCMSCSAT ,
     &            NCMSCCNO ,NCMSCPFL ,NCMORNO  ,NCMSLNO  ,NCMPNAS  ,
     &            NCMTOS   ,NCMVSG   ,NCME1LA  ,NCME1LO  ,NCME1TQ  ,
     &            NCME1DA  ,NCME1TI  ,NCME1TS  ,NCME1VS  ,NCME1BT1 ,
     &            NCME1BT2 ,NCME2LA  ,NCME2LO  ,NCME2TQ  ,NCME2DA  ,
     &            NCME2TI  ,NCME2TS  ,NCME2VS  ,NCME2BT1 ,NCME2BT2 ,
     &            NCME3LA  ,NCME3LO  ,NCME3TQ  ,NCME3DA  ,NCME3TI  ,
     &            NCME3TS  ,NCME3VS  ,NCME3BT1 ,NCME3BT2 ,NCM11DSS ,
     &            NCM11DLS ,NCMSSMST ,NCM1DSTQ ,NCM1DNIT ,NCM1DFIN ,
     &            NCMIES   ,NCMSSISI ,NCM1DERR ,NCMSSERR ,NCM1DREP ,
     &            NCM1DREW ,NCM1DREC ,NCMIEREP ,NCMIEREW ,NCMIEREC ,
     &            NCM1BPS  ,NCM1BSTS ,NCM1B2TS ,NCM1B2QS ,NCM1BPWS ,
     &            NCM1BCLS ,NCM1BSUS ,NCM1BSVS ,NCM1A2QS ,NCM1APWS ,
     &            NCM1ACLS ,NCM1ASWS ,NCMSIPWS ,NCMSICLS ,NCMSISWS ,
     &            NCM1DVPS ,NCM1DVBT ,NCM1DVAT ,NCM1DVBQ ,NCM1DVAQ ,
     &            NCM1DVBC ,NCM1DVAC
      USE YOMCOCTP , ONLY : NSYNOP   ,NSYNCT   ,NAIREP   ,NAIRCT   ,
     &            NSATOB   ,NSABCT   ,NDRIBU   ,NDRICT   ,NTEMP    ,
     &            NTEMCT   ,NPILOT   ,NPILCT   ,NSATEM   ,NSAMCT   ,
     &            NPAOB    ,NPAOCT   ,NSCATT   ,NSCACT   ,NRARAD   ,
     &            NRARCT

#include "implic.h"
!*

!        0.        PREST
!                  -----

      DO JSET1 = 1 , NMXOTP
        DO JSET2 = 1 , NMXOCT
          NCMOHL (JSET2,JSET1) =  0
          NCMOHIL(JSET2,JSET1) =  0
          NCMINS (JSET2,JSET1) =  0
          NCMREV2(JSET2,JSET1) =  0
          NCMMOPR(JSET2,JSET1) =  0
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        1.        SYNOP
!                  -----
!                  AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                  1. INSTRUMENT SPECIFICATION
!                  2. REPORT EVENTS (PART 2)


!*      1.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NSYNCT
        NCMOHL (JSET,NSYNOP) =  2
        NCMOHIL(JSET,NSYNOP) =  2
        IF(LMODPRF.AND.LMPSYNOP)    THEN
          NCMOHL(JSET,NSYNOP) =  NCMOHL(JSET,NSYNOP) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      1.1        INTEGER PART


!*      1.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NSYNCT
        NCMINS(JSET,NSYNOP) =  1
      ENDDO
 

!*      1.1.2      EVENTS

      DO JSET = 1 , NSYNCT
        NCMREV2(JSET,NSYNOP) =  2
      ENDDO

!*      1.2        REAL PART


!*      1.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NSYNCT
        NCMMOPR(JSET,NSYNOP) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.       AIREP
!                 -----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      2.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NAIRCT
        NCMOHL (JSET,NAIREP) =  2
        NCMOHIL(JSET,NAIREP) =  2
        IF(LMODPRF.AND.LMPAIREP)    THEN
          NCMOHL(JSET,NAIREP) =  NCMOHL(JSET,NAIREP) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      2.1        INTEGER PART


!*      2.1.1      INSTRUMENT SPECIFICATION WORD POSITION

      DO JSET = 1 , NAIRCT
        NCMINS(JSET,NAIREP) =  1
      ENDDO

!*      2.1.2       EVENTS

      DO JSET = 1 , NAIRCT
        NCMREV2(JSET,NAIREP) =  2
      ENDDO

!*      2.2        REAL PART


!*      2.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NAIRCT
        NCMMOPR(JSET,NAIREP) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!        3.       SATOB
!                 -----
!                 AT THE MOMENT THERE ARE 5 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)
!                 3. CLOUD MOTION COMP. METHOD
!                 4. INS. DATA USED IN PROC.
!                 5. DATA PROC. TECHNIQUE USED


!*      3.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NSABCT
        NCMOHL (JSET,NSATOB) =  5
        NCMOHIL(JSET,NSATOB) =  2
        IF(LMODPRF.AND.LMPSATOB)    THEN
          NCMOHL(JSET,NSATOB) =  NCMOHL(JSET,NSATOB) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      3.1        INTEGER PART


!*      3.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NSABCT
        NCMINS(JSET,NSATOB) =  1
      ENDDO

!*      3.1.2      EVENTS

      DO JSET = 1 , NSABCT
        NCMREV2(JSET,NSATOB) = 2
      ENDDO

!*      3.2        REAL PART


!*      3.2.1      CLOUD MOTION COMP. METHOD

      NCMSBCMM = 3

!*      3.2.2      INS. DATA USED IN PROC.

      NCMSBIUP = 4

!*      3.2.3      DATA PROC. TECHNIQUE USED

      NCMSBDPT = 5

!*      3.2.4      MODEL PROFILE (START WORD)

      DO JSET = 1 , NSABCT
        NCMMOPR(JSET,NSATOB) =  6
      ENDDO
!*
!-----------------------------------------------------------------------

!        4.       DRIBU
!                 -----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      4.0        LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NDRICT
        NCMOHL (JSET,NDRIBU) =  2
        NCMOHIL(JSET,NDRIBU) =  2
        IF(LMODPRF.AND.LMPDRIBU)    THEN
          NCMOHL(JSET,NDRIBU) =  NCMOHL(JSET,NDRIBU) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      4.1        INTEGER PART


!*      4.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NDRICT
        NCMINS(JSET,NDRIBU) = 1
      ENDDO

!*      4.1.2      EVENTS

      DO JSET = 1 , NDRICT
        NCMREV2(JSET,NDRIBU) = 2
      ENDDO

!*      4.2        REAL PART


!*      4.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NDRICT
        NCMMOPR(JSET,NDRIBU) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!        5.       TEMP
!                 ----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      5.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NTEMCT
        NCMOHL (JSET,NTEMP ) =  2
        NCMOHIL(JSET,NTEMP ) =  2
        IF(LMODPRF.AND.LMPTEMP )    THEN
          NCMOHL(JSET,NTEMP ) =  NCMOHL(JSET,NTEMP ) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      5.1        INTEGER PART


!*      5.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NTEMCT
        NCMINS(JSET,NTEMP ) = 1
      ENDDO

!*      5.1.2      EVENTS

      DO JSET = 1 , NTEMCT
        NCMREV2(JSET,NTEMP ) = 2
      ENDDO

!*      5.2        REAL PART


!*      5.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NTEMCT
        NCMMOPR(JSET,NTEMP ) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       6.        PILOT
!                 -----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)

!*      6.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NPILCT
        NCMOHL (JSET,NPILOT) =  2
        NCMOHIL(JSET,NPILOT) =  2
        IF(LMODPRF.AND.LMPPILOT)    THEN
          NCMOHL(JSET,NPILOT) =  NCMOHL(JSET,NPILOT) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      6.1        INTEGER PART


!*      6.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NPILCT
        NCMINS(JSET,NPILOT) = 1
      ENDDO

!*      6.1.2      EVENTS

      DO JSET = 1 , NPILCT
        NCMREV2(JSET,NPILOT) = 2
      ENDDO

!*      6.2        REAL PART


!*      6.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NPILCT
        NCMMOPR(JSET,NPILOT) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       7.        SATEM
!                 -----
!                 NON-RADIANCE CASE:
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      7.0       LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NSAMCT
        NCMOHL (JSET,NSATEM) =  2
        NCMOHIL(JSET,NSATEM) =  2
        IF(LMODPRF.AND.LMPSATEM)    THEN
          NCMOHL(JSET,NSATEM) =  NCMOHL(JSET,NSATEM) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      7.1       INTEGER PART


!*      7.1.1     INSTRUMENT SPECIFICATION

      DO JSET = 1 , NSAMCT
        NCMINS(JSET,NSATEM) = 1
      ENDDO

!*      7.1.2     EVENTS

      DO JSET = 1 , NSAMCT
        NCMREV2(JSET,NSATEM) = 2
      ENDDO

!*      7.2        REAL PART


!*      7.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NSAMCT
        NCMMOPR(JSET,NSATEM) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       8.        SATEM
!                 -----
!                 RADIANCE CASE:
!                 AT THE MOMENT THERE ARE 2+15+7+1DVAR(+MOD. PRF.)
!                 ENTRIES:
!                  1. INSTRUMENT SPECIFICATION
!                  2. REPORT EVENTS (PART 2)
!              3- 17. PASSED ON PARAMETERS
!             17- 23. 1D VAR RELATED PARAMETERS
!             24-147. 1D VAR RETREIVED VALUES


!*      8.0        LEN. OF OPTIONAL PART HEADER

      NCMOHL (   9,NSATEM) = 2+15+7+NO1DVSLV+NO1DVLV*NO1DVVA
      NCMOHIL(   9,NSATEM) = 2
      NCMOHL (  10,NSATEM) = 2+15+7+NO1DVSLV+NO1DVLV*NO1DVVA
      NCMOHIL(  10,NSATEM) = 2
      IF(LMODPRF.AND.LMPSATEM)    THEN
        NCMOHL(   9,NSATEM) = NCMOHL(  10,NSATEM) +
     &   NOMODSV + NOMODUV*NOMODLV
        NCMOHL(  10,NSATEM) = NCMOHL(  10,NSATEM) +
     &   NOMODSV + NOMODUV*NOMODLV
      ENDIF

!*      8.1       INTEGER PART


!*      8.1.1     INSTRUMENT SPECIFICATION

      NCMINS(    9,NSATEM) = 1
      NCMINS(   10,NSATEM) = 1

!*      8.1.2     EVENTS

      NCMREV2(   9,NSATEM) = 2
      NCMREV2(  10,NSATEM) = 2

!*      8.2        REAL PART


!*      8.2.1     PASSED ON PARAMETERS


!*      8.2.1.1   SOLAR ELEVATION

      NCMSOE   =  3

!*      8.2.1.2   SAT. CHANNEL(S) USED IN COMPUTATION

      NCMCHU   =  4

!*      8.2.1.3   SAT. DATA PROCESSING TECHNIQUE USED

      NCMDPT   =  5

!*      8.2.1.4   SATELLITE LOCATION COUNTER

      NCMSLC   =  6

!*      8.2.1.5   VERTICAL SIGNIFICANCE 1

      NCMVS1   =  7

!*      8.2.1.6   OZON

      NCMOZO   =  8

!*      8.2.1.7   VERTICAL SIGNIFICANCE 2

      NCMVS2   =  9

!*      8.2.1.8   PRESSURE 1

      NCMPP1   = 10

!*      8.2.1.9   CLOUD COVER

      NCMCLC   = 11

!*      8.2.1.10  VERTICAL SIGNIFICANCE 3

      NCMVS3   = 12

!*      8.2.1.11  LAND/SEA QUALIFIER

      NCMLSQ   = 13

!*      8.2.1.12  HEIGHT OF LAND SURFACE

      NCMHLS   = 14

!*      8.2.1.13  SKIN TEMPERATURE

      NCMSKT   = 15

!*      8.2.1.14  PRESSURE 2

      NCMPP2   = 16

!*      8.2.1.15  VERTICAL SIGNIFICANCE 4

      NCMVS4   = 17

!*      8.2.2     1D VAR RELATED PARAMETERS


!*      8.2.2.1   1D VAR ITERATION NUMBER

      NCM1DIT  = 18

!*      8.2.2.2   1D VAR ERROR(S)

      NCM1DER  = 19

!*      8.2.2.3   1D VAR SATELLITE CHANNEL(S) USED

      NCM1DCU  = 20
      NCM1DCU1 = 21

!*      8.2.2.4   PRESAT SUMMARY FLAGS

      NCM1DPF  = 22

!*      8.2.2.5   1D VAR NO. OF ITERATIONS FOR CONVERGENCE

      NCM11DIN = 23

!*      8.2.2.6   1D VAR FAILURE INDICATOR

      NCM11DFI = 24

!*      8.2.2.7   1D VAR SINGLE LEVEL INFO.

      NCM11DS  = 25

!*      8.2.2.7.1 BACKGROUND VALUES OF:
!                 - SURFACE PRESSURE
!                 - SKIN TEMPERATURE
!                 - 2M TEMPERATURE
!                 - 2M SPECIFIC HUMIDITY
!                 - MICROWAVE SURFACE EMISSIVITY
!                 - TOTAL COLUMN OZONE
!                 - CLOUD TOP PRESSURE
!                 - CLOUD AMOUNT

      NCM1DBP  =  1
      NCM1DBST =  3
      NCM1DB2T =  5
      NCM1DB2Q =  7
      NCM1DBME =  9
      NCM1DBTO = 11
      NCM1DBCP = 13
      NCM1DBCA = 15

!*      8.2.2.7.2 1D VAR ADJUSTED VALUES OF:
!                 - SURFACE PRESSURE
!                 - SKIN TEMPERATURE
!                 - 2M TEMPERATURE
!                 - 2M SPECIFIC HUMIDITY
!                 - MICROWAVE SURFACE EMISSIVITY
!                 - TOTAL COLUMN OZONE
!                 - CLOUD TOP PRESSURE
!                 - CLOUD AMOUNT

      NCM1DAP  =  2
      NCM1DAST =  4
      NCM1DA2T =  6
      NCM1DA2Q =  8
      NCM1DAME = 10
      NCM1DATO = 12
      NCM1DACP = 14
      NCM1DACA = 16

!*      8.2.2.8   1D VAR LEVEL DEPENDENT INFO.

      NCM11DL  = NCM11DS + NO1DVSLV

!*      8.2.2.8.1 RETRIEVED PRESSURE

      NCM1DVP  =  1

!*      8.2.2.8.2 RETRIEVED TEMPERATURES

      NCM1DVT1 =  2
      NCM1DVT2 =  3

!*      8.2.2.8.3 RETRIEVED SPECIFIC HUMIDITIES

      NCM1DVQ1 =  4
      NCM1DVQ2 =  5

!*      8.2.3      MODEL PROFILE (START WORD)

      NCMMOPR(   9,NSATEM) =  NCM11DL + NO1DVSLV + NO1DVVA*NO1DVLV
      NCMMOPR(  10,NSATEM) =  NCM11DL + NO1DVSLV + NO1DVVA*NO1DVLV
!*
!-----------------------------------------------------------------------

!       9.        SATEM
!                 -----
!                 SSMI CASE:
!                 AT THE MOMENT THERE ARE 2+5+27+1DVAR(+MOD. PRF.)
!                 ENTRIES:
!                  1. INSTRUMENT SPECIFICATION
!                  2. REPORT EVENTS (PART 2)
!              3- 34. PASSED ON PARAMETERS
!             35- 48. 1D VAR/SSMI RELATED PARAMETERS
!             49-343. 1D VAR RETREIVED VALUES


!*      9.0        LEN. OF OPTIONAL PART HEADER

      NCMOHL (  11,NSATEM) = 2+5+27+14+NO1DSLVS+NO1DVLVS*NO1DVVAS
      NCMOHIL(  11,NSATEM) = 2
      IF(LMODPRF.AND.LMPSATEM)    THEN
        NCMOHL(  11,NSATEM) = NCMOHL(  11,NSATEM) +
     &   NOMODSV + NOMODUV*NOMODLV
      ENDIF

!*      9.1       INTEGER PART


!*      9.1.1     INSTRUMENT SPECIFICATION

      NCMINS(   11,NSATEM) = 1

!*      9.1.2     EVENTS

      NCMREV2(  11,NSATEM) = 2

!*      9.2        REAL PART


!*      9.2.1     PASSED ON PARAMETERS


!*      9.2.1.1   ORBIT NO.

      NCMORNO  =  3

!*      9.2.1.2   SCAN LINE NO.

      NCMSLNO  =  4

!*      9.2.1.3   POSITION NUMBER ALONG SCAN

      NCMPNAS  =  5

!*      9.2.1.4   TYPE OF SURFACE

      NCMTOS   =  6

!*      9.2.1.5   VERTICAL SIGNIFICANCE

      NCMVSG   =  7

!*      9.2.1.6   FIRST EXTRA POINT PARAMETERS

      NCME1LA  =  8
      NCME1LO  =  9
      NCME1TS  = 13
      NCME1VS  = 14
      NCME1BT1 = 15
      NCME1BT2 = 16

!*      9.2.1.7   SECOND EXTRA POINT PARAMETERS

      NCME2LA  = 17
      NCME2LO  = 18
      NCME2TS  = 22
      NCME2VS  = 23
      NCME2BT1 = 24
      NCME2BT2 = 25

!*      9.2.1.8   THIRD EXTRA POINT PARAMETERS

      NCME3LA  = 26
      NCME3LO  = 27
      NCME3TS  = 31
      NCME3VS  = 32
      NCME3BT1 = 33
      NCME3BT2 = 34

!*      9.2.1.9   FIRST EXTRA TIME PARAMETERS

      NCME1TQ  = 10
      NCME1DA  = 11
      NCME1TI  = 12

!*      9.2.1.10  SECOND EXTRA TIME PARAMETERS

      NCME2TQ  = 19
      NCME2DA  = 20
      NCME2TI  = 21

!*      9.2.1.11  THIRD EXTRA TIME PARAMETERS

      NCME3TQ  = 28
      NCME3DA  = 29
      NCME3TI  = 30

!*      9.2.2     1D VAR/SSMI-INDEPENDENT RELATED PARAMETERS


!*      9.2.2.1   SSMI SURFACE TYPE AND 1D VAR SURFACE TYPE QC

      NCMSSMST = 35
      NCM1DSTQ = 36

!*      9.2.2.2   1D VAR NO. OF ITERATIONS FOR CONVERGENCE

      NCM1DNIT = 37

!*      9.2.2.3   1D VAR FAILURE INDICATOR

      NCM1DFIN = 38

!*      9.2.2.4   1D VAR ESTIMATE OF SCATTERING AND SSMI INDEPENDENT
!                 SCATTERING INDEX

      NCMIES   = 39
      NCMSSISI = 40

!*      9.2.2.5   1D VAR ESTIMATE OF RAIN RATE (MM/H) AND SSMI
!                 INDEPENDENT ESTIMATE OF RAIN RATE

      NCM1DERR = 41
      NCMSSERR = 42

!*      9.2.2.6   1D VAR RETRIEVED ERRORS
!                 - TPW
!                 - WIND SPEED
!                 - CLOUD LIQUIED WATER PATH

      NCM1DREP = 43
      NCM1DREW = 44
      NCM1DREC = 45

!*      9.2.2.7   INDEPENDENT ESTIMATE OF ERRORS:
!                 - TPW
!                 - WIND SPEED
!                 - CLOUD LIQUIED WATER PATH

      NCMIEREP = 46
      NCMIEREW = 47
      NCMIEREC = 48

!*      9.2.2.8   1D VAR SINGLE LEVEL INFO.

      NCM11DSS = 49

!*      9.2.2.8.1 BACKGROUND VALUES OF:
!                 - SURFACE PRESSURE
!                 - SKIN TEMPERATURE
!                 - 2M TEMPERATURE
!                 - 2M SPECIFIC HUMIDITY
!                 - PWC
!                 - CLOUD LIQUIED WATER
!                 - 10M U COMPONENT
!                 - 10M V COMPONENT

      NCM1BPS  =  1
      NCM1BSTS =  2
      NCM1B2TS =  3
      NCM1B2QS =  4
      NCM1BPWS =  6
      NCM1BCLS =  9
      NCM1BSUS = 12
      NCM1BSVS = 13

!*      9.2.2.8.2 1D VAR ADJUSTED VALUES OF:
!                 - 2M SPECIFIC HUMIDITY
!                 - PWC
!                 - CLOUD LIQUIED WATER
!                 - 10M WIND SPEED

      NCM1A2QS =  5
      NCM1APWS =  7
      NCM1ACLS = 10
      NCM1ASWS = 14

!*      9.2.2.9.3 SSM/I INDEPENDENT ESTIMATED VALUES OF:
!                 - PWC
!                 - CLOUD LIQUIED WATER
!                 - 10M WIND SPEED

      NCMSIPWS =  8
      NCMSICLS = 11
      NCMSISWS = 15

!*      9.2.2.9   1D VAR LEVEL DEPENDENT INFO.

      NCM11DLS = NCM11DSS + NO1DSLVS

!*      9.2.2.9.1 PRESSURE

      NCM1DVPS =  1

!*      9.2.2.9.2 TEMPERATURES
!                 1. BACKGROUND
!                 2. 1D VAR ADJUSTED

      NCM1DVBT =  2
      NCM1DVAT =  3

!*      9.2.2.9.3 SPECIFIC HUMIDITIES
!                 1. BACKGROUND
!                 2. 1D VAR ADJUSTED
      NCM1DVBQ =  4
      NCM1DVAQ =  5

!*      9.2.2.9.4 CLOUD LIQUIED WATER
!                 1. BACKGROUND
!                 2. 1D VAR ADJUSTED
      NCM1DVBC =  6
      NCM1DVAC =  7

!*      9.2.3      MODEL PROFILE (START WORD)

      NCMMOPR(  10,NSATEM) =  NCM11DLS + NO1DSLVS + NO1DVVAS*NO1DVLVS
!*
!-----------------------------------------------------------------------

!       10.       PAOB
!                 ----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      10.0      LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NPAOCT
        NCMOHL (JSET,NPAOB ) =  2
        NCMOHIL(JSET,NPAOB ) =  2
        IF(LMODPRF.AND.LMPPAOB )    THEN
          NCMOHL(JSET,NPAOB ) =  NCMOHL(JSET,NPAOB ) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      10.1      INTEGER PART


!*      10.1.1    INSTRUMENT SPECIFICATION

      DO JSET = 1 , NPAOCT
        NCMINS(JSET,NPAOB ) = 1
      ENDDO

!*      10.1.2    EVENTS

      DO JSET = 1 , NPAOCT
        NCMREV2(JSET,NPAOB ) = 2
      ENDDO

!*      10.2      REAL PART


!*      10.2.1    MODEL PROFILE (START WORD)

      DO JSET = 1 , NPAOCT
        NCMMOPR(JSET,NPAOB ) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       11.       SCATTEROMETER
!                 -------------
!                 AT THE MOMENT THERE ARE 5 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)
!                 3. SATELLITE TRACK
!                 4. CELL NO.
!                 5. PRODUCT FLAG


!*      11.0       LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NSCACT
        NCMOHL (JSET,NSCATT) =  2 + 3
        NCMOHIL(JSET,NSCATT) =  4
        IF(LMODPRF.AND.LMPSCAT )    THEN
          NCMOHL(JSET,NSCATT) =  NCMOHL(JSET,NSCATT) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      11.1       INTEGER PART


!*      11.1.1     INSTRUMENT SPECIFICATION

      DO JSET = 1 , NSCACT
        NCMINS(JSET,NSCATT) = 1
      ENDDO

!*      11.1.2     EVENTS

      DO JSET = 1 , NSCACT
        NCMREV2(JSET,NSCATT) = 2
      ENDDO

!*      11.1.3     CELL NO.

      NCMSCCNO  =   3

!*      11.1.4     PRODUCT FLAG

      NCMSCPFL  =   4

!*      11.2       REAL PART


!*      11.2.1     SATELLITE TRACK

      NCMSCSAT  =   5

!*      11.2.2     MODEL PROFILE (START WORD)

      DO JSET = 1 , NSCACT
        NCMMOPR(JSET,NSCATT) =  6
      ENDDO
!*
!-----------------------------------------------------------------------

!       12.       RAW RADIANCE
!                 ------------
!                 AT THE MOMENT THERE ARE 2 ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      12.0       LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NRARCT
        NCMOHL (JSET,NRARAD) =  2
        NCMOHIL(JSET,NRARAD) =  2
        IF(LMODPRF.AND.LMPRRAWR)    THEN
          NCMOHL(JSET,NRARAD) =  NCMOHL(JSET,NRARAD) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      12.1       INTEGER PART


!*      12.1.1     INSTRUMENT SPECIFICATION

      DO JSET = 1 , NRARCT
        NCMINS(JSET,NRARAD) = 1
      ENDDO

!*      12.1.2     EVENTS

      DO JSET = 1 , NRARCT
        NCMREV2(JSET,NRARAD) = 2
      ENDDO

!*      12.2        REAL PART


!*      12.2.1     MODEL PROFILE (START WORD)

      DO JSET = 1 , NRARCT
        NCMMOPR(JSET,NRARAD) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!        13.      PACKED INFO. FORMAT
!                 -------------------

      CALL SUCMAHOP(KMDI)
!*
!-----------------------------------------------------------------------

!        14.      RETURN
!                 ------

      RETURN
      END SUBROUTINE SUCMAHO
