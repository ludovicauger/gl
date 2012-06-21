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
     &            NO1DVSLV ,NO1DVLVA ,NO1DVVAA ,NO1DVSLVA,NO1DVLVS ,
     &            NO1DVVAS ,NO1DSLVS ,NOMODLV  ,NOMODUV  ,NOMODSV  ,
     &            LMODPRF  ,LMPSYNOP ,LMPAIREP ,LMPSATOB ,LMPDRIBU ,
     &            LMPTEMP  ,LMPPILOT ,LMPSATEM ,LMPPAOB  ,LMPSCAT  ,
     &            LMPRRAWR ,
     &            LTOVSOH  ,LTOPASS  ,LTO1DVA  ,LTO1DSL  ,LTO1DUL  ,
     &                      LTOBICO  ,
     &            LSSMIOH  ,LSSPASS  ,LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,
     &            LATOVOH  ,LATPASS  ,LAT1DVA  ,LATBICO
      USE YOMCMHDR , ONLY : NCMOHL   ,NCMOHIL  ,NCMINS   ,NCMREV2  ,
     &            NCMMOPR  ,NCMSBCMM ,NCMSBIUP ,NCMSBDPT ,NCMSBQI1 ,
     &            NCMSBQI2 ,NCMSBQI3 ,NCMSOE   ,
     &            NCMCHU   ,NCMDPT   ,NCMSLC   ,NCMVS1   ,NCMOZO   ,
     &            NCMVS2   ,NCMPP1   ,NCMCLC   ,NCMVS3   ,NCMLSQ   ,
     &            NCMHLS   ,NCMSKT   ,NCMPP2   ,NCMVS4   ,NCM1DIT  ,
     &            NCM1DER  ,NCM1DCU  ,NCM1DCU1 ,NCM1DPF  ,NCM11DIN ,
     &            NCM11DFI ,NCM11DS  ,NCM1DBP  ,NCM1DAP  ,NCM1DBST ,
     &            NCM1DAST ,NCM1DB2T ,NCM1DA2T ,NCM1DB2Q ,NCM1DA2Q ,
     &            NCM1DBME ,NCM1DAME ,NCM1DBTO ,NCM1DATO ,NCM1DBCP ,
     &            NCM1DACP ,NCM1DBCA ,NCM1DACA ,NCM11DL  ,NCM1DVP  ,
     &            NCM1DVT1 ,NCM1DVT2 ,NCM1DVQ1 ,NCM1DVQ2 ,NCM1DVO1 ,
     &            NCM1DVO2 ,NCM1BCP1 ,NCM1BCP2 ,NCM1BCP3 ,NCM1BCP4 ,
     &            NCM1BCP5 ,NCM1BCP6 ,NCM1BCP7 ,NCM1BCP8 ,
     &            NCM1BCP9 ,NCM1BCP10,NCM1BCP11,NCM1BCP12,NCM1BCP13,
     &            NCM1BCP14,NCM1BCP15,NCM1BCP16,
     &            NCMSSIA  ,NCMSCLA  ,NCMFOVA  ,
     &            NCMSTHA  ,NCMSAZA  ,NCMSABA  ,NCMSOZA  ,NCMSOBA  ,
     &            NCMCLCA  ,NCMVS3A  ,NCMLSQA  ,NCMHLSA  ,NCMSKTA  ,
     &            NCMPP2A  ,NCMVS4A  ,NCM1DITA ,NCM1DERA ,NCM1DCUA ,
     &            NCM1DCU1A,NCM1DPFA ,NCM11DINA,NCM11DFIA,NCM11DSA ,
     &            NCM1DBPA ,NCM1DAPA ,NCM1DBSTA,NCM1DASTA,NCM1DB2TA
      USE YOMCMHDR , ONLY :
     &            NCM1DA2TA,NCM1DB2QA,NCM1DA2QA,NCM1DBMEA,NCM1DAMEA,
     &            NCM1DBTOA,NCM1DATOA,NCM1DBCPA,NCM1DACPA,NCM1DBCAA,
     &            NCM1DACAA,NCM11DLA ,NCM1DVPA ,NCM1DVT1A,NCM1DVT2A,
     &            NCM1DVQ1A,NCM1DVQ2A,NCM1DVO1A,NCM1DVO2A,NCM1BCP1A,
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
     &            NCMSISWS ,NCM1DVPS ,NCM1DVBT ,NCM1DVAT ,NCM1DVBQ ,
     &            NCM1DVAQ ,NCM1DVBC ,NCM1DVAC ,NCMZAN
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

!        4.       SATOB AMV
!                 ---------
!                 AT THE MOMENT THERE ARE 7 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)
!                 3. CLOUD MOTION COMP. METHOD
!                 4. INS. DATA USED IN PROC.
!                 5. QUALITY INDICATOR 1
!                 6. QUALITY INDICATOR 2
!                 7. QUALITY INDICATOR 3

!*      4.0        LEN. OF OPTIONAL HEADER PART

!     SATOB AMV: BUFR subtype 87 - CMA codetype 90

      JSET = 4

      NCMOHL (JSET,NSATOB) =  7
      NCMOHIL(JSET,NSATOB) =  2
      IF(LMODPRF.AND.LMPSATOB)    THEN
        NCMOHL(JSET,NSATOB) =  NCMOHL(JSET,NSATOB) +
     &   NOMODSV + NOMODUV*NOMODLV
      ENDIF

!*      4.1        INTEGER PART


!*      4.1.1      INSTRUMENT SPECIFICATION

      NCMINS(JSET,NSATOB) =  1

!*      4.1.2      EVENTS

      NCMREV2(JSET,NSATOB) = 2

!*      4.2        REAL PART


!*      4.2.1      CLOUD MOTION COMP. METHOD

      NCMSBCMM = 3

!*      4.2.2      INS. DATA USED IN PROC.

      NCMSBIUP = 4

!*      4.2.3      QUALITY INDICATOR 1

      NCMSBQI1 = 5

!*      4.2.4      QUALITY INDICATOR 2

      NCMSBQI2 = 6

!*      4.2.5      QUALITY INDICATOR 3

      NCMSBQI3 = 7

!*      4.2.6      MODEL PROFILE (START WORD)

      NCMMOPR(JSET,NSATOB) =  8
!*
!-----------------------------------------------------------------------

!        5.       DRIBU
!                 -----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      5.0        LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NDRICT
        NCMOHL (JSET,NDRIBU) =  2
        NCMOHIL(JSET,NDRIBU) =  2
        IF(LMODPRF.AND.LMPDRIBU)    THEN
          NCMOHL(JSET,NDRIBU) =  NCMOHL(JSET,NDRIBU) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      5.1        INTEGER PART


!*      5.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NDRICT
        NCMINS(JSET,NDRIBU) = 1
      ENDDO

!*      5.1.2      EVENTS

      DO JSET = 1 , NDRICT
        NCMREV2(JSET,NDRIBU) = 2
      ENDDO

!*      5.2        REAL PART


!*      5.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NDRICT
        NCMMOPR(JSET,NDRIBU) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!        6.       TEMP
!                 ----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      6.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NTEMCT
        NCMOHL (JSET,NTEMP ) =  2
        NCMOHIL(JSET,NTEMP ) =  2
        IF(LMODPRF.AND.LMPTEMP )    THEN
          NCMOHL(JSET,NTEMP ) =  NCMOHL(JSET,NTEMP ) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      6.1        INTEGER PART


!*      6.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NTEMCT
        NCMINS(JSET,NTEMP ) = 1
      ENDDO

!*      6.1.2      EVENTS

      DO JSET = 1 , NTEMCT
        NCMREV2(JSET,NTEMP ) = 2
      ENDDO

!*      6.2        REAL PART


!*      6.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NTEMCT
        NCMMOPR(JSET,NTEMP ) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       7.        PILOT
!                 -----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)

!*      7.0        LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NPILCT
        NCMOHL (JSET,NPILOT) =  2
        NCMOHIL(JSET,NPILOT) =  2
        IF(LMODPRF.AND.LMPPILOT)    THEN
          NCMOHL(JSET,NPILOT) =  NCMOHL(JSET,NPILOT) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      7.1        INTEGER PART


!*      7.1.1      INSTRUMENT SPECIFICATION

      DO JSET = 1 , NPILCT
        NCMINS(JSET,NPILOT) = 1
      ENDDO

!*      7.1.2      EVENTS

      DO JSET = 1 , NPILCT
        NCMREV2(JSET,NPILOT) = 2
      ENDDO

!*      7.2        REAL PART


!*      7.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NPILCT
        NCMMOPR(JSET,NPILOT) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       8.        SATEM
!                 -----
!                 NON-RADIANCE CASE:
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      8.0       LEN. OF OPTIONAL HEADER PART

      DO JSET = 1 , NSAMCT
        NCMOHL (JSET,NSATEM) =  2
        NCMOHIL(JSET,NSATEM) =  2
        IF(LMODPRF.AND.LMPSATEM)    THEN
          NCMOHL(JSET,NSATEM) =  NCMOHL(JSET,NSATEM) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      8.1       INTEGER PART


!*      8.1.1     INSTRUMENT SPECIFICATION

      DO JSET = 1 , NSAMCT
        NCMINS(JSET,NSATEM) = 1
      ENDDO

!*      8.1.2     EVENTS

      DO JSET = 1 , NSAMCT
        NCMREV2(JSET,NSATEM) = 2
      ENDDO

!*      8.2        REAL PART


!*      8.2.1      MODEL PROFILE (START WORD)

      DO JSET = 1 , NSAMCT
        NCMMOPR(JSET,NSATEM) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       9.        SATEM
!                 -----
!                 TOVS RADIANCE CASE:
!                 AT THE MOMENT THERE ARE 2+15+7+1DVAR(+MOD. PRF.)
!                 ENTRIES:
!                  1. INSTRUMENT SPECIFICATION
!                  2. REPORT EVENTS (PART 2)
!              3- 17. PASSED ON PARAMETERS
!             17- 23. 1D VAR RELATED PARAMETERS
!             24-147. 1D VAR RETREIVED VALUES


!*      9.0        LEN. OF OPTIONAL PART HEADER

      NCMOHIL(   9,NSATEM) = 0
      NCMOHIL(  10,NSATEM) = 0
      NCMOHL (   9,NSATEM) = 0
      NCMOHL (  10,NSATEM) = 0

      IIOFSET = 0
      IROFSET = 0
      ITOFSET = 0

!*      9.1       INTEGER PART

      NCMOHIL(   9,NSATEM) = NCMOHIL(   9,NSATEM) + 2
      NCMOHIL(  10,NSATEM) = NCMOHIL(  10,NSATEM) + 2
      NCMOHL (   9,NSATEM) = NCMOHL (   9,NSATEM) + NCMOHIL(   9,NSATEM)
      NCMOHL (  10,NSATEM) = NCMOHL (  10,NSATEM) + NCMOHIL(  10,NSATEM)

!*      9.1.1     INSTRUMENT SPECIFICATION

      NCMINS(    9,NSATEM) = 1
      NCMINS(   10,NSATEM) = 1

!*      9.1.2     EVENTS

      NCMREV2(   9,NSATEM) = 2
      NCMREV2(  10,NSATEM) = 2

!*      9.1.3     OFFSETS

      IIOFSET = 2
      ITOFSET = ITOFSET + 2

!*      9.2        REAL PART


!*      9.2.1     PASSED ON PARAMETERS
!                  1. SOLAR ELEVATION
!                  2. SAT. CHANNEL(S) USED IN COMPUTATION
!                  3. SAT. DATA PROCESSING TECHNIQUE USED
!                  4. SATELLITE LOCATION COUNTER
!                  5. VERTICAL SIGNIFICANCE 1
!                  6. OZON
!                  7. VERTICAL SIGNIFICANCE 2
!                  8. PRESSURE 1
!                  9. CLOUD COVER
!                 10. VERTICAL SIGNIFICANCE 3
!                 11. LAND/SEA QUALIFIER
!                 12. HEIGHT OF LAND SURFACE
!                 13. SKIN TEMPERATURE
!                 14. PRESSURE 2
!                 15. VERTICAL SIGNIFICANCE 4


      IF(LTOVSOH)                 THEN
        IF(LTOPASS)                 THEN
          NCMOHL (   9,NSATEM) = NCMOHL (   9,NSATEM) + 15
          NCMOHL (  10,NSATEM) = NCMOHL (  10,NSATEM) + 15

          NCMSOE   = ITOFSET + 1
          NCMCHU   = ITOFSET + 2
          NCMDPT   = ITOFSET + 3
          NCMSLC   = ITOFSET + 4
          NCMVS1   = ITOFSET + 5
          NCMOZO   = ITOFSET + 6
          NCMVS2   = ITOFSET + 7
          NCMPP1   = ITOFSET + 8
          NCMCLC   = ITOFSET + 9
          NCMVS3   = ITOFSET + 10
          NCMLSQ   = ITOFSET + 11
          NCMHLS   = ITOFSET + 12
          NCMSKT   = ITOFSET + 13
          NCMPP2   = ITOFSET + 14
          NCMVS4   = ITOFSET + 15

          IROFSET  = IROFSET + 15
          ITOFSET  = ITOFSET + 15
        ENDIF
      ENDIF

!*      9.2.2     1D VAR RELATED PARAMETERS
!                 1D VAR ITERATION NUMBER
!                 1D VAR ERROR(S)
!                 1D VAR SATELLITE CHANNEL(S) USED (PART 1)
!                 1D VAR SATELLITE CHANNEL(S) USED (PART 2)
!                 PRESAT SUMMARY FLAGS
!                 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                 1D VAR FAILURE INDICATOR

      IF(LTOVSOH)                 THEN
        IF(LTO1DVA)                 THEN
          NCMOHL (   9,NSATEM) = NCMOHL (   9,NSATEM) + 7
          NCMOHL (  10,NSATEM) = NCMOHL (  10,NSATEM) + 7

          NCM1DIT  = ITOFSET + 1
          NCM1DER  = ITOFSET + 2
          NCM1DCU  = ITOFSET + 3
          NCM1DCU1 = ITOFSET + 4
          NCM1DPF  = ITOFSET + 5
          NCM11DIN = ITOFSET + 6
          NCM11DFI = ITOFSET + 7

          IROFSET  = IROFSET + 7
          ITOFSET  = ITOFSET + 7
        ENDIF
      ENDIF

!*      9.2.3     1D VAR SINGLE LEVEL INFO.

      NCM11DS  = ITOFSET + 1
      IF(LTOVSOH)                 THEN
        IF(LTO1DSL)                 THEN
          NCMOHL (   9,NSATEM) = NCMOHL (   9,NSATEM) + NO1DVSLV
          NCMOHL (  10,NSATEM) = NCMOHL (  10,NSATEM) + NO1DVSLV

!*     9.2.3.1    BACKGROUND VALUES OF:
!                  1. SURFACE PRESSURE
!                  2. SKIN TEMPERATURE
!                  3. 2M TEMPERATURE
!                  4. 2M SPECIFIC HUMIDITY
!                  5. MICROWAVE SURFACE EMISSIVITY
!                  6. TOTAL COLUMN OZONE
!                  7. CLOUD TOP PRESSURE
!                  8. CLOUD AMOUNT

          NCM1DBP  =  1
          NCM1DBST =  3
          NCM1DB2T =  5
          NCM1DB2Q =  7
          NCM1DBME =  9
          NCM1DBTO = 11
          NCM1DBCP = 13
          NCM1DBCA = 15

!*      9.2.3.2   1D VAR ADJUSTED VALUES OF:
!                  1. SURFACE PRESSURE
!                  2. SKIN TEMPERATURE
!                  3. 2M TEMPERATURE
!                  4. 2M SPECIFIC HUMIDITY
!                  5. MICROWAVE SURFACE EMISSIVITY
!                  6. TOTAL COLUMN OZONE
!                  7. CLOUD TOP PRESSURE
!                  8. CLOUD AMOUNT

          NCM1DAP  =  2
          NCM1DAST =  4
          NCM1DA2T =  6
          NCM1DA2Q =  8
          NCM1DAME = 10
          NCM1DATO = 12
          NCM1DACP = 14
          NCM1DACA = 16

          IROFSET  = IROFSET + NO1DVSLV
          ITOFSET  = ITOFSET + NO1DVSLV
        ENDIF
      ENDIF

!*      9.2.4     1D VAR LEVEL DEPENDENT INFO.

!     NCM11DL  = NCM11DS + NO1DVSLV
      NCM11DL  = ITOFSET + 1
      IF(LTOVSOH)                 THEN
        IF(LTO1DUL)                 THEN
          NCMOHL (   9,NSATEM) = NCMOHL(   9,NSATEM) +
     &     NO1DVLV*NO1DVVA
          NCMOHL (  10,NSATEM) = NCMOHL(  10,NSATEM) +
     &     NO1DVLV*NO1DVVA

!*      9.2.4.1   RETRIEVED VALUES OF:
!                  1. PRESSURE
!                  2. TEMPERATURES
!                  3. SPECIFIC HUMIDITIES
!                  4. OZONES

          NCM1DVP  =  1
          NCM1DVT1 =  2
          NCM1DVT2 =  3
          NCM1DVQ1 =  4
          NCM1DVQ2 =  5
          NCM1DVO1 =  6
          NCM1DVO2 =  7

          IROFSET  = IROFSET + NO1DVLV*NO1DVVA
          ITOFSET  = ITOFSET + NO1DVLV*NO1DVVA
        ENDIF
      ENDIF

!*      9.2.5      BIAS CORRECTION SECTION

      IF(LTOVSOH)                 THEN
        IF(LTOBICO)                 THEN
          NCMOHL (   9,NSATEM) = NCMOHL(   9,NSATEM) + 16
          NCMOHL (  10,NSATEM) = NCMOHL(  10,NSATEM) + 16
          NCM1BCP1 = ITOFSET + 1
          NCM1BCP2 = ITOFSET + 2
          NCM1BCP3 = ITOFSET + 3
          NCM1BCP4 = ITOFSET + 4
          NCM1BCP5 = ITOFSET + 5
          NCM1BCP6 = ITOFSET + 6
          NCM1BCP7 = ITOFSET + 7
          NCM1BCP8 = ITOFSET + 8
          NCM1BCP9 = ITOFSET + 9
          NCM1BCP10= ITOFSET + 10 
          NCM1BCP11= ITOFSET + 11 
          NCM1BCP12= ITOFSET + 12 
          NCM1BCP13= ITOFSET + 13 
          NCM1BCP14= ITOFSET + 14 
          NCM1BCP15= ITOFSET + 15 
          NCM1BCP16= ITOFSET + 16 

          IROFSET  = IROFSET + 16
          ITOFSET  = ITOFSET + 16
        ENDIF
      ENDIF

!*      9.2.6      MODEL PROFILE (START WORD)

      IF(LTOVSOH)                 THEN
        IF(LMODPRF.AND.LMPSATEM)    THEN
          NCMOHL (   9,NSATEM) = NCMOHL(   9,NSATEM) +
     &     NOMODSV + NOMODUV*NOMODLV
          NCMOHL (  10,NSATEM) = NCMOHL(  10,NSATEM) +
     &     NOMODSV + NOMODUV*NOMODLV

          NCMMOPR(   9,NSATEM) =  ITOFSET + 1
          NCMMOPR(  10,NSATEM) =  ITOFSET + 1

          IROFSET  = IROFSET + NOMODSV + NOMODUV*NOMODLV
          ITOFSET  = ITOFSET + NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!       10.        SATEM
!                 -----
!                 SSMI/TRMM CASE:
!                 AT THE MOMENT THERE ARE 2+5+27+1DVAR(+MOD. PRF.)
!                 ENTRIES:
!                  1. INSTRUMENT SPECIFICATION
!                  2. REPORT EVENTS (PART 2)
!              3- 34. PASSED ON PARAMETERS
!             35- 48. 1D VAR SSMI/TRMM RELATED PARAMETERS
!             49-343. 1D VAR RETREIVED VALUES


!*      10.0        LEN. OF OPTIONAL PART HEADER

      NCMOHIL(  11,NSATEM) = 0
      NCMOHL (  11,NSATEM) = 0
!
      IIOFSET = 0
      IROFSET = 0
      ITOFSET = 0

!*      10.1       INTEGER PART

      NCMOHIL(  11,NSATEM) = IIOFSET + 2
      NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) +
     &                       NCMOHIL(  11,NSATEM)

!*      10.1.1     INSTRUMENT SPECIFICATION

      NCMINS(   11,NSATEM) = 1

!*      10.1.2     EVENTS

      NCMREV2(  11,NSATEM) = 2

!*      10.1.3     OFFSETS

      IIOFSET = 2
      ITOFSET = ITOFSET + 2

!*      10.2        REAL PART

      IF(LSSMIOH)      THEN

!*      10.2.0      MANDATORY PART
!                     1. ORBIT NO.
!                     2. SCAN LINE NO.
!                     3. POSITION NUMBER ALONG SCAN   
!                     4. TYPE OF SURFACE
!                     5. VERTICAL SIGNIFICANCE
!                     6. ZENITH ANGLE

        NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) + 6

        NCMORNO  = ITOFSET + 1
        NCMSLNO  = ITOFSET + 2
        NCMPNAS  = ITOFSET + 3
        NCMTOS   = ITOFSET + 4
        NCMVSG   = ITOFSET + 5
        NCMZAN   = ITOFSET + 6

        IROFSET  = IROFSET +  6
        ITOFSET  = ITOFSET +  6
      ENDIF  

!*      10.2.1      PASSED ON PARAMETERS
!                  1- 9. FIRST EXTRA POINT/TIME PARAMETERS
!                 10-18. SECOND EXTRA POINT/TIME PARAMETERS
!                 19-27. THIRD EXTRA POINT/TIME PARAMETERSS

      IF(LSSMIOH)      THEN
        IF(LSSPASS)      THEN
          NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) + 27
          NCME1LA  = ITOFSET +  1
          NCME1LO  = ITOFSET +  2
          NCME1TQ  = ITOFSET +  3
          NCME1DA  = ITOFSET +  4
          NCME1TI  = ITOFSET +  5
          NCME1TS  = ITOFSET +  6
          NCME1VS  = ITOFSET +  7
          NCME1BT1 = ITOFSET +  8
          NCME1BT2 = ITOFSET +  9

          NCME2LA  = ITOFSET + 10
          NCME2LO  = ITOFSET + 11
          NCME2TQ  = ITOFSET + 12
          NCME2DA  = ITOFSET + 13
          NCME2TI  = ITOFSET + 14
          NCME2TS  = ITOFSET + 15
          NCME2VS  = ITOFSET + 16
          NCME2BT1 = ITOFSET + 17
          NCME2BT2 = ITOFSET + 18

          NCME3LA  = ITOFSET + 19
          NCME3LO  = ITOFSET + 20
          NCME3TQ  = ITOFSET + 21
          NCME3DA  = ITOFSET + 22
          NCME3TI  = ITOFSET + 23
          NCME3TS  = ITOFSET + 24
          NCME3VS  = ITOFSET + 25
          NCME3BT1 = ITOFSET + 26
          NCME3BT2 = ITOFSET + 27
  
          IROFSET  = IROFSET + 27
          ITOFSET  = ITOFSET + 27
        ENDIF
      ENDIF

!*      10.2.2     1D VAR SSMI/TRMM - INDEPENDENT RELATED PARAMETERS
!                  1.- 2. SSMI/TRMM SURFACE TYPE AND 1D VAR SURFACE
!                         TYPE QC
!                      3. 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                      4. 1D VAR FAILURE INDICATOR
!                  5. -6. 1D VAR ESTIMATE OF SCATTERING AND SSMI/TRMM
!                         INDEPENDENT SCATTERING INDEX
!                  7.- 8. 1D VAR ESTIMATE OF RAIN RATE (MM/H) AND SSMI
!                         SSMI/TRMM INDEPENDENT ESTIMATE OF RAIN RATE
!                  9.-11. 1D VAR ESTIMATE OF ERRORS FOR: TPW,
!                         WIND SPEED AND CLOUD LIQUIED WATER PATH
!                 12.-14. INDEPENDENT ESTIMATE OF ERRORS: TPW,
!                         WIND SPEED AND CLOUD LIQUIED WATER PATH

      IF(LSSMIOH)    THEN
        IF(LSS1DVA)    THEN
          NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) + 14

          NCMSSMST = ITOFSET + 1
          NCM1DSTQ = ITOFSET + 2
          NCM1DNIT = ITOFSET + 3
          NCM1DFIN = ITOFSET + 4
          NCMIES   = ITOFSET + 5
          NCMSSISI = ITOFSET + 6
          NCM1DERR = ITOFSET + 7
          NCMSSERR = ITOFSET + 8
          NCM1DREP = ITOFSET + 9
          NCM1DREW = ITOFSET + 10
          NCM1DREC = ITOFSET + 11
          NCMIEREP = ITOFSET + 12
          NCMIEREW = ITOFSET + 13
          NCMIEREC = ITOFSET + 14

          IROFSET  = IROFSET + 14
          ITOFSET  = ITOFSET + 14
        ENDIF
      ENDIF

!*      10.2.2.8   1D VAR SINGLE LEVEL INFO.

      NCM11DSS = ITOFSET + 1
      IF(LSSMIOH)      THEN
        IF(LSS1DSL)      THEN
          NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) + NO1DSLVS

!*      10.2.2.8.1 BACKGROUND VALUES OF:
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

!*      10.2.2.8.2 1D VAR ADJUSTED VALUES OF:
!                 - 2M SPECIFIC HUMIDITY
!                 - PWC
!                 - CLOUD LIQUIED WATER
!                 - 10M WIND SPEED

          NCM1A2QS =  5
          NCM1APWS =  7
          NCM1ACLS = 10
          NCM1ASWS = 14

!*      10.2.2.8.3 SSM/I INDEPENDENT ESTIMATED VALUES OF:
!                 - PWC
!                 - CLOUD LIQUIED WATER
!                 - 10M WIND SPEED

          NCMSIPWS =  8
          NCMSICLS = 11
          NCMSISWS = 15

          IROFSET  = IROFSET + 15
          ITOFSET  = ITOFSET + 15
        ENDIF
      ENDIF

!*      10.2.2.9   1D VAR LEVEL DEPENDENT INFO.

!     NCM11DLS = NCM11DSS + NO1DSLVS
      NCM11DLS = ITOFSET + 1
      IF(LSSMIOH)      THEN
        IF(LSS1DUL)      THEN
          NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) +
     &                           NO1DVLVS*NO1DVVAS 

!*      10.2.2.9.1 PRESSURE

          NCM1DVPS =  1

!*      10.2.2.9.2 TEMPERATURES
!                 1. BACKGROUND
!                 2. 1D VAR ADJUSTED

          NCM1DVBT =  2
          NCM1DVAT =  3

!*      10.2.2.9.3 SPECIFIC HUMIDITIES
!                 1. BACKGROUND
!                 2. 1D VAR ADJUSTED
          NCM1DVBQ =  4
          NCM1DVAQ =  5

!*      10.2.2.9.4 CLOUD LIQUIED WATER
!                 1. BACKGROUND
!                 2. 1D VAR ADJUSTED
          NCM1DVBC =  6
          NCM1DVAC =  7
  
          IROFSET  = IROFSET + NO1DVLVS*NO1DVVAS
          ITOFSET  = ITOFSET + NO1DVLVS*NO1DVVAS
        ENDIF
      ENDIF

!*      10.2.3      MODEL PROFILE (START WORD)

      IF(LSSMIOH)      THEN
        IF(LMODPRF.AND.LMPSATEM)    THEN
          NCMOHL (  11,NSATEM) = NCMOHL (  11,NSATEM) +
     &     NOMODSV + NOMODUV*NOMODLV

          NCMMOPR(  11,NSATEM) =  ITOFSET + 1

          IROFSET  = IROFSET + NOMODSV + NOMODUV*NOMODLV
          ITOFSET  = ITOFSET + NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!       11.       SATEM
!                 -----
!                 LEVEL-1C RADIANCE CASE:
!                 AT THE MOMENT THERE ARE 2+15
!                 ENTRIES:
!                  1. INSTRUMENT SPECIFICATION
!                  2. REPORT EVENTS (PART 2)
!              3- 17. PASSED ON PARAMETERS


!*      11.0      LEN. OF OPTIONAL PART HEADER

      NCMOHIL(   8,NSATEM) = 0
      NCMOHL (   8,NSATEM) = 0

      IIOFSET = 0
      IROFSET = 0
      ITOFSET = 0

!*      11.1      INTEGER PART

      NCMOHIL(   8,NSATEM) = NCMOHIL(   8,NSATEM) + 2
      NCMOHL (   8,NSATEM) = NCMOHL (   8,NSATEM) + NCMOHIL(   8,NSATEM)

!*      11.1.1    INSTRUMENT SPECIFICATION

      NCMINS(    8,NSATEM) = 1

!*      11.1.2    EVENTS

      NCMREV2(   8,NSATEM) = 2

!*      11.1.3    OFFSETS

      IIOFSET = 2
      ITOFSET = ITOFSET + 2

!*      11.2      REAL PART


!*      11.2.1    PASSED ON PARAMETERS
!                  1. SATELLITE SENSOR INDICATOR  
!                  2. SCAN LINE NUMBER                   
!                  3. FIELD OF VIEW NUMBER               
!                  4. HEIGHT OF STATION         
!                  5. SATELLITE ZENITH ANGLE  
!                  6. BEARING OR AZIMUTH
!                  7. SOLAR ZENITH ANGLE      
!                  8. SOLAR AZIMUTH


      IF(LATOVOH)                 THEN
        IF(LATPASS)                 THEN
          NCMOHL (   8,NSATEM) = NCMOHL (   8,NSATEM) + 15

          NCMSSIA  = ITOFSET + 1
          NCMSCLA  = ITOFSET + 2
          NCMFOVA  = ITOFSET + 3
          NCMSTHA  = ITOFSET + 4
          NCMSAZA  = ITOFSET + 5
          NCMSABA  = ITOFSET + 6
          NCMSOZA  = ITOFSET + 7
          NCMSOBA  = ITOFSET + 8

          NCMCLCA  = ITOFSET + 9
          NCMVS3A  = ITOFSET + 10
          NCMLSQA  = ITOFSET + 11
          NCMHLSA  = ITOFSET + 12
          NCMSKTA  = ITOFSET + 13
          NCMPP2A  = ITOFSET + 14
          NCMVS4A  = ITOFSET + 15

          IROFSET  = IROFSET + 15
          ITOFSET  = ITOFSET + 15
        ENDIF
      ENDIF

!*      11.2.2    1D VAR RELATED PARAMETERS
!                 1D VAR ITERATION NUMBER
!                 1D VAR ERROR(S)
!                 1D VAR SATELLITE CHANNEL(S) USED (PART 1)
!                 1D VAR SATELLITE CHANNEL(S) USED (PART 2)
!                 PRESAT SUMMARY FLAGS
!                 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                 1D VAR FAILURE INDICATOR

      IF(LATOVOH)                 THEN
        IF(LAT1DVA)                 THEN
          NCMOHL (   8,NSATEM) = NCMOHL (   8,NSATEM) + 7

          NCM1DITA = ITOFSET + 1
          NCM1DERA = ITOFSET + 2
          NCM1DCUA = ITOFSET + 3
          NCM1DCU1A= ITOFSET + 4
          NCM1DPFA = ITOFSET + 5
          NCM11DINA= ITOFSET + 6
          NCM11DFIA= ITOFSET + 7

          IROFSET  = IROFSET + 7
          ITOFSET  = ITOFSET + 7
        ENDIF
      ENDIF

!*       11.2.3   1D VAR SINGLE LEVEL INFO.

      NCM11DSA = ITOFSET + 1
      IF(LATOVOH)                 THEN
        IF(LAT1DVA)                 THEN
          NCMOHL (   8,NSATEM) = NCMOHL (   8,NSATEM) + NO1DVSLVA

!*       11.2.3.1 BACKGROUND VALUES OF:
!                  1. SURFACE PRESSURE
!                  2. SKIN TEMPERATURE
!                  3. 2M TEMPERATURE
!                  4. 2M SPECIFIC HUMIDITY
!                  5. MICROWAVE SURFACE EMISSIVITY
!                  6. TOTAL COLUMN OZONE
!                  7. CLOUD TOP PRESSURE
!                  8. CLOUD AMOUNT

          NCM1DBPA =  1
          NCM1DBSTA=  3
          NCM1DB2TA=  5
          NCM1DB2QA=  7
          NCM1DBMEA=  9
          NCM1DBTOA= 11
          NCM1DBCPA= 13
          NCM1DBCAA= 15

!*       11.2.3.2 1D VAR ADJUSTED VALUES OF:
!                  1. SURFACE PRESSURE
!                  2. SKIN TEMPERATURE
!                  3. 2M TEMPERATURE
!                  4. 2M SPECIFIC HUMIDITY
!                  5. MICROWAVE SURFACE EMISSIVITY
!                  6. TOTAL COLUMN OZONE
!                  7. CLOUD TOP PRESSURE
!                  8. CLOUD AMOUNT

          NCM1DAPA =  2
          NCM1DASTA=  4
          NCM1DA2TA=  6
          NCM1DA2QA=  8
          NCM1DAMEA= 10
          NCM1DATOA= 12
          NCM1DACPA= 14
          NCM1DACAA= 16

          IROFSET  = IROFSET + NO1DVSLVA
          ITOFSET  = ITOFSET + NO1DVSLVA
        ENDIF
      ENDIF

!*       11.2.4   1D VAR LEVEL DEPENDENT INFO.

!     NCM11DLA = NCM11DSA + NO1DVSLVA
      NCM11DLA = ITOFSET + 1
      IF(LATOVOH)                 THEN
        IF(LAT1DVA)                 THEN
          NCMOHL (   8,NSATEM) = NCMOHL (   8,NSATEM) +
     &     NO1DVLVA*NO1DVVAA

!*       11.2.4.1 RETRIEVED VALUES OF:
!                  1. PRESSURE
!                  2. TEMPERATURES
!                  3. SPECIFIC HUMIDITIES
!                  4. SPECIFIC HUMIDITIES

          NCM1DVPA =  1
          NCM1DVT1A=  2
          NCM1DVT2A=  3
          NCM1DVQ1A=  4
          NCM1DVQ2A=  5
          NCM1DVO1A=  6
          NCM1DVO2A=  7

          IROFSET  = IROFSET + NO1DVLVA*NO1DVVAA
          ITOFSET  = ITOFSET + NO1DVLVA*NO1DVVAA
        ENDIF
      ENDIF

!*      11.2.5      BIAS CORRECTION SECTION

      IF(LATOVOH)                 THEN
        IF(LATBICO)                 THEN
          NCMOHL (   8,NSATEM) = NCMOHL(   8,NSATEM) + 16 
          NCM1BCP1A = ITOFSET + 1
          NCM1BCP2A = ITOFSET + 2
          NCM1BCP3A = ITOFSET + 3
          NCM1BCP4A = ITOFSET + 4
          NCM1BCP5A = ITOFSET + 5
          NCM1BCP6A = ITOFSET + 6
          NCM1BCP7A = ITOFSET + 7
          NCM1BCP8A = ITOFSET + 8
          NCM1BCP9A = ITOFSET + 9
          NCM1BCP10A= ITOFSET + 10 
          NCM1BCP11A= ITOFSET + 11 
          NCM1BCP12A= ITOFSET + 12 
          NCM1BCP13A= ITOFSET + 13 
          NCM1BCP14A= ITOFSET + 14 
          NCM1BCP15A= ITOFSET + 15 
          NCM1BCP16A= ITOFSET + 16 

          IROFSET  = IROFSET + 16 
          ITOFSET  = ITOFSET + 16
        ENDIF
      ENDIF

!*       11.2.6   MODEL PROFILE (START WORD)

      IF(LATOVOH)                 THEN
        IF(LMODPRF.AND.LMPSATEM)    THEN
          NCMOHL (   8,NSATEM) = NCMOHL (   8,NSATEM) +
     &     NOMODSV + NOMODUV*NOMODLV

          NCMMOPR(   8,NSATEM) =  ITOFSET + 1

          IROFSET  = IROFSET + NOMODSV + NOMODUV*NOMODLV
          ITOFSET  = ITOFSET + NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!       12.       PAOB
!                 ----
!                 AT THE MOMENT THERE ARE 2 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      12.0      LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NPAOCT
        NCMOHL (JSET,NPAOB ) =  2
        NCMOHIL(JSET,NPAOB ) =  2
        IF(LMODPRF.AND.LMPPAOB )    THEN
          NCMOHL(JSET,NPAOB ) =  NCMOHL(JSET,NPAOB ) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      12.1      INTEGER PART


!*      12.1.1    INSTRUMENT SPECIFICATION

      DO JSET = 1 , NPAOCT
        NCMINS(JSET,NPAOB ) = 1
      ENDDO

!*      12.1.2    EVENTS

      DO JSET = 1 , NPAOCT
        NCMREV2(JSET,NPAOB ) = 2
      ENDDO

!*      12.2      REAL PART


!*      12.2.1    MODEL PROFILE (START WORD)

      DO JSET = 1 , NPAOCT
        NCMMOPR(JSET,NPAOB ) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!       13.       SCATTEROMETER
!                 -------------
!                 AT THE MOMENT THERE ARE 5 (+MODEL PROF.) ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)
!                 3. SATELLITE TRACK
!                 4. CELL NO.
!                 5. PRODUCT FLAG


!*      13.0       LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NSCACT
        NCMOHL (JSET,NSCATT) =  2 + 3
        NCMOHIL(JSET,NSCATT) =  4
        IF(LMODPRF.AND.LMPSCAT )    THEN
          NCMOHL(JSET,NSCATT) =  NCMOHL(JSET,NSCATT) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      13.1       INTEGER PART


!*      13.1.1     INSTRUMENT SPECIFICATION

      DO JSET = 1 , NSCACT
        NCMINS(JSET,NSCATT) = 1
      ENDDO

!*      13.1.2     EVENTS

      DO JSET = 1 , NSCACT
        NCMREV2(JSET,NSCATT) = 2
      ENDDO

!*      13.1.3     CELL NO.

      NCMSCCNO  =   3

!*      13.1.4     PRODUCT FLAG

      NCMSCPFL  =   4

!*      13.2       REAL PART


!*      13.2.1     SATELLITE TRACK

      NCMSCSAT  =   5

!*      13.2.2     MODEL PROFILE (START WORD)

      DO JSET = 1 , NSCACT
        NCMMOPR(JSET,NSCATT) =  6
      ENDDO
!*
!-----------------------------------------------------------------------

!       14.       RAW RADIANCE
!                 ------------
!                 AT THE MOMENT THERE ARE 2 ENTRIES:
!                 1. INSTRUMENT SPECIFICATION
!                 2. REPORT EVENTS (PART 2)


!*      14.0       LEN. OF OPTIONAL PART HEADER

      DO JSET = 1 , NRARCT
        NCMOHL (JSET,NRARAD) =  2
        NCMOHIL(JSET,NRARAD) =  2
        IF(LMODPRF.AND.LMPRRAWR)    THEN
          NCMOHL(JSET,NRARAD) =  NCMOHL(JSET,NRARAD) +
     &     NOMODSV + NOMODUV*NOMODLV
        ENDIF
      ENDDO

!*      14.1       INTEGER PART


!*      14.1.1     INSTRUMENT SPECIFICATION

      DO JSET = 1 , NRARCT
        NCMINS(JSET,NRARAD) = 1
      ENDDO

!*      14.1.2     EVENTS

      DO JSET = 1 , NRARCT
        NCMREV2(JSET,NRARAD) = 2
      ENDDO

!*      14.2        REAL PART


!*      14.2.1     MODEL PROFILE (START WORD)

      DO JSET = 1 , NRARCT
        NCMMOPR(JSET,NRARAD) =  3
      ENDDO
!*
!-----------------------------------------------------------------------

!        15.      PACKED INFO. FORMAT
!                 -------------------

      CALL SUCMAHOP(KMDI)
!*
!-----------------------------------------------------------------------

!        16.      RETURN
!                 ------

      RETURN
      END SUBROUTINE SUCMAHO
