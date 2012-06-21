      SUBROUTINE PRSSMIFB(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE PRSSMIFB - SSMI/TRMM "PRESAT" FEEDBACK

!        D. VASILJEVIC     ECMWF     18/4/95

!     PURPOSE
!     -------

!        SSMI/TRMM "PRESAT" FEEDBACK TO PRODUCE BUFR FEEDBACK RECORD

!**   INTERFACE
!     ---------

!        CALL PRSSMIFB(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
!                      KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                      KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
!                      KDIM1,KDIM2,KVLENO,
!                      PCMAREP,KCMAREP                         )
!     WHERE:
!            LDTAKEN = REPORT TAKEN SWITCH
!            KBOBTYP = BUFR OBS. TYPE
!            KBCDTYP = BUFR SUB TYPE
!            KCOBTYP = CMA OBS. TYPE
!            KCCDTYP = CMA CODE TYPE
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KEY     = BUFR KEY
!            KTDLSTI = INPUT NON EXPANDED BUFR DESCRIPTORS
!            KTDLENI = LEN. OF KTDLSTI
!            KTDEXPI = INPUT EXPANDED BUFR DESCRIPTORS
!            KTDEXLI = LEN. OF KTDEXPI
!            KTDLSTO = OUTPUT NON EXPANDED BUFR DESCRIPTORS
!            KTDLENO = LEN. OF KTDLSTO
!            KTDEXPO = OUTPUT EXPANDED BUFR DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXPO
!            PVALUES = EXPANDED BUFR VALUES
!            CDNAMES = EXPANDED BUFR NAMES
!            CDUNITS = EXPANDED BUFR UNITS
!            CDVALS  = EXPANDED BUFR CHARACTER VALUES
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            KVLENO  = VALUES ARRAY LEN.
!            PCMAREP = CMA REPORT
!            KCMAREP = CMA REPORT

!        PRSSMIFB IS CALLED BY SUBROUTINE SSMISOUT/TRMMOUT

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR SSMI/TRMM "PRESAT"
!     FEEDBACK RECORD IS BUILT UP FROM THE CMA REPORT.
!        IN ORDER TO PACK MANY REPORTS INTO A SINGLE BUFR RECORD, THEY
!     MUST ALL BE THE SAME LENGTH. ACCORDINGLY, WHENEVER THERE IS A DATA
!     PRESENT INDICATOR ARRAY, ALL VALUES ARE DEFINED TO BE PRESENT,
!     AND THE MISSING DATA INDICATOR IS SUPPLIED WHERE NECESSARY.


!     EXTERNALS
!     ---------

!        BUOCTMAP- MAP BUFR OBS./CODE TYPES
!        ENDRUN  - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBUFRLN  ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPDREP   ,NBTORASP
      USE YOMCMA   , ONLY : NMXSSMCH ,NMXCRL   ,NO1DVLVS ,NO1DVVAS ,
     &            NO1DSLVS ,LSSMIOH  ,LSS1DVA  ,LSS1DSL  ,LSS1DUL  ,
     &            NMXTRMCH
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,RMDI     ,EPSMAC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMHLN   ,NCMBLN   ,
     &            NCMLAT   ,NCMLON   ,NCM11DSS ,NCM11DLS ,NCMSSMST ,
     &            NCM1DSTQ ,NCM1DNIT ,NCM1DFIN ,NCMIES   ,NCMSSISI ,
     &            NCM1DERR ,NCMSSERR ,NCM1DREP ,NCM1DREW ,NCM1DREC ,
     &            NCMIEREP ,NCMIEREW ,NCMIEREC ,NCM1BPS  ,NCM1BSTS ,
     &            NCM1B2TS ,NCM1B2QS ,NCM1BPWS ,NCM1BCLS ,NCM1BSUS ,
     &            NCM1BSVS ,NCM1A2QS ,NCM1APWS ,NCM1ACLS ,NCM1ASWS ,
     &            NCMSIPWS ,NCMSICLS ,NCMSISWS ,NCM1DVPS ,NCM1DVBT ,
     &            NCM1DVAT ,NCM1DVBQ ,NCM1DVAQ ,NCM1DVBC ,NCM1DVAC
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPPP   ,NCMRBLN  ,
     &            NCM1DVC  ,NCMS1DVC ,NCMSSRB  ,NCMSSRDE
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMIOD   , ONLY : NOUT
      USE YOMFDBAC , ONLY : LPRESSFD ,LPRESSBI ,LSS1DUF   ,LSS1DSF  ,
     &            LSS1DVCF ,LSS1DVF  ,LNEWSTSPD
      USE YOMBOCTP , ONLY : NBOTSATS ,NBSSSTTR

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM     )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (KDIM1,KDIM2)


!-----------------------------------------------------------------------

      REAL
     & PVALUES(NPVALS     )

     & ,PCMAREP(NMXCRL     )

!-----------------------------------------------------------------------

      INTEGER
     & KSUP    (NPSUP        ) , KSEC0  (NPSEC0       ) , KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2       ) , KSEC3  (NPSEC3       ) , 
     &  KSEC4 (NPSEC4)
     & ,KEY     (NPKEY        )

     & ,KTDLSTI (NPELEM       ) , KTDEXPI(NPELEM       )
     & ,KTDLSTO (NPELEM       ) , KTDEXPO(NPELEM       )

     & ,KDATA   (NPDREP       )

     & ,KCMAREP (NMXCRL       )

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!        0.             PRESET
!                       ------


!*          0.1         PRESET LOCAL VARIABLES

      ZLAT     = PCMAREP(NCMLAT)*RDEGREE
      ZLON     = PCMAREP(NCMLON)*RDEGREE

      IMAXCH   = NMXSSMCH
      IF(KBOBTYP.EQ.NBOTSATS.AND.KBCDTYP.EQ.NBSSSTTR) THEN
        IMAXCH = NMXTRMCH
      ENDIF

!*          0.2         VARIOUS PRESETS


!*          0.2.1       BUFR TYPE/SUB-TYPE MAPPING

      IBOTSQN = NMDI
      IBSTSQN = NMDI
      CALL BUOCTMAP(NOUT,
     &              'CODETOSQ',KBOBTYP ,KBCDTYP ,IBOTSQN,IBSTSQN)

!*          0.2.2       SOME BUFR REPORT POINTERS/LIMITS

      ILIM = NBUFRLN (IBSTSQN,IBOTSQN)
      IRSP = NBTORASP(IBSTSQN,IBOTSQN)

!*          0.2.3        ORIGINATING CENTRE AND APPLICATIONS

      ZCENTRE= 98.

!*          0.2.3.1      GENERAL APPLICATIONS

      IF(L3DVAR)       THEN
        ZAPLIC = 61.
      ELSE
        ZAPLIC = 65.
      ENDIF

!*          0.2.3.2      "SSMI/TRMM" PRESAT APPLICATIONS

      ZPRESAPL = 80.
      ZPRESSAP = 84.

!*          0.2.3.3      1D VAR APPLICATIONS

      Z1DVAAPL = 80.

!*          0.2.3.4      DESCRIPTORS

      WRITE(CLDESC1,'(''101'',I3.3)') IMAXCH
      READ (CLDESC1,'(I6.6)')         IAUXDES1
      WRITE(CLDESC2,'(''101'',I3.3)') ILIM
      READ (CLDESC2,'(I6.6)')         IAUXDES2

!*
!-----------------------------------------------------------------------

!        1.             1D VAR RETRIEVED TEMPERATURES
!                       -----------------------------

!*
!-----------------------------------------------------------------------

!        2.             DIFFERENCES STATS./BIT MAP
!                       --------------------------

      IF(.NOT.LNEWSTSPD.AND.
     &   (LPRESSBI.OR.LPRESSFD))     THEN
        KTDLSTO (KTDLENO+ 1) = 225000
        KTDLSTO (KTDLENO+ 2) = 236000
!       KTDLSTO (KTDLENO+ 3) = 101060
        KTDLSTO (KTDLENO+ 3) = IAUXDES2
        KTDLSTO (KTDLENO+ 4) = 031031
        KTDLENO = KTDLENO + 4

!*          2.2         VALUES

        PVALUES(KVLENO+ 1) = RMDB
        PVALUES(KVLENO+ 2) = RMDB
        KVLENO = KVLENO + 2

        DO JDPI =  1 ,  IRSP-1
          PVALUES(KVLENO+JDPI) = 1.
        ENDDO

        DO JDPI = IRSP , IRSP+IMAXCH-1
          PVALUES(KVLENO+JDPI) = 0.
        ENDDO

        DO JDPI =IRSP+IMAXCH , ILIM
          PVALUES(KVLENO+JDPI) = 1.
        ENDDO

        KVLENO = KVLENO + ILIM
      ENDIF

!*
!-----------------------------------------------------------------------

!        3.             "PRESAT" DIFFERENCES
!                       --------------------
!!!!! TEMPORARY SOLUTION !!!!!

!*          3.1         LOOP OVER 3 DIFFERENCES

      IF(.NOT.LNEWSTSPD)   THEN
        LLDESOP= .TRUE.
        IPOINTDE = NCMFBL + NCMRBLN + NCMSSRB
        DO JPDIF = 1 , 2

!*          3.2         DEFINE APPLICATION DEPENDING ON DIF. NO.

!*          3.2.1       'FINAL' DEPARTURE

          IF(JPDIF.EQ.     1)     THEN
            IF(LPRESSFD)                  THEN
              ZPRESAPL = 80.
              IPOINTDE = NCMFBL + NCMRBLN + NCMSSRDE
            ELSE
              GO TO 360
            ENDIF

!*          3.2.2       ESTIMATED BIAS

          ELSEIF(JPDIF.EQ.     2)     THEN
            IF(LPRESSBI)                  THEN
              ZPRESAPL = 82.
              IPOINTDE = NCMFBL + NCMRBLN + NCMSSRB
            ELSE
              GO TO 360
            ENDIF
          ENDIF

!*          3.3         DESCRIPTORS
          IF(.NOT.LLDESOP)         THEN
            KTDLSTO (KTDLENO+ 1) = 225000
            KTDLSTO (KTDLENO+ 2) = 237000
            KTDLENO = KTDLENO + 2
          ENDIF
          KTDLSTO (KTDLENO+ 1) = 001031
          KTDLSTO (KTDLENO+ 2) = 001032
          KTDLSTO (KTDLENO+ 3) = 008024
!         KTDLSTO (KTDLENO+ 4) = 101007
          KTDLSTO (KTDLENO+ 4) = IAUXDES1
          KTDLSTO (KTDLENO+ 5) = 225255
          KTDLENO = KTDLENO + 5


!*          3.4         VALUES

          IF(.NOT.LLDESOP)       THEN
            PVALUES(KVLENO+ 1) = RMDB
            PVALUES(KVLENO+ 2) = RMDB
            KVLENO = KVLENO + 2
          ENDIF
          PVALUES(KVLENO+ 1) = ZCENTRE
          PVALUES(KVLENO+ 2) = ZPRESAPL
          PVALUES(KVLENO+ 3) = 32.
          KVLENO = KVLENO + 3

          DO JVAL = 1 , IMAXCH
            PVALUES(KVLENO+JVAL) = RMDB
          ENDDO

          DO JBL  = KCMAREP(NCMHLN),KCMAREP(NCMRLN)-1,KCMAREP(NCMBLN )
           IF(KCMAREP(JBL+NCMVNM).EQ.NVNUMB( 50))      THEN
             IF(PCMAREP(JBL+NCMPPP).EQ.RMDI)             THEN
               WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRSSMIFB'')')
               WRITE(NOUT,'('' CHANNEL NO. MISSING'')')
               CALL ENDRUN
             ELSE
               ICHNO = NINT(PCMAREP(JBL+NCMPPP))
               IF(ICHNO.LT.      1.OR.
     &          ICHNO.GT.IMAXCH   )                    THEN
                 WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRSSMIFB'')')
                 WRITE(NOUT,'('' NOT KNOWN CHANNEL NO.:'',I10)') ICHNO
                 CALL ENDRUN
               ENDIF
               IF(PCMAREP(JBL+IPOINTDE).NE.RMDI)           THEN
                 PVALUES(KVLENO+ICHNO) = PCMAREP(JBL+IPOINTDE)
               ENDIF
             ENDIF
           ENDIF
          ENDDO

          KVLENO = KVLENO + IMAXCH

!*          3.5         SET OPENED DESCRIPTORS TO FALSE

          LLDESOP = .FALSE.

!*          3.6         CLOSE THE LOOP

 360    CONTINUE
        ENDDO
      ENDIF

!*
!-----------------------------------------------------------------------

!        4.             1D VAR RETRIEVAL
!                       ----------------


!*          4.1         UPPERAIR LEVELS/VARIABLES

      IF(LSSMIOH.AND.LSS1DUL.AND.LSS1DUF)  THEN

!*          4.1.1       DESCRIPTORS

        INO1DVLV = NO1DVLVS
        KTDLSTO (KTDLENO+ 1) = 001031
        KTDLSTO (KTDLENO+ 2) = 001032
        KTDLSTO (KTDLENO+ 3) = 235000
!       WRITE(CLDESC,'(''105'',I3.3)') INO1DVLV
        WRITE(CLDESC,'(''1'',I2.2,I3.3)') NO1DVVAS+12,INO1DVLV
        READ (CLDESC,'(I6.6)')         IAUXDES
        KTDLSTO (KTDLENO+ 4) = IAUXDES
!        PRESSURE
        KTDLSTO (KTDLENO+ 5) = 201131
        KTDLSTO (KTDLENO+ 6) = 202129
        KTDLSTO (KTDLENO+ 7) = 007004
        KTDLSTO (KTDLENO+ 8) = 202000
        KTDLSTO (KTDLENO+ 9) = 201000
!        TEMPERATURE (BACKGROUND/1D VAR ADJUSTED)
        KTDLSTO (KTDLENO+10) = 201132
        KTDLSTO (KTDLENO+11) = 202129
        KTDLSTO (KTDLENO+12) = 012001
        KTDLSTO (KTDLENO+13) = 012001
        KTDLSTO (KTDLENO+14) = 201000
        KTDLSTO (KTDLENO+15) = 202000
!        SPECIFIC HUMIDITIES (BACKGROUND/1D VAR ADJUSTED)
        KTDLSTO (KTDLENO+16) = 201135
        KTDLSTO (KTDLENO+17) = 202130
        KTDLSTO (KTDLENO+18) = 013001
        KTDLSTO (KTDLENO+19) = 013001
        KTDLSTO (KTDLENO+20) = 201000
        KTDLSTO (KTDLENO+21) = 202000
!        CLOUD LIQUIED WATER (BACKGROUND/1D VAR ADJUSTED)
        KTDLSTO (KTDLENO+22) = 013201
        KTDLSTO (KTDLENO+23) = 013201
        KTDLENO = KTDLENO + 23

!*          4.1.2       VALUES

        PVALUES(KVLENO+ 1) = ZCENTRE
        PVALUES(KVLENO+ 2) = Z1DVAAPL
        PVALUES(KVLENO+ 3) = RMDB
        KVLENO = KVLENO + 3

        DO J1DL = 1 , INO1DVLV*NO1DVVAS
          PVALUES(KVLENO+J1DL) = RMDB
        ENDDO

!*          4.1.2.1     LOOP OVER UPPERAIR LEVELS/VARIABLES

        ISTART = NCMFHL + NCM11DLS - 1
        DO JLEV = 1 , NO1DVLVS
          ILEV   = JLEV - 1
          IVARPO = ILEV * NO1DVVAS
          ILEVOFF= ILEV * NO1DVVAS
!        PRESSURE
          IPPPOIN = NCM1DVPS + ILEVOFF
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+1) = PCMAREP(ISTART+IPPPOIN)
          ENDIF
!        BACKGROUND TEMPERATURE
          ITBPOIN = NCM1DVBT + ILEVOFF
          IF(PCMAREP(ISTART+ITBPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+2) = PCMAREP(ISTART+ITBPOIN)
          ENDIF
!        1D VAR TEMPERATURE
          ITAPOIN = NCM1DVAT + ILEVOFF
          IF(PCMAREP(ISTART+ITAPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+3) = PCMAREP(ISTART+ITAPOIN)
          ENDIF
!        BACKGROUND SPECIFIC HUMIDITY
          IQBPOIN = NCM1DVBQ + ILEVOFF
          IF(PCMAREP(ISTART+IQBPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+4) = PCMAREP(ISTART+IQBPOIN)
          ENDIF
!        1D VAR SPECIFIC HUMIDITY
          IQAPOIN = NCM1DVAQ + ILEVOFF
          IF(PCMAREP(ISTART+IQAPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+5) = PCMAREP(ISTART+IQAPOIN)
          ENDIF
!        BACKGROUND CLOUD LIQUED WATER
          ICBPOIN = NCM1DVBC + ILEVOFF
          IF(PCMAREP(ISTART+ICBPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+6) = PCMAREP(ISTART+ICBPOIN)
          ENDIF
!        1D VAR CLOUD LIQUED WATER
          ICAPOIN = NCM1DVAC + ILEVOFF
          IF(PCMAREP(ISTART+ICAPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+IVARPO+7) = PCMAREP(ISTART+ICAPOIN)
          ENDIF
        ENDDO

        KVLENO = KVLENO + NO1DVLVS*NO1DVVAS
      ENDIF

!*          4.2         SINGLE LEVEL VARIABLES

      IF(LSSMIOH.AND.LSS1DSL.AND.LSS1DSF)       THEN

!*          4.2.1       DESCRIPTORS

        INO1DVLV = 1
        KTDLSTO (KTDLENO+ 1) = 001031
        KTDLSTO (KTDLENO+ 2) = 001032
        KTDLSTO (KTDLENO+ 3) = 235000
!        WRITE(CLDESC,'(''105'',I3.3)') INO1DVLV
        WRITE(CLDESC,'(''1'',I2.2,I3.3)') NO1DSLVS+20,INO1DVLV
        READ (CLDESC,'(I6.6)')         IAUXDES
        KTDLSTO (KTDLENO+ 4) = IAUXDES
!        PRESSURE
        KTDLSTO (KTDLENO+ 5) = 201131
        KTDLSTO (KTDLENO+ 6) = 202129
        KTDLSTO (KTDLENO+ 7) = 007004
        KTDLSTO (KTDLENO+ 8) = 202000
        KTDLSTO (KTDLENO+ 9) = 201000
!        SKIN TEMPERATURE (BACKGROUND)
        KTDLSTO (KTDLENO+10) = 201132
        KTDLSTO (KTDLENO+11) = 202129
        KTDLSTO (KTDLENO+12) = 012061
!        2M TEMPERATURE (BACKGROUND)
        KTDLSTO (KTDLENO+13) = 012004
        KTDLSTO (KTDLENO+14) = 202000
        KTDLSTO (KTDLENO+15) = 201000
!        2M Q (BACKGROUND/1D VAR ADJUSTED)
        KTDLSTO (KTDLENO+16) = 201135
        KTDLSTO (KTDLENO+17) = 202130
        KTDLSTO (KTDLENO+18) = 013199
        KTDLSTO (KTDLENO+19) = 013199
        KTDLSTO (KTDLENO+20) = 202000
        KTDLSTO (KTDLENO+21) = 201000
!        TOTAL PWC (BACKGROUND/1D VAR ADJUSTED SSMI/TRMM INDEPENDENT EST.)
        KTDLSTO (KTDLENO+22) = 201141
        KTDLSTO (KTDLENO+23) = 202132
        KTDLSTO (KTDLENO+24) = 013016
        KTDLSTO (KTDLENO+25) = 013016
        KTDLSTO (KTDLENO+26) = 013016
        KTDLSTO (KTDLENO+27) = 202000
        KTDLSTO (KTDLENO+28) = 201000
!        CLOUD LIQUIED WATER PATH (BACKGROUND/1D VAR ADJUSTED/
!                               SSMI/TRMM INDEPENDENT EST.) - NOT DONE
        KTDLSTO (KTDLENO+29) = 013205
        KTDLSTO (KTDLENO+30) = 013205
        KTDLSTO (KTDLENO+31) = 013205
!        10m U/WIND FORCE (BACKGROUND U AND V/1D VAR ADJUSTED 10M
!                       FORCE/SSMI/TRMM INDEPENDENT EST. 10M FORCE)
        KTDLSTO (KTDLENO+32) = 011192
        KTDLSTO (KTDLENO+33) = 011193
        KTDLSTO (KTDLENO+34) = 201138
        KTDLSTO (KTDLENO+35) = 202131
        KTDLSTO (KTDLENO+36) = 011012
        KTDLSTO (KTDLENO+37) = 011012
        KTDLSTO (KTDLENO+38) = 202000
        KTDLSTO (KTDLENO+39) = 201000
        KTDLENO = KTDLENO + 39

!*          4.2.2       VALUES

        PVALUES(KVLENO+ 1) = ZCENTRE
        PVALUES(KVLENO+ 2) = Z1DVAAPL
        PVALUES(KVLENO+ 3) = RMDB
        KVLENO = KVLENO + 3

        DO J1DL = 1 , NO1DSLVS
          PVALUES(KVLENO+J1DL) = RMDB
        ENDDO

!*          4.2.2.2     SINGLE (SURFACE) VARIABLES

        ISTART = NCMFHL + NCM11DSS - 1
!        PRESSURE
        IF(PCMAREP(ISTART+NCM1BPS ).NE.RMDI)      THEN
          PVALUES(KVLENO+ 1) = PCMAREP(ISTART+NCM1BPS)
        ENDIF
!        SKIN TEMPERATURE
        IF(PCMAREP(ISTART+NCM1BSTS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 2) = PCMAREP(ISTART+NCM1BSTS)
        ENDIF
!        2M TEMPERATURE
        IF(PCMAREP(ISTART+NCM1B2TS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 3) = PCMAREP(ISTART+NCM1B2TS)
        ENDIF
!        2M Q
        IF(PCMAREP(ISTART+NCM1B2QS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 4) = PCMAREP(ISTART+NCM1B2QS)
        ENDIF
        IF(PCMAREP(ISTART+NCM1A2QS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 5) = PCMAREP(ISTART+NCM1A2QS)
        ENDIF
!        TOTAL PWC
        IF(PCMAREP(ISTART+NCM1BPWS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 6) = PCMAREP(ISTART+NCM1BPWS)
        ENDIF
        IF(PCMAREP(ISTART+NCM1APWS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 7) = PCMAREP(ISTART+NCM1APWS)
        ENDIF
        IF(PCMAREP(ISTART+NCMSIPWS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 8) = PCMAREP(ISTART+NCMSIPWS)
        ENDIF
!        CLOUD LIQUID WATER PATH
        IF(PCMAREP(ISTART+NCM1BCLS).NE.RMDI)      THEN
          PVALUES(KVLENO+ 9) = PCMAREP(ISTART+NCM1BCLS)
        ENDIF
        IF(PCMAREP(ISTART+NCM1ACLS).NE.RMDI)      THEN
          PVALUES(KVLENO+10) = PCMAREP(ISTART+NCM1ACLS)
        ENDIF
        IF(PCMAREP(ISTART+NCMSICLS).NE.RMDI)      THEN
          PVALUES(KVLENO+11) = PCMAREP(ISTART+NCMSICLS)
        ENDIF
!        10M WIND SPEED
        IF(PCMAREP(ISTART+NCM1BSUS).NE.RMDI)      THEN
          PVALUES(KVLENO+12) = PCMAREP(ISTART+NCM1BSUS)
        ENDIF
        IF(PCMAREP(ISTART+NCM1BSVS).NE.RMDI)      THEN
          PVALUES(KVLENO+13) = PCMAREP(ISTART+NCM1BSVS)
        ENDIF
        IF(PCMAREP(ISTART+NCM1ASWS).NE.RMDI)      THEN
          PVALUES(KVLENO+14) = PCMAREP(ISTART+NCM1ASWS)
        ENDIF
        IF(PCMAREP(ISTART+NCMSISWS).NE.RMDI)      THEN
          PVALUES(KVLENO+15) = PCMAREP(ISTART+NCMSISWS)
        ENDIF

        KVLENO = KVLENO + NO1DSLVS
      ENDIF

!*          4.3         COST

      IF(LSS1DVCF)       THEN
!       IPOINTCO = (NCMFBL+NCMRBLN+NCM1DVC) - 1
        IPOINTCO = (NCMFBL+NCMRBLN+NCMS1DVC)

!*          4.3.1       DESCRIPTORS

        WRITE(CLDESC,'(''101'',I3.3)') IMAXCH
        READ (CLDESC,'(I6.6)')         IAUXDES
!       KTDLSTO (KTDLENO+ 1) = 101007
        KTDLSTO (KTDLENO+ 1) = IAUXDES
        KTDLSTO (KTDLENO+ 2) = 033213
        KTDLENO = KTDLENO + 2

!*          4.3.2       VALUES

        DO JCOS = 1 , IMAXCH
          PVALUES(KVLENO+JCOS) = RMDB
        ENDDO

        DO JBL  = KCMAREP(NCMHLN),KCMAREP(NCMRLN)-1,KCMAREP(NCMBLN )
          IF(KCMAREP(JBL+NCMVNM).EQ.NVNUMB( 50))      THEN
            IF(PCMAREP(JBL+NCMPPP).EQ.RMDI)             THEN
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRSSMIFB'')')
              WRITE(NOUT,'('' CHANNEL NO. MISSING'')')
              CALL ENDRUN
            ELSE  
              ICHNO = NINT(PCMAREP(JBL+NCMPPP))
              IF(ICHNO.LT.      1.OR.
     &           ICHNO.GT.IMAXCH   )                    THEN
                WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRSSMIFB'')')
                WRITE(NOUT,'('' NOT KNOWN CHANNEL NO.:'',I10)') ICHNO
                CALL ENDRUN
              ENDIF
              IF(PCMAREP(JBL+IPOINTCO).NE.RMDI)           THEN
                PVALUES(KVLENO+ICHNO) = PCMAREP(JBL+IPOINTCO)
              ENDIF
            ENDIF
          ENDIF
        ENDDO

        KVLENO = KVLENO + IMAXCH
      ENDIF

!*          4.4         1D VAR SSMI/TRMM-INDEPENDENT RELATED PARAMETERS
!                       1. 1D VAR SURFACE TYPE QC
!                       2. SSMI/TRMM-INDEPENDENT SURFACE TYPE QC
!                       3. 1D VAR NO. OF ITERATIONS FOR CONVERGENCE
!                       4. 1D VAR FAILURE INDICATOR
!                       5. 1D VAR ESTIMATE OF SCATTERING
!                       6. SSM/I INDEPENDENT SCATTERING INDEX
!                       7. 1D VAR ESTIMATE OF RAIN RATE (MM/H)
!                       8. SSMI/TRMM INDEPENDENT ESTIMATE OF RAIN RATE
!                       9. TPW 1D VAR RETRIEVED ERRORS
!                      10. WIND SPEED 1D VAR RETRIEVED ERRORS
!                      11. CLOUD LIQUIED WATER PATH 1D VAR RETRIEVED
!                          ERRORS
!                      12. TPW INDEPENDENT ESTIMATE OF ERRORS
!                      13. WIND SPEED INDEPENDENT ESTIMATE OF ERRORS
!                      14. CLOUD LIQUIED WATER PATH INDEPENDENT
!                          ESTIMATE ERRORS

      IF(LSSMIOH.AND.LSS1DVA.AND.LSS1DVF)       THEN
        ISTART = NCMFHL

!*          4.4.1       DESCRIPTORS

        KTDLSTO (KTDLENO+ 1) = 033216
        KTDLSTO (KTDLENO+ 2) = 013202
        KTDLSTO (KTDLENO+ 3) = 033212
        KTDLSTO (KTDLENO+ 4) = 033217
        KTDLSTO (KTDLENO+ 5) = 033218
        KTDLSTO (KTDLENO+ 6) = 033219
        KTDLSTO (KTDLENO+ 7) = 013203
        KTDLSTO (KTDLENO+ 8) = 013204
        KTDLSTO (KTDLENO+ 9) = 201135
        KTDLSTO (KTDLENO+10) = 202130
        KTDLSTO (KTDLENO+11) = 033199
        KTDLSTO (KTDLENO+12) = 011210
        KTDLSTO (KTDLENO+13) = 202000
        KTDLSTO (KTDLENO+14) = 201000
        KTDLSTO (KTDLENO+15) = 013210
        KTDLSTO (KTDLENO+16) = 201135
        KTDLSTO (KTDLENO+17) = 202130
        KTDLSTO (KTDLENO+18) = 013211
        KTDLSTO (KTDLENO+19) = 011211
        KTDLSTO (KTDLENO+20) = 202000
        KTDLSTO (KTDLENO+21) = 201000
        KTDLSTO (KTDLENO+22) = 013212
        KTDLENO = KTDLENO + 22

!*          4.4.2       VALUES

        PVALUES(KVLENO+ 1) = RMDB
        PVALUES(KVLENO+ 2) = RMDB
        PVALUES(KVLENO+ 3) = RMDB
        PVALUES(KVLENO+ 4) = RMDB
        PVALUES(KVLENO+ 5) = RMDB
        PVALUES(KVLENO+ 6) = RMDB
        PVALUES(KVLENO+ 7) = RMDB
        PVALUES(KVLENO+ 8) = RMDB
        PVALUES(KVLENO+ 9) = RMDB
        PVALUES(KVLENO+10) = RMDB
        PVALUES(KVLENO+11) = RMDB
        PVALUES(KVLENO+12) = RMDB
        PVALUES(KVLENO+13) = RMDB
        PVALUES(KVLENO+14) = RMDB

        IF(PCMAREP(ISTART+NCM1DSTQ).NE.RMDI)   THEN
          PVALUES(KVLENO+ 1) = PCMAREP(ISTART+NCM1DSTQ)
        ENDIF

        IF(PCMAREP(ISTART+NCMSSMST).NE.RMDI)   THEN
          PVALUES(KVLENO+ 2) = PCMAREP(ISTART+NCMSSMST)
        ENDIF

        IF(PCMAREP(ISTART+NCM1DNIT).NE.RMDI)   THEN
          PVALUES(KVLENO+ 3) = PCMAREP(ISTART+NCM1DNIT)
        ENDIF

        IF(PCMAREP(ISTART+NCM1DFIN).NE.RMDI)   THEN
          PVALUES(KVLENO+ 4) = PCMAREP(ISTART+NCM1DFIN)
        ENDIF

        IF(PCMAREP(ISTART+NCMIES  ).NE.RMDI)   THEN
          PVALUES(KVLENO+ 5) = PCMAREP(ISTART+NCMIES  )
        ENDIF

        IF(PCMAREP(ISTART+NCMSSISI).NE.RMDI)   THEN
          PVALUES(KVLENO+ 6) = PCMAREP(ISTART+NCMSSISI)
        ENDIF

        IF(PCMAREP(ISTART+NCM1DERR).NE.RMDI)   THEN
          PVALUES(KVLENO+ 7) = PCMAREP(ISTART+NCM1DERR)
        ENDIF

        IF(PCMAREP(ISTART+NCMSSERR).NE.RMDI)   THEN
          PVALUES(KVLENO+ 8) = PCMAREP(ISTART+NCMSSERR)
        ENDIF

        IF(PCMAREP(ISTART+NCM1DREP).NE.RMDI)   THEN
          PVALUES(KVLENO+ 9) = PCMAREP(ISTART+NCM1DREP)
        ENDIF

        IF(PCMAREP(ISTART+NCM1DREW).NE.RMDI)   THEN
          PVALUES(KVLENO+10) = PCMAREP(ISTART+NCM1DREW)
        ENDIF

        IF(PCMAREP(ISTART+NCM1DREC).NE.RMDI)   THEN
          PVALUES(KVLENO+11) = PCMAREP(ISTART+NCM1DREC)
        ENDIF

        IF(PCMAREP(ISTART+NCMIEREP).NE.RMDI)   THEN
          PVALUES(KVLENO+12) = PCMAREP(ISTART+NCMIEREP)
        ENDIF

        IF(PCMAREP(ISTART+NCMIEREW).NE.RMDI)   THEN
          PVALUES(KVLENO+13) = PCMAREP(ISTART+NCMIEREW)
        ENDIF

        IF(PCMAREP(ISTART+NCMIEREC).NE.RMDI)   THEN
          PVALUES(KVLENO+14) = PCMAREP(ISTART+NCMIEREC)
        ENDIF

        KVLENO = KVLENO + 14
      ENDIF
!*
!-----------------------------------------------------------------------

!         5.            PRESAT SUMMARY
!                       --------------

!*
!-----------------------------------------------------------------------

!         6.            OBS. TAKEN
!                       ----------

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         7.            RETURN
!                       ------

      RETURN
      END SUBROUTINE PRSSMIFB
