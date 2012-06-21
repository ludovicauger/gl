      SUBROUTINE ATOVPRESA(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KEY,
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS,KDATA,
     &                    KDIM1,KDIM2,KVLENO,
     &                    PCMAREP,KCMAREP                         )

!**** SUBROUTINE ATOVPRESA - "PRESET" FEEDBACK

!        D. VASILJEVIC     ECMWF     18/4/95

!     PURPOSE
!     -------

!        "PRESET" FEEDBACK TO PRODUCE BUFR FEEDBACK RECORD

!**   INTERFACE
!     ---------

!        CALL ATOVPRESA(LDTAKEN,KBOBTYP,KBCDTYP,KCOBTYP,KCCDTYP,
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

!        ATOVPRESA IS CALLED BY SUBROUTINE HRESTOUT

!     METHOD
!     ------

!        AFTER A PRELIMINARY PRESET, THE BUFR ATOVS "PRESAT" FEEDBACK
!     RECORD IS BUILT UP FROM THE CMA REPORT.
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
     &            NPVALS   ,NPDREP   ,NBPREPOS ,NBRLPPOS ,NBTEMPOS ,
     &            NBTOVTSP ,NBTONOVS ,NBTOVTSL ,NBTPTPOS ,NBRPTPOS ,
     &            NBVTEPOS ,NBTORASP
      USE YOMCMA   , ONLY : NMXTOCH  ,NMXATOCH ,NMXCRL   ,NO1DVLV  ,
     &            NO1DVLVA ,NO1DVVAA ,LATOVOH  ,LAT1DVA  ,LAT1DSL  ,
     &            LAT1DUL  ,LATBICO
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RDEGREE  ,RTT      ,
     &            R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES    ,
     &            RTWAT    ,RTICE    ,RMDB     ,RMDI     ,RUPMLIM  ,
     &            RDWMLIM  ,EPSMAC
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMRLN   ,NCMHLN   ,NCMBLN   ,
     &            NCMLAT   ,NCMLON   ,NCM11DL  ,NCM1DVP  ,NCM1DVT1 ,
     &            NCM1DVT2 ,NCM1DVQ1 ,NCM1DVQ2 ,NCM1DCUA ,NCM1DCU1A,
     &            NCM1DPFA ,NCM11DINA,NCM11DFIA,NCM11DSA ,NCM1DBPA ,
     &            NCM1DAPA ,NCM1DBSTA,NCM1DASTA,NCM1DB2TA,NCM1DA2TA,
     &            NCM1DB2QA,NCM1DA2QA,
     &            NCM1BCP1A,NCM1BCP2A,NCM1BCP3A,NCM1BCP4A,NCM1BCP5A,
     &            NCM1BCP6A,NCM1BCP7A,NCM1BCP8A,
     &            NCM1BCP9A,NCM1BCP10A,NCM1BCP11A,NCM1BCP12A,
     &            NCM1BCP13A,
     &            NCM1BCP14A,NCM1BCP15A,NCM1BCP16A  
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMVNM   ,NCMPPP   ,NCMPRL   ,
     &            NCMVAR   ,NCMOMF   ,NCMOER   ,NCMRBLN  ,NCMTORB  ,
     &            NCM1DVCA
      USE YOMGLP   , ONLY : L3DVAR
      USE YOMFDBAC , ONLY : LPREASBI ,LPREASSD ,LPREASFG ,
     &            LAT1DVF  ,LAT1DSF  ,LAT1DUF  ,LATBICF  ,
     &            LSTO1DVT
      USE YOMIOD   , ONLY : NOUT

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

!*          0.2.3.2      PRESAT APPLICATIONS

      ZPRESAPL = 80.
      ZPRESSAP = 84.

!*          0.2.3.3      1D VAR APPLICATIONS

      Z1DVAAPL = 80.

!*          0.2.3.4      DESCRIPTORS

      WRITE(CLDESC1,'(''101'',I3.3)') NMXATOCH
      READ (CLDESC1,'(I6.6)')         IAUXDES1
      WRITE(CLDESC2,'(''101'',I3.3)') ILIM
      READ (CLDESC2,'(I6.6)')         IAUXDES2

!*
!-----------------------------------------------------------------------

!        1.             1D VAR RETRIEVED TEMPERATURES
!                       -----------------------------

      IF(LSTO1DVT)      THEN

!*          1.0         PREPARE BUFR


!*          1.0.1       CHECK IF BUFR VIRTUAL TEMPERATURES SECTION
!                       DEFINED

        IF(NBTOVTSP(IBSTSQN).EQ.NMDI.OR.
     &   NBTONOVS(IBSTSQN).EQ.NMDI.OR.
     &   NBTOVTSL(IBSTSQN).EQ.NMDI.OR.
     &   NBTPTPOS(IBSTSQN).EQ.NMDI.OR.
     &   NBRPTPOS(IBSTSQN).EQ.NMDI.OR.
     &   NBVTEPOS(IBSTSQN).EQ.NMDI    )         THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
          WRITE(NOUT,'('' VIRTUAL TEMPs SECTION NOT DEFINED:'')')
          WRITE(NOUT,'('' BUFR OBS.T.:'',I10)')   KBOBTYP
          WRITE(NOUT,'('' BUFR SUB.T.:'',I10)')   KBCDTYP
          WRITE(NOUT,'('' NBTOVTSP   :'',I10)')   NBTOVTSP(IBSTSQN)
          WRITE(NOUT,'('' NBTONOVS   :'',I10)')   NBTONOVS(IBSTSQN)
          WRITE(NOUT,'('' NBTOVTSL   :'',I10)')   NBTOVTSL(IBSTSQN)
          WRITE(NOUT,'('' NBTPTPOS   :'',I10)')   NBTPTPOS(IBSTSQN)
          WRITE(NOUT,'('' NBRPTPOS   :'',I10)')   NBRPTPOS(IBSTSQN)
          WRITE(NOUT,'('' NBVTEPOS   :'',I10)')   NBVTEPOS(IBSTSQN)
          CALL ENDRUN
        ENDIF

!*          1.1         LOOP OVER BUFR ORIGINAL VIRTUAL TEMPERATURES

        DO JVTS = 1 , NBTONOVS(IBSTSQN)

!*          1.2         BUFR EXTRACTION


!*          1.2.1       POSITION AT THE NEXT VIRTUAL TEMPERATURE

          IOFFSET = (JVTS-1)*NBTOVTSL(IBSTSQN)

!*          1.2.2       GET TOP/REFERENCE LEVEL PRESSURES


!*          1.2.2.1     TOP PRESSURE

          IPRES   = NBPREPOS(IBSTSQN ,IBOTSQN )
          IF(IPRES.NE.NMDI)       THEN
            IPRES   = IPRES + IOFFSET
          ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
            WRITE(NOUT,'('' PRESSURE POS. NOT DEFINED'')')
            CALL ENDRUN
          ENDIF
          ZBTPRES  = RMDI
          IF(.NOT.(PVALUES(IPRES ).GE.RDWMLIM.AND.
     &     PVALUES(IPRES ).LE.RUPMLIM     )) THEN
            ZBTPRES = PVALUES(IPRES )
          ENDIF

!*          1.2.2.2     REFERENCE LEVEL PRESSURES

          IRPRES  = NBRLPPOS(IBSTSQN ,IBOTSQN )
          IF(IRPRES.EQ.NMDI)           THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
            WRITE(NOUT,'('' REF. LEVEL PRESSURE POS. NOT DEFINED'')')
            CALL ENDRUN
          ELSE
            IRPRES  = IRPRES + IOFFSET
          ENDIF
          ZBRPRES  = RMDI
          IF(.NOT.(PVALUES(IRPRES).GE.RDWMLIM.AND.
     &     PVALUES(IRPRES).LE.RUPMLIM     )) THEN
            ZBRPRES = PVALUES(IRPRES)
          ENDIF

!*          1.2.3       GET BUFR TEMPERATURE POSITION FOR THIS LAYER

          ITEMP  =  NBTEMPOS(IBSTSQN ,IBOTSQN )
          IF(ITEMP.NE.NMDI)       THEN
            ITEMP   = ITEMP + IOFFSET
          ELSE
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
            WRITE(NOUT,'('' TEMPERATURE POS. NOT DEFINED'')')
            CALL ENDRUN
          ENDIF

!*          1.3         LOOP OVER CMA

          ISTART = KCMAREP(NCMHLN)
          IEND   = KCMAREP(NCMRLN) - 1
          ISKIP  = MAX(1,KCMAREP(NCMBLN))
          ICMAPO = KCMAREP(NCMHLN)
          DO J = ISTART,IEND,ISKIP

!*          1.3.1       GET CMA TEMPERATURE ENTRY FOR THIS BUFR LAYER

            IF(KCMAREP(J+NCMVNM).EQ.NVNUMB( 8)) THEN

!*          1.3.1.1     COMPARE PRESSURES

              ZCTPRES = PCMAREP(J+NCMPPP)
              ZCRPRES = PCMAREP(J+NCMPRL)
              IF(ZCTPRES.EQ.ZBTPRES.AND.
     &         ZCRPRES.EQ.ZBRPRES     )         THEN  

!*          1.3.1.2     REPALCE BUFR BY CMA (1D VAR(?)) TEMPERATURE

                ZCTEMP  = PCMAREP(J+NCMVAR)  
                PVALUES(ITEMP ) = ZCTEMP
                GO TO 140
              ENDIF
            ENDIF

!*          1.4         CLOSE CMA LOOP

  140       continue
          ENDDO

!*          1.5         CLOSE BUFR LOOP

        ENDDO
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             DIFFERENCES STATS./BIT MAP
!                       --------------------------

      IF(LSTO1DVT)      THEN  ! **try to stop this**
      IF(LPREASBI.OR.LPREASSD.OR.LPREASFG)    THEN

!*          2.1         DESCRIPTORS

         KTDLSTO (KTDLENO+ 1) = 225000
         KTDLSTO (KTDLENO+ 2) = 236000
!        KTDLSTO (KTDLENO+ 3) = 101110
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

         DO JDPI = IRSP , IRSP+NMXTOCH-1
           PVALUES(KVLENO+JDPI) = 0.
         ENDDO

         DO JDPI =IRSP+NMXTOCH , ILIM
           PVALUES(KVLENO+JDPI) = 1.
         ENDDO

         KVLENO = KVLENO + ILIM
      ENDIF

!*
!-----------------------------------------------------------------------

!        3.             "PRESAT" DIFFERENCES
!                       --------------------


!*          3.1         LOOP OVER 3 DIFFERENCES

      LLDESOP= .TRUE.
      IPOINTDE = NCMOMF
      DO JPDIF = 1 , 3

!*          3.2         DEFINE APPLICATION DEPENDING ON DIF. NO.


!*          3.2.1       DEVIATIONS FROM FG

        IF(JPDIF.EQ.          1)     THEN
          IF(LPREASFG)                  THEN
             ZPRESAPL = 80.
             IPOINTDE = NCMOMF
          ELSE
             GO TO 360
          ENDIF

!*          3.2.2       ESTIMATED BIAS

        ELSEIF(JPDIF.EQ.     2)     THEN
          IF(LPREASBI)                 THEN
             ZPRESAPL = 82.
             IPOINTDE = NCMFBL + NCMRBLN + NCMTORB
          ELSE
             GO TO 360
          ENDIF

!*          3.2.3       ESTIMATED STD

        ELSEIF(JPDIF.EQ.     3)     THEN
          IF(LPREASSD)                 THEN
             ZPRESAPL = 81.
             IPOINTDE = NCMOER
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
!       KTDLSTO (KTDLENO+ 4) = 101027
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

        DO JVAL = 1 , NMXTOCH
          PVALUES(KVLENO+JVAL) = RMDB
        ENDDO

        DO JBL  = KCMAREP(NCMHLN),KCMAREP(NCMRLN)-1,KCMAREP(NCMBLN )
          IF(KCMAREP(JBL+NCMVNM).EQ.NVNUMB( 50))      THEN
            IF(PCMAREP(JBL+NCMPPP).EQ.RMDI)             THEN
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
              WRITE(NOUT,'('' CHANNEL NO. MISSING'')')
              CALL ENDRUN
            ELSE  
              ICHNO = NINT(PCMAREP(JBL+NCMPPP))
              IF(ICHNO.LT.      1.OR.
     &         ICHNO.GT.NMXTOCH    )                    THEN
                WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
                WRITE(NOUT,'('' NOT KNOWN CHANNEL NO.:'',I10)') ICHNO
                CALL ENDRUN
              ENDIF
              IF(PCMAREP(JBL+IPOINTDE).NE.RMDI)           THEN
                PVALUES(KVLENO+ICHNO) = PCMAREP(JBL+IPOINTDE)
              ENDIF
            ENDIF
          ENDIF
        ENDDO

        KVLENO = KVLENO + NMXATOCH

!*          3.5         SET OPENED DESCRIPTORS TO FALSE

        LLDESOP = .FALSE.

!*          3.6         CLOSE THE LOOP

 360  CONTINUE
      ENDDO
!*
      ENDIF  ! ** try to stop this ***
!-----------------------------------------------------------------------

!        4.             1D VAR RETRIEVAL
!                       ----------------


!*          4.1         RETRIEVAL LEVELS/VARIABLES

      IF(LATOVOH.AND.
     &   ((LAT1DUL.AND.LAT1DUF).OR.(LAT1DSL.AND.LAT1DSF))) THEN

!*          4.1.1       DESCRIPTORS

!        INO1DVLV = NO1DVLVA + 2
        INO1DVLV = NO1DVLVA
        IF(LAT1DUL.AND.LAT1DUF)     THEN
          INO1DVLV = INO1DVLV + NO1DVLVA
        ENDIF
        IF(LAT1DSL.AND.LAT1DSF)     THEN
          INO1DVLV = INO1DVLV + 2
        ENDIF
        KTDLSTO (KTDLENO+ 1) = 001031
        KTDLSTO (KTDLENO+ 2) = 001032
        KTDLSTO (KTDLENO+ 3) = 235000
!        WRITE(CLDESC,'(''105'',I3.3)') NNO1DVLV
        WRITE(CLDESC,'(''10'',I1.1,I3.3)') NO1DVVAA+4,INO1DVLV
        READ (CLDESC,'(I6.6)')         IAUXDES
        KTDLSTO (KTDLENO+ 4) = IAUXDES
        KTDLSTO (KTDLENO+ 5) = 007004
        KTDLSTO (KTDLENO+ 6) = 012001
        KTDLSTO (KTDLENO+ 7) = 012001
        KTDLSTO (KTDLENO+ 8) = 201135    ! Mod by R. Saunders
        KTDLSTO (KTDLENO+ 9) = 202130    !
        KTDLSTO (KTDLENO+10) = 013001    !
        KTDLSTO (KTDLENO+11) = 013001    ! 
        KTDLSTO (KTDLENO+12) = 202000    !
        KTDLSTO (KTDLENO+13) = 201000    !
        KTDLENO = KTDLENO + 13

!*          4.1.2       VALUES

        PVALUES(KVLENO+ 1) = ZCENTRE
        PVALUES(KVLENO+ 2) = Z1DVAAPL
        PVALUES(KVLENO+ 3) = RMDB
        KVLENO = KVLENO + 3

        DO J1DL = 1 , INO1DVLV*NO1DVVAA
          PVALUES(KVLENO+J1DL) = RMDB
        ENDDO

!*          4.1.2.1     UPPERAIR

        IF(LAT1DUL.AND.LAT1DUF)     THEN
          ISTART = NCMFHL + NCM11DL - 1
          DO JLEV = 1 , NO1DVLVA
            ILEV   = JLEV - 1
            IVARPO = ILEV * NO1DVVAA

            IPPPOIN = NCM1DVP + ILEV*NO1DVVAA
            IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
              PVALUES(KVLENO+IVARPO+1) = PCMAREP(ISTART+IPPPOIN)
            ENDIF

            IT1POIN = NCM1DVT1+ ILEV*NO1DVVAA
            IF(PCMAREP(ISTART+IT1POIN).NE.RMDI)      THEN
              PVALUES(KVLENO+IVARPO+2) = PCMAREP(ISTART+IT1POIN)
            ENDIF

            IT2POIN = NCM1DVT2+ ILEV*NO1DVVAA
            IF(PCMAREP(ISTART+IT2POIN).NE.RMDI)      THEN
              PVALUES(KVLENO+IVARPO+3) = PCMAREP(ISTART+IT2POIN)
            ENDIF

            IQ1POIN = NCM1DVQ1+ ILEV*NO1DVVAA
            IF(PCMAREP(ISTART+IQ1POIN).NE.RMDI)      THEN
              PVALUES(KVLENO+IVARPO+4) = PCMAREP(ISTART+IQ1POIN)
            ENDIF

            IQ2POIN = NCM1DVQ2+ ILEV*NO1DVVAA
            IF(PCMAREP(ISTART+IQ2POIN).NE.RMDI)      THEN
              PVALUES(KVLENO+IVARPO+5) = PCMAREP(ISTART+IQ2POIN)
            ENDIF
          ENDDO

          KVLENO = KVLENO + NO1DVLV*NO1DVVAA
        ENDIF

!*          4.1.2.2     SINGLE LEVEL

        IF(LAT1DSL.AND.LAT1DSF) THEN
          ISTART = NCMFHL + NCM11DSA - 1

          IPPPOIN = NCM1DBPA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 1) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DBSTA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 2) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DB2TA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 3) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DB2QA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 4) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DAPA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 5) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DASTA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 6) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DA2TA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 7) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          IPPPOIN = NCM1DA2QA
          IF(PCMAREP(ISTART+IPPPOIN).NE.RMDI)      THEN
            PVALUES(KVLENO+ 8) = PCMAREP(ISTART+IPPPOIN)
          ENDIF

          KVLENO = KVLENO + NO1DVVAA
        ENDIF
      ENDIF

!*          4.3         COST

      IF(LSTO1DVT)      THEN  ! **try to stop this**
      IF(LATOVOH.AND.LAT1DVA.AND.LAT1DVF)      THEN
!       IPOINTCO = (NCMFBL+NCMRBLN+NCM1DVCA) - 1
        IPOINTCO = (NCMFBL+NCMRBLN+NCM1DVCA)

!*          4.3.1       DESCRIPTORS

        KTDLSTO (KTDLENO+ 1) = 101027
!       KTDLSTO (KTDLENO+ 2) = 033213
        KTDLSTO (KTDLENO+ 1) = IAUXDES1
        KTDLENO = KTDLENO + 2

!*          4.3.2       VALUES

        DO JCOS = 1 , NMXATOCH
          PVALUES(KVLENO+JCOS) = RMDB
        ENDDO

        DO JBL  = KCMAREP(NCMHLN),KCMAREP(NCMRLN)-1,KCMAREP(NCMBLN )
          IF(KCMAREP(JBL+NCMVNM).EQ.NVNUMB( 50))      THEN
            IF(PCMAREP(JBL+NCMPPP).EQ.RMDI)             THEN
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
              WRITE(NOUT,'('' CHANNEL NO. MISSING'')')
              CALL ENDRUN
            ELSE  
              ICHNO = NINT(PCMAREP(JBL+NCMPPP))
              IF(ICHNO.LT.      1.OR.
     &           ICHNO.GT.NMXTOCH    )                    THEN
                WRITE(NOUT,'(''0ERROR IN SUBROUTINE ATOVPRESA'')')
                WRITE(NOUT,'('' NOT KNOWN CHANNEL NO.:'',I10)') ICHNO
                CALL ENDRUN
              ENDIF
              IF(PCMAREP(JBL+IPOINTCO).NE.RMDI)           THEN
                PVALUES(KVLENO+ICHNO) = PCMAREP(JBL+IPOINTCO)
              ENDIF
            ENDIF
          ENDIF
        ENDDO

        KVLENO = KVLENO + NMXATOCH
      ENDIF
      ENDIF

!*          4.4         1D VAR SUMMARY

      IF(LATOVOH.AND.LAT1DVA.AND.LAT1DVF)      THEN
        ISTART = NCMFHL

!*          4.4.1       DESCRIPTORS

        KTDLSTO (KTDLENO+ 1) = 033212
        KTDLSTO (KTDLENO+ 2) = 033214
        KTDLSTO (KTDLENO+ 3) = 002193
        KTDLSTO (KTDLENO+ 4) = 002193
        KTDLENO = KTDLENO + 4

!*          4.4.2       VALUES

        PVALUES(KVLENO+ 1) = RMDB
        PVALUES(KVLENO+ 2) = RMDB
        PVALUES(KVLENO+ 3) = RMDB
        PVALUES(KVLENO+ 4) = RMDB

!        IF(PCMAREP(ISTART+NCM1DITA ).NE.RMDI)   THEN
!           PVALUES(KVLENO+ 1) = PCMAREP(ISTART+NCM1DITA )
        IF(PCMAREP(ISTART+NCM11DINA).NE.RMDI)   THEN
          PVALUES(KVLENO+ 1) = PCMAREP(ISTART+NCM11DINA)
        ENDIF
!        IF(PCMAREP(ISTART+NCM1DERA ).NE.RMDI)   THEN
!           PVALUES(KVLENO+ 2) = PCMAREP(ISTART+NCM1DERA )
        IF(PCMAREP(ISTART+NCM11DFIA).NE.RMDI)   THEN
          PVALUES(KVLENO+ 2) = PCMAREP(ISTART+NCM11DFIA)
        ENDIF
        IF(PCMAREP(ISTART+NCM1DCUA ).NE.RMDI)   THEN
          PVALUES(KVLENO+ 3) = PCMAREP(ISTART+NCM1DCUA )
        ENDIF
        IF(PCMAREP(ISTART+NCM1DCU1A).NE.RMDI)   THEN
          PVALUES(KVLENO+ 4) = PCMAREP(ISTART+NCM1DCU1A)
        ENDIF

        KVLENO = KVLENO + 4
      ENDIF
!*
!-----------------------------------------------------------------------

!         5.            PRESAT SUMMARY
!                       --------------

      IF(LATOVOH.AND.LAT1DVA.AND.LAT1DVF)      THEN

!*          5.1         DESCRIPTORS

        KTDLSTO (KTDLENO+ 1) = 001031
        KTDLSTO (KTDLENO+ 2) = 001032
        KTDLSTO (KTDLENO+ 3) = 033231
        KTDLENO = KTDLENO + 3

!*          5.2         VALUES

        ISTART = NCMFHL
        PVALUES(KVLENO+ 1) = ZCENTRE
        PVALUES(KVLENO+ 2) = ZPRESSAP
        PVALUES(KVLENO+ 3) = RMDB

        IF(PCMAREP(ISTART+NCM1DPFA).NE.RMDI)   THEN
          PVALUES(KVLENO+ 3) = PCMAREP(ISTART+NCM1DPFA)
        ENDIF

        KVLENO = KVLENO + 3
      ENDIF
!*
!-----------------------------------------------------------------------

!         6.            BIAS PARAMETERS
!                       --------------

      IF(LATOVOH.AND.LATBICO.AND.LATBICF)      THEN

!*          6.1         DESCRIPTORS
 
        KTDLSTO (KTDLENO+ 1) = 008012 !land/sea
        KTDLSTO (KTDLENO+ 2) = 010001 !height of surface
        KTDLSTO (KTDLENO+ 3) = 012061 !skin temperature
        KTDLSTO (KTDLENO+ 4) = 013013 !total snow depth
        KTDLSTO (KTDLENO+ 5) = 013001 !surface specific humidity
        KTDLSTO (KTDLENO+ 6) = 012001 !2m temperature                
        KTDLSTO (KTDLENO+ 7) = 025199 !surface albedo       
        KTDLSTO (KTDLENO+ 8) = 011002 !wind speed                   
        KTDLSTO (KTDLENO+ 9) = 010003 !bias predictor (Thk)             
        KTDLSTO (KTDLENO+ 10) = 010003 !bias predictor (Thk)             
        KTDLSTO (KTDLENO+ 11) = 012061 !bias predictor (Skt)             
        KTDLSTO (KTDLENO+ 12) = 013016 !bias predictor (Tpw)             
        KTDLSTO (KTDLENO+ 13) = 025199 !bias predictor              
        KTDLSTO (KTDLENO+ 14) = 025199 !bias predictor              
        KTDLSTO (KTDLENO+ 15) = 025199 !bias predictor              
        KTDLSTO (KTDLENO+ 16) = 025199 !bias predictor              
        KTDLENO = KTDLENO + 16

!*          6.2         VALUES

        ISTART = NCMFHL 
        PVALUES(KVLENO+ 1) = PCMAREP(ISTART+NCM1BCP1A)
        PVALUES(KVLENO+ 2) = PCMAREP(ISTART+NCM1BCP2A)
        PVALUES(KVLENO+ 3) = PCMAREP(ISTART+NCM1BCP3A)
        PVALUES(KVLENO+ 4) = PCMAREP(ISTART+NCM1BCP4A)
        PVALUES(KVLENO+ 5) = PCMAREP(ISTART+NCM1BCP5A)
        PVALUES(KVLENO+ 6) = PCMAREP(ISTART+NCM1BCP6A)
        PVALUES(KVLENO+ 7) = PCMAREP(ISTART+NCM1BCP7A)
        PVALUES(KVLENO+ 8) = PCMAREP(ISTART+NCM1BCP8A)
        PVALUES(KVLENO+ 9) = PCMAREP(ISTART+NCM1BCP9A)
        PVALUES(KVLENO+ 10) = PCMAREP(ISTART+NCM1BCP10A)
        PVALUES(KVLENO+ 11) = PCMAREP(ISTART+NCM1BCP11A)
        PVALUES(KVLENO+ 12) = PCMAREP(ISTART+NCM1BCP12A)
        PVALUES(KVLENO+ 13) = PCMAREP(ISTART+NCM1BCP13A)
        PVALUES(KVLENO+ 14) = PCMAREP(ISTART+NCM1BCP14A)
        PVALUES(KVLENO+ 15) = PCMAREP(ISTART+NCM1BCP15A)
        PVALUES(KVLENO+ 16) = PCMAREP(ISTART+NCM1BCP16A)
        KVLENO = KVLENO + 16

      ENDIF
!*
!-----------------------------------------------------------------------

!         7.            OBS. TAKEN
!                       ----------

      LDTAKEN = .TRUE.
!*
!-----------------------------------------------------------------------

!         8.            RETURN
!                       ------

      RETURN
      END SUBROUTINE ATOVPRESA
