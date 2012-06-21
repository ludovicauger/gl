      SUBROUTINE REPEVST(PCENTRE,PAPLIC,PAPLEVST,
     &                   PCMAREP,KCMAREP,
     &                   KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS)

!**** SUBROUTINE REPEVST - CONSTRUCT BUFR VARIATIONAL ANALYSIS REPORT
!                          STATUS/EVENTS

!        D. VASILJEVIC   ECMWF     16/3/95

!     PURPOSE
!     -------

!        CONSTRUCT BUFR DESCRIPTORS AND VALUES FOR VARIATIONAL ANALYSIS
!     REPORT EVENTS AND STATUS

!**   INTERFACE
!     ---------

!        CALL REPEVST(PCENTRE,PAPLIC,PAPLEVST,
!                     PCMAREP,KCMAREP,
!                     KTDLSTO,KTDLEN,KTDPOS,PVALO,KVLEN,KVPOS)

!     WHERE:
!           PCENTRE = GENERATING CENTRE CODE
!           PAPLIC  = GENERATING APPLICATION CODE  
!           PAPLEVST= REPORT EVENTS/STATUS APPLICATION CODE
!           PCMAREP = CMA REPORT
!           KCMAREP = CMA REPORT
!           KTDLSTO = ARRAY OF BUFR DESCRIPTORS
!           KTDLEN  = LENGTH OF BUFR DESCRIPTORS ARRAY
!           KTDPOS  = CURRENT POSITION IN KTDLSTO
!           PVALO   = ARRAY OF BUFR VALUES
!           KVLEN   = LENGTH OF BUFR VALUES ARRAY
!           KVPOS   = CURRENT POSITION IN PVALO

!        REPEVST IS CALLED BY SUBROUTINES:

!**   METHOD
!     ------

!        THE BUFR DESCRIPTORS AND VALUES FOR THE VARIATIONAL ANALYSIS
!     REPORT EVENTS AND STATUS ARE ADDED TO BUFR ARRAYS. BUFR ANALYSIS
!     REPORT EVENTS/STATUS LOOK LIKE:

!        EVENTS 1 (TBALE 033220):
!        ------------------------
!        BIT  
!             1-14 - NOT DEFINED YET
!               16 - FAILED QUALITY CONTROL
!               16 - REPORT REJECTED THROUGH THE NAMELIST
!               17 - MODEL SUR. TOO FAR FROM STAT. ALT.
!               18 - MISSING STATION ALTITUDE
!               19 - REPORT OVER SEA
!               20 - REPORT OVER LAND
!               21 - REDUNDANT REPORT
!               22 - TIME OUT OF RANGE
!               23 - VERTICAL POSITION OUT OF RANGE
!               24 - HORIZONTAL POSITION OUT OF RANGE
!               25 - ACTIVATED BY WHITELIST
!               26 - ACTIVATED DUE TO RDB FLAG
!               27 - REJECTED DUE TO RDB FLAG
!               28 - BAD REPORTING PRACTICE
!               29 - ALL DATA REJECTED
!               30 - NO DATA IN THE REPORT

!        EVENTS 2:
!        ---------
!        SYNOP (TABLE 033221)
!        BIT  
!             1-30 - NOT DEFINED YET
!        AIREP (TABLE 033222)
!        BIT  
!             1-30 - NOT DEFINED YET
!        SATOB (TABLE 033223)
!        BIT  
!             1-30 - NOT DEFINED YET
!        DRIBU (TABLE 033224)
!        BIT  
!             1-30 - NOT DEFINED YET
!        TEMP  (TABLE 033225)
!        BIT  
!             1-28 - NOT DEFINED YET
!               29 - NEW STYLE T BIAS CORRECTION APPLIED
!               30 - OLD STYLE Z BIAS CORRECTION APPLIED
!        PILOT (TABLE 033226)
!        BIT  
!             1-30 - NOT DEFINED YET
!        SATEM (TABLE 033227)
!        BIT  
!             1-30 - NOT DEFINED YET
!        PAOB  (TABLE 033228)
!        BIT  
!             1-30 - NOT DEFINED YET
!        SCAT  (TABLE 033229)
!        BIT  
!             1-29 - NOT DEFINED YET
!               30 - THINNED REPORT
!        R.RAD (TABLE 033230)
!        BIT  
!             1-30 - NOT DEFINED YET

!        BLACKLIST EVENTS 1 (TABLE 033232):
!        ----------------------------------
!        BIT  
!             1-13 - NOT DEFINED YET
!               14 - BLACKLISTED DUE TO DISTANCE FROM REF. POINT
!               15 - BLACKLISTED DUE TO MODEL OROGRAPHY
!               16 - BLACKLISTED DUE TO LAND/SEA MASK
!               17 - STATION ALTITUDE BLACKLISTED
!               18 - LONGITUDE BLACKLISTED
!               19 - LATITUDE BLACKLISTED
!               20 - TIME BLACKLISTED
!               21 - DATE BLACKLISTED
!               22 - INSTRUMENT TYPE BLACKLISTED
!               23 - CODE TYPE BLACKLISTED
!               24 - STATION ID BLACKLISTED
!               25 - BLACKLISTED DUE TO FIRST GUESS DEPARTURE
!               26 - BLACKLISTED DUE TO OBSERVED VALUE
!               27 - BLACKLISTED DUE TO TYPE OF VERTICAL COORDINATE
!               28 - BLACKLISTED DUE TO PRESSURE CODE
!               29 - VARIABLE NAME BLACKLISTED
!               30 - MONTHLY MONITORING

!        REPORT STATUS (TABLE 033233):
!        -----------------------------
!        BIT  
!             1-26 - NOT DEFINED YET
!               27 - REPORT BLACK LISTED
!               28 - REPORT REJECTED
!               39 - REPORT PASSIVE
!               30 - REPORT ACTIVE

!        HERE BIT NUMBER REFERS TO BUFR TYPE BITS, IE BIT 1 IS
!     THE LEFTMOST BIT. ALL CMA DEFINITIONS HAVE BIT 0 AS THE
!     RIGHTMOST BIT.

!     EXTERNALS
!     ---------
!        CMOCTMAP - MAP CMA OBS./CODE TYPES

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXCRL
      USE YOMCMHDR , ONLY : NCMFHL   ,NCMOTP   ,NCMOCH   ,NCMRST   ,
     &            NCMREV1  ,NCMRBLE  ,NCDTBP   ,NCDTOC   ,NCMREV2
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMFDBAC , ONLY : LFBREVE1 ,LFBRBLEV ,LFBREVE2 ,LFBRSTAT ,
     &            LEMULDEP ,LNEWSFES ,LNBUFRTB ,LBITSHIF
      USE YOMNUMC  , ONLY : NBITS    ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,EPSMAC
      USE YOMNMEV  , ONLY : NMXREV1  ,NMXREV2  ,NMXRBLE
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PVALO  (KVLEN )

     & ,PCMAREP(NMXCRL)

!-----------------------------------------------------------------------

      INTEGER
     & KTDLSTO(KTDLEN)

     & ,KCMAREP(NMXCRL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!        1.             VARIATIONAL ANALYSIS REPORT EVENTS AND STATUS
!                       ---------------------------------------------


!*          1.1         INITIALISE PROCESSING

      IOFF   = NCMFHL
      IOBTYP = KCMAREP(NCMOTP)
      ICDTYP = IBITS(KCMAREP(NCMOCH),NCDTBP,       NCDTOC )
      CALL CMOCTMAP('CODETOSQ',NOUT,IOBTYP,ICDTYP,IOTSQNO,ICDSQNO)

!*          1.1.1       CROSS CHECK REQUEST

      IF(.NOT.LFBREVE1.AND.
     &   .NOT.LFBRBLEV.AND.
     &   .NOT.LFBREVE2.AND.
     &   .NOT.LFBRSTAT     )        THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE REPEVST'')')
        WRITE(NOUT,'('' REPORT STATUS/EVENTS FEEDBACK ASKED FOR,'',
     &   '' BUT NO SINGLE SWITCH TURNED ON'')')
        CALL ENDRUN
      ENDIF

!*          1.1.2       BUFR TABLES

      IBUFRTB = 0
      IF(     IOBTYP.EQ.NSYNOP)    THEN
        IBUFRTB = 033221
      ELSEIF(IOBTYP.EQ.NAIREP)    THEN
        IBUFRTB = 033222
      ELSEIF(IOBTYP.EQ.NSATOB)    THEN
        IBUFRTB = 033223
      ELSEIF(IOBTYP.EQ.NDRIBU)    THEN
        IBUFRTB = 033224
      ELSEIF(IOBTYP.EQ.NTEMP )    THEN
        IBUFRTB = 033225
      ELSEIF(IOBTYP.EQ.NPILOT)    THEN
        IBUFRTB = 033226
      ELSEIF(IOBTYP.EQ.NSATEM)    THEN
        IBUFRTB = 033227
      ELSEIF(IOBTYP.EQ.NPAOB )    THEN
        IBUFRTB = 033228
      ELSEIF(IOBTYP.EQ.NSCATT)    THEN
        IBUFRTB = 033229
      ELSEIF(IOBTYP.EQ.NRARAD)    THEN
        IBUFRTB = 033230
      ENDIF

!*          1.2         ADD BUFR DESCRIPTORS


!*          1.2.1       GENERATING CENTRE

      KTDPOS          = KTDPOS + 1
      KTDLSTO(KTDPOS) = 001031

!*          1.2.2       GENERATING APPLICATION

      KTDPOS          = KTDPOS + 1
      KTDLSTO(KTDPOS) = 001032

!*          1.2.3       REPORT EVENTS 1 AS 31 BIT CODE TABLE

      IF(LFBREVE1)       THEN
        KTDPOS          = KTDPOS + 1
        IF(LNBUFRTB)    THEN
          KTDLSTO(KTDPOS) = 033220
        ELSE  
          KTDLSTO(KTDPOS) = 033200
        ENDIF
      ENDIF

!*          1.2.4       REPORT BL EVENTS AS 31 BIT CODE TABLE

      IF(LNEWSFES)       THEN
        IF(LFBRBLEV)       THEN
          KTDPOS          = KTDPOS + 1
          IF(LNBUFRTB)       THEN
            KTDLSTO(KTDPOS) = 033232
          ELSE
            KTDLSTO(KTDPOS) = 033200
          ENDIF
        ENDIF
      ENDIF

!*          1.2.5       REPORT EVENTS 2 AS 31 BIT CODE TABLE

      IF(LFBREVE2)       THEN
        KTDPOS          = KTDPOS + 1
        IF(LNBUFRTB)       THEN
          KTDLSTO(KTDPOS) = IBUFRTB
        ELSE
          KTDLSTO(KTDPOS) = 033200
        ENDIF
      ENDIF

!*          1.2.6       REPORT STATUS FLAGS AS 13 BIT TABLE

      IF(LFBRSTAT)       THEN
        KTDPOS          = KTDPOS + 1
        IF(LNBUFRTB)       THEN
          KTDLSTO(KTDPOS) = 033233
        ELSE
          KTDLSTO(KTDPOS) = 033201
        ENDIF
      ENDIF

!*          1.3         ADD/GET VALUES


!*          1.3.1       ADD GENERATING CENTRE VALUE

      KVPOS        = KVPOS + 1
      PVALO(KVPOS) = PCENTRE

!*          1.3.2       ADD GENERATING APPLICATION VALUE

      KVPOS        = KVPOS + 1
      PVALO(KVPOS) = PAPLEVST

!*          1.3.3       GET/ADD REPORT EVENTS 1

      IF(LFBREVE1)       THEN
        IREPEV1I     = KCMAREP(NCMREV1)
        IF(IREPEV1I.GT.NBITS (NMXREV1))   THEN
          WRITE(NOUT,'(''0ERROR IN REPEVST'')')
          WRITE(NOUT,'('' REPORT EVENT 1 VALUE TOO BIG'')')
          CALL ENDRUN
        ENDIF  
        IREPEV1O     = 0
        IF(LBITSHIF)       THEN
          IREPEV1O  = INSERT(IREPEV1O,IREPEV1I,1)
        ELSE
          IREPEV1O  = IREPEV1I
        ENDIF
        KVPOS        = KVPOS + 1
        PVALO(KVPOS) = IREPEV1O
      ENDIF

!*          1.3.4       GET/ADD BL EVENTS

      IF(LNEWSFES)       THEN
        IF(LFBRBLEV)       THEN
          IREPBLEI     = KCMAREP(NCMRBLE)
          IF(IREPBLEI.GT.NBITS (NMXRBLE))   THEN
            WRITE(NOUT,'(''0ERROR IN REPEVST'')')
            WRITE(NOUT,'('' REPORT BL EVENT VALUE TOO BIG'')')
            CALL ENDRUN
          ENDIF  
          IREPBLEO     = 0
          IF(LBITSHIF)       THEN
            IREPBLEO  = INSERT(IREPBLEO,IREPBLEI,1)
          ELSE
            IREPBLEO  = IREPBLEI
          ENDIF
          KVPOS        = KVPOS + 1
          PVALO(KVPOS) = IREPBLEO
        ENDIF
      ENDIF

!*          1.3.5       GET/ADD EVENTS 2

      IF(LFBREVE2)       THEN
        IREPE2P      = IOFF + NCMREV2(ICDSQNO,IOTSQNO)
        IREPEV2I     = KCMAREP(IREPE2P)
        IF(IREPEV2I.GT.NBITS (NMXREV2))   THEN
          WRITE(NOUT,'(''0ERROR IN REPEVST'')')
          WRITE(NOUT,'('' REPORT EVENT 2 VALUE TOO BIG'')')
          CALL ENDRUN
        ENDIF  
        IREPEV2O     = 0
        IF(LBITSHIF)       THEN
          IREPEV2O  = INSERT(IREPEV2O,IREPEV2I,1)
        ELSE
          IREPEV2O  = IREPEV2I
        ENDIF
        KVPOS        = KVPOS + 1
        PVALO(KVPOS) = IREPEV2O
      ENDIF

!*          1.4         GET/ADD REPORT STATUS

      IF(LFBRSTAT)       THEN

!*          1.4.1       GET REPORT STATUS

        IREPSTI  = KCMAREP(NCMRST)
        IF(IREPSTI.GT.NBITS (    31))      THEN
          WRITE(NOUT,'(''0ERROR IN REPEVST'')')
          WRITE(NOUT,'('' REPORT STATUS VALUE TOO BIG'')')
          CALL ENDRUN
        ENDIF  
        IREPSTO  = 0
        IF(LEMULDEP)     THEN
          IREPSTI = INSERT(IREPSTI,1,0)
        ENDIF
        IF(LBITSHIF)       THEN
          IREPSTO = INSERT(IREPSTO,IREPSTI,1)
        ELSE
          IREPSTO = IREPSTI
        ENDIF

!*          1.4.2       ADD REPORT STATUS

        KVPOS        = KVPOS + 1
        PVALO(KVPOS) = IREPSTO
      ENDIF
!*
!-----------------------------------------------------------------------

!           2.          RETURN
!                       ------

      RETURN
      END SUBROUTINE REPEVST
