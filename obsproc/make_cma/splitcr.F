      SUBROUTINE SPLITCR(KSLOT,KFIRST,KLAST,
     &                   KPLAT,KPLON,
     &                   KPYEAR,KPMON,KPDAY,KPHOUR,KPMIN,KPSEC,
     &                   KPSTID,KPSTID2,KSTY,
     &                   LDADDREP,KREPUQN,KBUFO,PBUFO,KLENO,
     &                   KDATA,PDATA,
     &                   KSUPI,KSEC0I,KSEC1I,KSEC2I,KSEC3I,KSEC4I,KEYI , 
     &                   KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO , 
     &                   PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO, 
     &                   KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                   KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                   PTDLSTO,        PTDEXPO,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
     &                   PGLOBBUF,KGLOBBUF,KGLBUFP,
     &                   KBUFMEL ,KBUFARL ,KNOBUFM                     )

!**** SUBROUTINE SPLITCR - SPLIT COMPRESSED BUFR RECORD INTO INDIVIDUAL
!                          REPORTS

!        D. VASILJEVIC   ECMWF     27/09/93

!     PURPOSE
!     -------

!        FORM INDIVIDUAL BUFR REPORTS FROM A COMPRESSED REPORT.W

!**   INTERFACE
!     ---------

!        CALL SPLITCR(KSLOT,KFIRST,KLAST,
!                     KPLAT,KPLON,
!                     KPYEAR,KPMON,KPDAY,KPHOUR,KPMIN,KPSEC,
!                     KPSTID,KPSTID2,KSTY,
!                     LDADDREP,KREPUQN,KBUFO,PBUFO,KLENO,
!                     KDATA,PDATA,
!                     KSUPI,KSEC0I,KSEC1I,KSEC2I,KSEC3I,KSEC4I,KEYI , 
!                     KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO , 
!                     PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO, 
!                     KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                     KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                     PTDLSTO,        PTDEXPO,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2,
!                     PGLOBBUF,KGLOBBUF,KGLBUFP,
!                     KBUFMEL ,KBUFARL ,KNOBUFM                     )

!     WHERE:
!            KSLOT   = TIME SLOT INDEX
!            KFIRST  = FIRST REPORT TO UNCOMPRESS
!            KLAST   = LAST REPORT TO UNCOMPRESS
!            KPLAT   = LAT. POINTER
!            KPLON   = LON. POINTER
!            KPYEAR  = YEAR POINTER
!            KPMON   = MONTH POINTER
!            KPDAY   = DAY POINTER
!            KPHOUR  = HOUR POINTER
!            KPMIN   = MINUTE POINTER
!            KPSEC   = SECONDE POINTER
!            KPSTID  = ST. ID. POINTER 1
!            KPSTID2 = ST. ID. POINTER 2
!            KSTY    =
!            LDADDREP= SWITCH TO ADD REPORT
!            KREPUQN = UNIQUE BUFR MESSAGE NO.
!            KBUFO   = UNEXPANDED BUFR REPORT(S)
!            PBUFO   = UNEXPANDED BUFR REPORT(S)
!            KLENO   = LEN. OF BUFR REPORT(S)
!            KSUPI   = INPUT BUFR SUP. ARRAY
!            KSEC0I  = INPUT BUFR SECTION 0
!            KSEC1I  = INPUT BUFR SECTION 1
!            KSEC2I  = INPUT BUFR SECTION 2
!            KSEC3I  = INPUT BUFR SECTION 3
!            KSEC4I  = INPUT BUFR SECTION 4
!            KEYI    = INPUT BUFR KEY
!            KSUPO   = OUTPUT BUFR SUP. ARRAY
!            KSEC0O  = OUTPUT BUFR SECTION 0
!            KSEC1O  = OUTPUT BUFR SECTION 1
!            KSEC2O  = OUTPUT BUFR SECTION 2
!            KSEC3O  = OUTPUT BUFR SECTION 3
!            KSEC4O  = OUTPUT BUFR SECTION 4
!            KEYO    = OUTPUT BUFR KEY
!            PSUPO   = OUTPUT BUFR SUP. ARRAY
!            PSEC0O  = OUTPUT BUFR SECTION 0
!            PSEC1O  = OUTPUT BUFR SECTION 1
!            PSEC2O  = OUTPUT BUFR SECTION 2
!            PSEC3O  = OUTPUT BUFR SECTION 3
!            PSEC4O  = OUTPUT BUFR SECTION 4
!            PKEYO   = OUTPUT BUFR KEY
!            KTDLSTI = INPUT NON EXPANDED DESCRIPTORS
!            KTDLENI = LEN. OF KTDLSTI
!            KTDEXPI = INPUT EXPANDED DESCRIPTORS
!            KTDEXLI = LEN. OF KTDEXPI
!            KTDLSTO = OUTPUT NON EXPANDED DESCRIPTORS
!            KTDLENO = LEN. OF KTDLSTO
!            KTDEXPO = OUTPUT EXPANDED DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXPO
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  =
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2
!            PGLOBBUF= GLOBAL BUFR ARRAY
!            KGLOBBUF= GLOBAL BUFR ARRAY
!            KGLBUFP = CURRENT POSITION OF GLOBAL BUFR ARRAY
!            KBUFMEL =
!            KBUFARL =
!            KNOBUFM =

!        SPLITCR IS CALLED BY

!     METHOD
!     ------

!        INDIVIDUAL BUFR REPORT(S) ARE CREATED FROM A COMPRESSED ONE.

!     EXTERNALS
!     ---------

!        BUFREX - EXPAND BUFR REPORT (BUFR LIB)
!        BUSEL  - EXTRACT BUFR DESCRIPTORS (BUFR LIB)
!        ENDRUN - ERROR EXIT ROUTINE
!        BUPRS2 - PRINT RDB KEY (BUFR LIB)
!        BUPKEY - PACK RDB KEY (BUFR LIB)
!        BUFREN - ENCODE BUFR REPORT (BUFR LIB)
!        EXTOVI - EXTRACT TOVS INFO.
!        IOREQ  - IO

!-----------------------------------------------------------------------



      USE COMBUFR  , ONLY : NMXGRBUL ,NPBFLI   ,NPSUP    ,NPSEC0   ,
     &            NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,
     &            NPELEM   ,NPVALS   ,NPCVALS
      USE COMSEC1  , ONLY : NS1006   ,NS1007   ,NS1009   ,NS1010   ,
     &            NS1011   ,NS1012   ,NS1013
      USE COMSEC3  , ONLY : NS3003   ,NS3004   ,NCMPBBP
      USE COMKEY   , ONLY : NKYTYP   ,NKYYEA   ,NKYMON   ,NKYDAY   ,
     &            NKYHOU   ,NKYMIN   ,NKYSEC   ,NKYLNW   ,NKYLTS   ,
     &            NKYLNE   ,NKYLTN   ,NKYNUM   ,NKYSID
      USE COMDIA   , ONLY : LODEBEN
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMBOCTP , ONLY : NBOTSATO ,NBOTSATS ,NBOTERS1 ,NBOTPAOB ,
     &            NBPAST01
      USE YOMCIOD  , ONLY : CTEMPBF  ,CBUGEN
      USE YOMIOD   , ONLY : NOUT     ,NTEMPBF  ,NBUGEN   ,NIORQTYP ,
     &            NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDNAMES (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS  (NPCVALS)


!-----------------------------------------------------------------------

      CHARACTER*9
     & CLSTAT


!-----------------------------------------------------------------------

      REAL
     & PVALUES  (NPVALS )  ,   PBUFO  (NPBFLI)    ,    PDATA  (NPELEM)
     & ,PTDLSTO  (NPELEM )  ,   PTDEXPO(NPELEM)

     & ,PSUPO   (NPSUP   )  ,   PSEC0O (NPSEC0)    ,    PSEC1O (NPSEC1)
     & ,PSEC2O  (NPSEC2  )  ,   PSEC3O (NPSEC3)    ,    PSEC4O (NPSEC4)
     & ,PKEYO   (NPKEY   )

     & ,PGLOBBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFO   (NPBFLI  )   ,   KDATA  (NPELEM)

     & ,KSUPI   (NPSUP   )   ,   KSEC0I (NPSEC0)    ,    KSEC1I (NPSEC1)
     & ,KSEC2I  (NPSEC2  )   ,   KSEC3I (NPSEC3)    ,    KSEC4I (NPSEC4)
     & ,KEYI    (NPKEY   )

     & ,KSUPO   (NPSUP   )   ,   KSEC0O (NPSEC0)    ,    KSEC1O (NPSEC1)
     & ,KSEC2O  (NPSEC2  )   ,   KSEC3O (NPSEC3)    ,    KSEC4O (NPSEC4)
     & ,KEYO    (NPKEY   )

     & ,KTDLSTI (NPELEM  )   ,   KTDEXPI(NPELEM)

     & ,KTDLSTO (NPELEM  )   ,   KTDEXPO(NPELEM)

     & ,KGLOBBUF(NMXGRBUL)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             SPLIT COMPRESSED BUFR REPORT
!                       ----------------------------

!     LLDEBUG = .TRUE.
      LLDEBUG = LODEBEN

!*          1.1         LOOP OVER REPORTS

      DO JN=KFIRST,KLAST
        IREP = (JN-1) * KDIM1

!*          1.2         INSERT YEAR, MONTH, DAY, HOUR AND MINUTE INTO
!                       SECTION 1
        DO J=1,NPSEC1
          KSEC1O(J)=KSEC1I(J)
        ENDDO

        IYEAR          = NINT(PVALUES(IREP+KPYEAR))
        KSEC1O(NS1009) = MOD(IYEAR,100)
        IMONTH         = NINT(PVALUES(IREP+KPMON))
        KSEC1O(NS1010) = IMONTH
        IDAY           = NINT(PVALUES(IREP+KPDAY))
        KSEC1O(NS1011) = IDAY
        IHOUR          = NINT(PVALUES(IREP+KPHOUR))
        KSEC1O(NS1012) = IHOUR
        IMIN           = NINT(PVALUES(IREP+KPMIN))
        KSEC1O(NS1013) = IMIN

!*          1.3         INSERT POSITION, DATE, TIME AND NUMBER OF
!                       SUBSETS IN KEY
        DO JK=1,NPKEY
          KEYO(JK)=KEYI(JK)
        ENDDO

        KEYO(NKYYEA) = IYEAR
        KEYO(NKYMON) = IMONTH
        KEYO(NKYDAY) = IDAY
        KEYO(NKYHOU) = IHOUR
        KEYO(NKYMIN) = IMIN
        IF(KPSEC.GT.0) THEN
          KEYO(NKYSEC) = NINT(PVALUES(IREP+KPSEC))
        ELSE
          KEYO(NKYSEC) = 0
        ENDIF
        KEYO(NKYLNW) = NINT(PVALUES(IREP+KPLON) * 100 000.) + 18 000 000
        KEYO(NKYLTS) = NINT(PVALUES(IREP+KPLAT) * 100 000.) +  9 000 000
        KEYO(NKYLNE) = KEYO(NKYLNW)
        KEYO(NKYLTN) = KEYO(NKYLTS)
        KEYO(NKYNUM) = 1

!*          1.4         INSERT STATION ID INTO KEY.

!                       NB. THERE IS A COMPLICATED RULE TO DECIDE
!                       WHETHER THE STATION ID IS AN INTEGER IN KEY(15)
!                       OR 8 CHARACTERS FROM KEY(16). CF SUBROUTINES
!                       BUUKEY AND BUPRS2 IN LIBRARY
!                       /tmp/emos_sms/lib/bufrdc.u

!                       THE EXACT FORM OF THE COF STATION ID CAN BE
!                       FOUND FROM THE AOF CREATION LIBRARY
!                       /tmp/emos_sms/lib/bufraof.u
!                       OBS. TYPE IS CHECKED ON THE VALUE IN THE
!                       KEY ARRAY AND THIS NO. ARE NOT THE SAME AS
!                       THOSE IS SECTION 1. OBS. TYPE NO. IN THE
!                       KEY ARE NOT DEFINED IN THE SETUP YET, HENCE
!                       HARDCODED

        IF(KSEC1I(NS1006).EQ.NBOTSATO.OR.
     1     KSEC1I(NS1006).EQ.NBOTSATS.OR.
     2     KSEC1I(NS1006).EQ.NBOTERS1    )      THEN
          KEYO(NKYSID) = NINT(PVALUES(IREP+KPSTID))
        ELSE
          IF(KSEC1I(NS1006).EQ.NBOTPAOB.AND.
     &       KSEC1I(NS1007).EQ.NBPAST01     ) THEN
            CLSTAT='PAOB     '
          ELSE
            CLSTAT='         '
            IF(KSTY.EQ.1) THEN
              IBLOCK       = NINT(PVALUES(IREP+KPSTID ))
              ISTAT        = NINT(PVALUES(IREP+KPSTID2))
              ISTID        = IBLOCK*1000+ISTAT
              WRITE(CLSTAT,'(I5.5)') ISTID
            ELSEIF(KSTY.EQ.5) THEN
              ISTID        = NINT(PVALUES(IREP+KPSTID ))
              WRITE(CLSTAT,'(I5.5)') ISTID
            ELSEIF(KSTY.EQ. 6.OR.
     &             KSTY.EQ.11    ) THEN
              ICH          = NINT(PVALUES(IREP+KPSTID ))
              ILEN         = MOD(ICH,1000)
              ICPOS        = ICH/1000
              CLSTAT(1:ILEN)=CDVALS(ICPOS)(1:ILEN)
            ELSE
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE SPLITCR'')')
              WRITE(NOUT,'('' UNKNOWN BUFR CLASS'')')
              WRITE(NOUT,'('' KTDEXPI(KPSTID)='',I10)') KTDEXPI(KPSTID)
              WRITE(NOUT,'('' KSTY           ='',I10)') KSTY
              CALL ENDRUN
            ENDIF
          ENDIF

          DO J=1,9
            KEYO(NKYSID+J)=ICHAR(CLSTAT(J:J))
          ENDDO
        ENDIF

!*          1.5         INSERT KEY INTO SECTION 2


!*          1.5.1       COPY SECTION 2

        DO J=1,NPSEC2
          KSEC2O(J)=KSEC2I(J)
        ENDDO

!*          1.5.2       ENCODE KEY

        IERR = 0
        CALL BUPKEY(KEYO,KSEC1O,KSEC2O,IERR)

!*          1.5.3       ERROR HANDLING

        IF(IERR.NE.0) THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE SPLITCR'')')
          WRITE(NOUT,'('' ERROR INSERTING KEY INTO SECTION 2'')')
          WRITE(NOUT,'('' IERR               = '',I10)') IERR
          WRITE(NOUT,'('' REPORT (PAKET) NO. = '',I10)') KREPUQN
          WRITE(NOUT,'('' PAKET ELEMENT NO.  = '',I10)') JN
          WRITE(NOUT,'('' KEY ENCODER ARGUMENTS LIST:'')')
          WRITE(NOUT,'('' SECTION 1'')')
          DO JO = 1 , NPSEC1
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC1O(JO)
          ENDDO
          WRITE(NOUT,'('' SECTION 2'')')
          DO JO = 1 , NPSEC2
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC2O(JO)
          ENDDO
          WRITE(NOUT,'('' KEY'')')
          DO JO = 1 , NPKEY
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KEYO  (JO)
          ENDDO

!*          1.5.4       WRITE OUT FOR DEBUGGING

          ILENIN = NPKEY
          ILENOUT= ILENIN
          IUNIT  = NBUGEN
          CLUNIT = CBUGEN
          IUNITS = 0  
          IORQTYP  = NIORQTYP(21)
          CLFILEN  = 'ORDINARY'
          IFILETYP = NFILETYP( 2)

          CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     KEYO ,ILENIN,ILENOUT,IUNITS)  
!    1              PKEYO,ILENIN,ILENOUT,IUNITS)  

          ILENIN = NPSEC1
          ILENOUT= ILENIN
          CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     KSEC1O,ILENIN,ILENOUT,IUNITS)  
!    1              PSEC1O,ILENIN,ILENOUT,IUNITS)  

          ILENIN = NPSEC2
          ILENOUT= ILENIN
          CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     KSEC2O,ILENIN,ILENOUT,IUNITS)  
!    1              PSEC2O,ILENIN,ILENOUT,IUNITS)  

          WRITE(NOUT,'('' DEBUGGING PARAMETERS SAVED ON ENCODING'',
     &     '' DEBUG FILE'')')
          CALL ENDRUN
        ENDIF

!*          1.6         SET COMPRESSED DATA BIT OF KSEC3I(4) TO
!                       UNCOMPRESSED (IE 0). (THIS IS BIT 2 OF AN 8-BIT
!                       VALUE, WHERE BIT 1 IS THE LEFTMOST BIT)
        DO J=1,NPSEC3
          KSEC3O(J)=KSEC3I(J)
        ENDDO
        KSEC3O(NS3003) = 1
        KSEC3O(NS3004) = IBCLR(KSEC3O(NS3004),NCMPBBP)

!*          1.7         ENCODE SINGLE BUFR REPORT

        ILENO = NPBFLI
        IN    = JN
        IDIM1 = KDIM1
        IDIM2 = KDIM1
        CALL ENCBUFR(KREPUQN,IN,LLDEBUG,
     &   KBUFO,PBUFO,ILENO,KDATA,PDATA,
     &   KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO , 
     &   PSUPO,PSEC0O,PSEC1O,PSEC2O,PSEC3O,PSEC4O,PKEYO, 
     &   KTDLSTO,PTDLSTO,KTDLENO,
     &   KTDEXPO,PTDEXPO,KTDEXLO,
     &   PVALUES(IREP+1),CDNAMES,CDUNITS,CDVALS(IREP+1),
     &   IDIM1,IDIM2)

!*          1.8         ADD BUFR REPORT

        KLENO = ILENO
        IF(LDADDREP)         THEN
          IUNIT = NTEMPBF(KSLOT)
          CLUNIT= CTEMPBF(KSLOT)
          CALL ADDBUFRR(PBUFO   ,KBUFO   ,ILENO  ,
     &     KSLOT   ,IUNIT   ,CLUNIT ,
     &     PGLOBBUF,KGLOBBUF,KGLBUFP,
     &     KBUFMEL ,KBUFARL ,KNOBUFM )
        ENDIF

!*          1.9         CLOSE THE LOOP

      ENDDO
!*
!-----------------------------------------------------------------------

!*       3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SPLITCR
