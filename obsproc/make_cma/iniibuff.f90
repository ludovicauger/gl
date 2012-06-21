      SUBROUTINE INIIBUFF(CDRUN,CDFILE,
     &                    KSLOT,
     &                    PGLOBBUF,KGLOBBUF,KGLBUFP ,
     &                    KIBUFMEL,KNOIBUFM,KSTAMESN,KENDMESN)

!**** SUBROUTINE INIIBUFF - IS THERE AN INPUT BUFR FILE?

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        IS THERE AN INPUT BUFR FILE?

!**   INTERFACE
!     ---------

!        CALL INIIBUFF(CDRUN,CDFILE,KSLOT,
!                      PGLOBBUF,KGLOBBUF,KGLBUFP,
!                      KIBUFMEL,KNOIBUFM,KSTAMESN,KENDMESN)
!     WHERE:
!           CDRUN    = RUN TYPE
!           CDFILE   = TYPE OF DATE IN THE FILE
!           KSLOT    = 6HR TIME SLOT INDEX
!           PGLOBBUF = GLOBAL BUFR OBS. ARRAY
!           KGLOBBUF = GLOBAL BUFR OBS. ARRAY
!           KGLBUFP  = GLOBAL BUFR OBS. ARRAY CURRENT POINTER
!           KIBUFMEL = GLOBAL ARRAY OF BUFR MESSAGE LENGTHS
!           KNOIBUFM = NO. OF INPUT BUFR MESSAGES
!           KSTAMESN = START BUFR MESSAGES NO.
!           KENDMESN = END BUFR MESSAGES NO.

!        INIIBUFF IS CALLED BY SUBROUTINE

!**   METHOD
!     ------

!        THE UNIT FOR THE INPUT BUFR FILE IS OPENED AND TESTED TO SEE IF
!     A FILE IS PRESENT. IF SO, BUFRDDR IS CALLED TO CHECK FOR DDR. AND
!     THEN IF MEMORY RESIDENT INPUT BUFR OBS. ARE REQUESTED THEY ARE
!     LOADED.

!**   EXTERNALS
!     ---------

!        IOREQ   - IO
!        ENDRUN  - ABORT
!        BUFRDDR - CHECK BUFR DDR
!        MODDTTM - MODIFY DATE/TIME
!        RESETDT - RESET DATE/TIME
!        EXPBUFSC- EXPAND BUFR SECTIONS
!        BUFRLOAD- LOAD BUFR OBS. INTO MEMORY

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP
      USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI   ,
     &            NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,
     &            NPSEC4   ,NPKEY    ,NBUCDL   ,LCONVF   ,LTOVSF   ,
     &            LATOVF   ,LSCATF   ,LSSMIF   ,LGEOSF   ,LAUXBF   ,
     &            LFDBBF   ,LTEMBF   ,LCODDR   ,LTVDDR   ,LATDDR   ,
     &            LSCDDR   ,LSSDDR   ,LGEDDR   ,LAUDDR   ,LFBDDR   ,
     &            LTEMDR   ,LIBUFMER
      USE COMSEC1  , ONLY : NS1009   ,NS1010   ,NS1011   ,NS1012
      USE YOMGLP   , ONLY : L3DVAR   ,LCANARI  ,NANDAT   ,NANTIM   ,
     &            NO6HTSL
      USE YOMNUMC  , ONLY : NHOUPDAY ,NDAYFINH
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,
     &            CSCATIO  ,CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CFBBOI   ,
     &            CTEMPBF
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NCONVIO  ,NTOVSIO  ,
     &            NATOVIO  ,NSCATIO  ,NSSMIIO  ,NGEOSIO  ,NA1BUIO  ,
     &            NTEMPBF  ,NFBBOI   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN,CDFILE

!-----------------------------------------------------------------------

      REAL
!    1 ZREC    (JPBFLI  )
     & ZREC    (NPBFLI  )

     & ,PGLOBBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
!    1 IREC    (JPBFLI  )
     & IREC    (NPBFLI  )

!    1,ISUP    (JPSUP   ) , ISEC0  (JPSEC0 ) , ISEC1 (JPSEC1 )
!    2,ISEC2   (JPSEC2  ) , ISEC3  (JPSEC3 ) , ISEC4 (JPSEC4 )
!    3,IKEY    (JPKEY   )
     & ,ISUP    (NPSUP   ) , ISEC0  (NPSEC0 ) , ISEC1 (NPSEC1 )
     & ,ISEC2   (NPSEC2  ) , ISEC3  (NPSEC3 ) , ISEC4 (NPSEC4 )
     & ,IKEY    (NPKEY   )

     & ,KGLOBBUF(NMXGIBUL)

     & ,KIBUFMEL(NMXBR   )

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (IREC(1),ZREC(1))

!-----------------------------------------------------------------------

!        1.             IS THERE AN INPUT BUFR FILE?
!                       ----------------------------

      WRITE(NOUT,'(''0SUBROUTINE INIIBUFF'')')
      WRITE(NOUT,'('' INPUT BUFR FILE INITIALISATION'')')

!*          1.0         PRESET

      IFREQ   = NDAYFINH
      IREPUQN = 0
      ILIM    = 5
      DO J0 = 1 , NPBFLI
        IREC(J0) = 0
      ENDDO

!*          1.0.1       SEE WHAT FILE

      IF(CDFILE.EQ.'CONV OBS')      THEN
        WRITE(NOUT,'('' CONVENTIONAL OBSERVATIONS'')')
        IUNIT  = NCONVIO(KSLOT)
        CLUNIT = CCONVIO(KSLOT)
      ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
        WRITE(NOUT,'('' TOVS OBSERVATIONS'')')
        IUNIT  = NTOVSIO(KSLOT)
        CLUNIT = CTOVSIO(KSLOT)
      ELSEIF(CDFILE.EQ.'LEVEL-1C OBS') THEN
        WRITE(NOUT,'('' LEVEL-1C OBSERVATIONS'')')
        IUNIT  = NATOVIO(KSLOT)
        CLUNIT = CATOVIO(KSLOT)
      ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
        WRITE(NOUT,'('' SCATTEROMETER OBSERVATIONS'')')
        IUNIT  = NSCATIO(KSLOT)
        CLUNIT = CSCATIO(KSLOT)
      ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
        WRITE(NOUT,'('' SSMI/TRMM OBSERVATIONS'')')
        IUNIT  = NSSMIIO(KSLOT)
        CLUNIT = CSSMIIO(KSLOT)
      ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
        WRITE(NOUT,'('' GEOS OBSERVATIONS'')')
        IUNIT  = NGEOSIO(KSLOT)
        CLUNIT = CGEOSIO(KSLOT)
      ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
        WRITE(NOUT,'('' AUXILIARY (1) OBSERVATIONS'')')
        IUNIT  = NA1BUIO(KSLOT)
        CLUNIT = CA1BUIO(KSLOT)
      ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
        WRITE(NOUT,'('' FEEDBACK AUXILIARY OBSERVATIONS'')')
        IUNIT  = NFBBOI (KSLOT)
        CLUNIT = CFBBOI (KSLOT)
      ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
        WRITE(NOUT,'('' TEMPORARY AUXILIARY OBSERVATIONS'')')
        IUNIT  = NTEMPBF(KSLOT)
        CLUNIT = CTEMPBF(KSLOT)
      ELSE
        WRITE(NOUT,'(''0ERROR IN INIIBUFF'')')
        WRITE(NOUT,'('' NOT KNOWN FILE TYPE'')')
        WRITE(NOUT,'('' FILE CONTENT:'',A)') CDFILE
        CALL ENDRUN
      ENDIF

!*          1.1         TEST FOR FILE


!*          1.1.1       OPEN UNIT

      ILENIN = NPBFLI
      ILENOUT= ILENIN
      IUNITS = 0
      IORQTYP  = NIORQTYP( 5)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      IF(LBUFERIO)        THEN
        IORQTYP  = NIORQTYP( 3)
      ELSE
        IORQTYP  = NIORQTYP( 1)
      ENDIF  
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &            IREC,ILENIN,ILENOUT,IUNITS)
!    1           ZREC,ILENIN,ILENOUT,IUNITS)
      IF(CDFILE.EQ.'CONV OBS')      THEN
        NCONVIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
        NTOVSIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'LEVEL-1C OBS') THEN
        NATOVIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
        NSCATIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
        NSSMIIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
        NGEOSIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
        NA1BUIO(KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
        NFBBOI (KSLOT) = IUNIT
      ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
        NTEMPBF(KSLOT) = IUNIT
      ENDIF

!*          1.1.2       READ UNIT (ASSUME THAT IT IS NOT BUFR FILE)

      ILENIN   = NBUCDL
      ILENOUT  = ILENIN
      IUNITS   = 0
      IORQTYP  = NIORQTYP(11)
      CLFILEN  = 'NON-BUFR'
      IFILETYP = NFILETYP( 5)
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &            IREC,ILENIN,ILENOUT,IUNITS)
!    1           ZREC,ILENIN,ILENOUT,IUNITS)

!*          1.1.3       UNIT STATUS

      IF(IUNITS.NE.-1)           THEN
        WRITE(NOUT,'('' FILE NOT PRESENT'')')
        IF(CDFILE.EQ.'CONV OBS')      THEN
          LCONVF(KSLOT)  = .FALSE.
        ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
          LTOVSF(KSLOT) =.FALSE.
        ELSEIF(CDFILE.EQ.'LEVEL-1C OBS') THEN
          LATOVF(KSLOT) =.FALSE.
        ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
          LSCATF(KSLOT)  = .FALSE.
        ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
          LSSMIF(KSLOT)  = .FALSE.
        ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
          LGEOSF(KSLOT)  = .FALSE.
        ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
          LAUXBF(KSLOT)  = .FALSE.
        ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
          LFDBBF  = .FALSE.
        ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
          LTEMBF  = .FALSE.
        ENDIF
        WRITE(NOUT,'('' UNIT STATUS: '',I10)') IUNITS
        ILENIN   = NBUCDL
        ILENOUT  = ILENIN
        IUNITS   = 0
        IORQTYP  = NIORQTYP(31)
        CLFILEN  = 'BUFR'
        IFILETYP = NFILETYP( 3)
        CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   IREC,ILENIN,ILENOUT,IUNITS)
!    1              ZREC,ILENIN,ILENOUT,IUNITS)
        GO TO 2
      ELSE
        WRITE(NOUT,'('' FILE PRESENT'')')
        IF(CDFILE.EQ.'CONV OBS')      THEN
          LCONVF(KSLOT)  = .TRUE.
        ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
          LTOVSF(KSLOT) =.TRUE.
        ELSEIF(CDFILE.EQ.'LEVEL-1C OBS') THEN
          LATOVF(KSLOT) =.TRUE.
        ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
          LSCATF(KSLOT)  = .TRUE.
        ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
          LSSMIF(KSLOT)  = .TRUE.
        ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
          LGEOSF(KSLOT)  = .TRUE.
        ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
          LAUXBF(KSLOT)  = .TRUE.
        ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
          LFDBBF  = .TRUE.
        ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
          LTEMBF  = .TRUE.
        ENDIF
      ENDIF

!*          1.2         GET DDR AND BRANCH OFF

      ILEN = ILENOUT
      LLDDR= .FALSE.
      CALL BUFRDDR(CDRUN,ZREC ,IREC ,ILEN,
     &             LLDDR,IDATE,ITIME      )

      IF(LLDDR)           THEN
        WRITE(NOUT,'('' DDR PRESENT'')')
      ELSE
        WRITE(NOUT,'('' DDR NOT PRESENT'')')
      ENDIF

      IF(CDFILE.EQ.'CONV OBS')      THEN
        LCODDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
        LTVDDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'LEVEL-1C OBS') THEN
        LATDDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
        LSCDDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
        LSSDDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
        LGEDDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
        LAUDDR(KSLOT) = LLDDR
      ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
        LFBDDR        = LLDDR
      ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
        LTEMDR        = LLDDR
      ENDIF

!*          1.2.1       CHECK RUN TYPE

      IF(CDRUN.NE.'MAKE CMA')             THEN
        IF(LLDDR   .AND.
     &   LBUFERIO     )                   THEN
          GO TO 150
        ELSE
          GO TO 140
        ENDIF
      ENDIF

!*          1.3         DATE/TIME CHECKING
!
!                       NOTE: NOT TO BE DONE ANYMORE DUE TO
!                             YEAR 2000 PROBLEMS, AND ALSO
!                             IT IS NOT THAT IMPORTANT SINCE 
!                             EVERY BUFR REPORT DATE/TIME IS CHECKED
!                             LATER ON
!

!     IDTANA =MOD(NANDAT,1000000)
!     ITMANA =NANTIM

!*          1.3.1       DDR PRESENT

      IF(LLDDR)         THEN

!*          1.3.1.1     CHECK THAT DATE AND TIME OF BUFR FILE
!                       AGREE WITH ANALYSIS DATE TIME, AND
!                       MODIFY DATE AND TIME (IMPORATNT FOR 4D)

!       DO JTIM = 0 , NO6HTSL*IFREQ , IFREQ
!         ITMANA = NANTIM + JTIM*10000
!         CALL MODDTTM(IDTANA,ITMANA)
!         IF(IDATE.EQ.IDTANA.AND.ITIME.EQ.ITMANA/100)   THEN
!           CALL RESETDT(IDTANA,ITMANA)
            IF(LBUFERIO)        THEN
              GO TO 150
            ELSE
              GO TO 140
            ENDIF
!         ENDIF
!       ENDDO
!       WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIIBUFF'')')
!       WRITE(NOUT,'('' DATE AND TIME IN BUFR FILE DDR'',
!    &   '' DO NOT AGREE WITH ANALYSIS'',
!    &   '' DATE AND TIME'')')
!       WRITE(NOUT,'('' FILE NAME     = '',A)')   CLUNIT
!       WRITE(NOUT,'('' BUFR DATE     = '',I10)') IDATE
!       WRITE(NOUT,'('' ANALYSIS DATE = '',I10)') NANDAT
!       WRITE(NOUT,'('' BUFR TIME     = '',I10)') ITIME
!       WRITE(NOUT,'('' ANALYSIS TIME = '',I10)') NANTIM
!       CALL ENDRUN

!*          1.3.2       DDR NOT PRESENT

!     ELSE

!*          1.3.2.1     REWIND THE FILE

!       ILENIN   = NBUCDL
!       ILENOUT  = ILENIN
!       IUNITS   = 0
!       IORQTYP  = NIORQTYP(41)
!       CLFILEN  = 'BUFR'
!       IFILETYP = NFILETYP( 3)
!       CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
!    &   IREC,ILENIN,ILENOUT,IUNITS)
!    1              ZREC,ILENIN,ILENOUT,IUNITS)

!*          1.3.2.2     READ UNIT (ASSUME THAT IT IS BUFR FILE)

!1322   CONTINUE
!       ILENIN   = NPBFLI
!       ILENOUT  = ILENIN
!       IUNITS   = 0
!       IORQTYP  = NIORQTYP(11)
!       CLFILEN  = 'BUFR'
!       IFILETYP = NFILETYP( 3)
!       CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
!    &   IREC,ILENIN,ILENOUT,IUNITS)
!    1              ZREC,ILENIN,ILENOUT,IUNITS)

!*          1.3.3.3     UNIT STATUS

!       IF(IUNITS.NE.-1)           THEN
!         WRITE(NOUT,'(''0SUBROUTINE INIIBUFF'')')
!         IF(CDFILE.EQ.'CONV OBS')      THEN
!           LCONVF(KSLOT)  = .FALSE.
!           WRITE(NOUT,'('' CONVENTIONAL OBS. FILE'',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'TOVS OBS') THEN
!           LTOVSF(KSLOT) =.FALSE.
!           WRITE(NOUT,'('' TOVS OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'ATOV OBS') THEN
!           LATOVF(KSLOT) =.FALSE.
!           WRITE(NOUT,'('' ATOVS OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'SCAT OBS') THEN
!           LSCATF(KSLOT)  = .FALSE.
!           WRITE(NOUT,'('' SCAT OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'SSMI OBS') THEN
!           LSSMIF(KSLOT)  = .FALSE.
!           WRITE(NOUT,'('' SSMI/TRMM OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'GEOS OBS') THEN
!           LGEOSF(KSLOT)  = .FALSE.
!           WRITE(NOUT,'('' GEOS OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'AUX1 OBS') THEN
!           LAUXBF(KSLOT)  = .FALSE.
!           WRITE(NOUT,'('' AUX. OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'F.B. OBS') THEN
!           LFDBBF  = .FALSE.
!           WRITE(NOUT,'('' FEEDBACK AUX. OBS. FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ELSEIF(CDFILE.EQ.'TEMP. BF') THEN
!           LTEMBF  = .FALSE.
!           WRITE(NOUT,'('' TEMPORARY BUFR FILE '',
!    &       '' HAS NO BUFR MESSAGE'')')
!         ENDIF
!         WRITE(NOUT,'('' UNIT STATUS: '',I10)')    IUNITS
!         ILENIN   = NPBFLI
!         ILENOUT  = ILENIN
!         IUNITS   = 0
!         IORQTYP  = NIORQTYP(31)
!         CLFILEN  = 'BUFR'
!         IFILETYP = NFILETYP( 3)
!         CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
!    &     IREC,ILENIN,ILENOUT,IUNITS)
!    1                 ZREC,ILENIN,ILENOUT,IUNITS)
!         GO TO 2
!       ENDIF

!*          1.3.2.4     CRACK BUFR SECTIONS AND GET TIME PARAM.

!       IERR=0
!       LLFAIL = .FALSE.
!       CALL EXPBUFSC(IREPUQN,IREC,ZREC,ILENOUT,
!    &   ISUP,ISEC0,ISEC1,ISEC2,
!    &   LLFAIL,IERR               )
!       IF(IERR.NE.0)       THEN
!         IF(IREPUQN.LE.ILIM) THEN
!           WRITE(NOUT,'(''0WARNING IN SUBROUTINE INIIBUFF'')')
!           WRITE(NOUT,'('' CAN NOT CRACK BUFR SECTIONS'')')
!           WRITE(NOUT,'('' WILL TRY NEXT ONE'')')
!           GO TO 1322
!         ELSE
!           WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIIBUFF'')')
!           WRITE(NOUT,'('' '',I2,'' BUFR REPORTS TRIED'',
!    &       '' AND GAVE UP'')') ILIM
!           CALL ENDRUN
!         ENDIF
!       ENDIF

!       IDATE  =ISEC1(NS1011)+ISEC1(NS1010)*100+ISEC1(NS1009)*10000
!       IHRBF  =ISEC1(NS1012)+IYMD2C(IDATE)*NHOUPDAY
!       IDTANA =MOD(NANDAT,1000000)
!       ITMANA =NANTIM

!*          1.3.2.5     MODIFY DATE AND TIME (IMPORTANT FOR 4D)

!       DO JTIM = 0 , NO6HTSL*IFREQ , IFREQ
!         ITMANA = NANTIM + JTIM*10000
!         CALL MODDTTM(IDTANA,ITMANA)
!         IHRANA =ITMANA/10000+IYMD2C(IDTANA)*NHOUPDAY
!         IF(IABS(IHRANA-IHRBF).LE.IFREQ)          THEN
!           CALL RESETDT(IDTANA,ITMANA)
!           GO TO 140
!         ENDIF
!       ENDDO
!       IF(LCANARI.OR.L3DVAR.OR..NOT.LMPP)          THEN
!         WRITE(NOUT,'(''0ERROR IN SUBROUTINE INIIBUFF'')')
!         WRITE(NOUT,'('' BUFR DATE AND TIME ARE MORE THAN ''
!    &     ,I2,/,'' HOURS DIFFERENT FROM ANALYSIS DATE AND TIME'')')
!    &     IFREQ
!         WRITE(NOUT,'('' FILE NAME    = '',A)')   CLUNIT
!         WRITE(NOUT,'('' BUFR DATE    = '',I10)') IDATE
!         WRITE(NOUT,'('' ANALYSIS DATE= '',I10)') NANDAT
!         WRITE(NOUT,'('' BUFR HOUR    = '',I10)') ISEC1(NS1012)
!         WRITE(NOUT,'('' ANALYSIS TIME= '',I10)') NANTIM
!         CALL ENDRUN
!       ELSE
!         WRITE(NOUT,'('' BUFR AND ANALYSIS DATE AND TIME ARE'',
!    &     '' NOT COMPARED'')')
!         WRITE(NOUT,'('' FILE NAME    = '',A)')   CLUNIT
!         WRITE(NOUT,'('' BUFR DATE    = '',I10)') IDATE
!         WRITE(NOUT,'('' ANALYSIS DATE= '',I10)') NANDAT
!         WRITE(NOUT,'('' BUFR HOUR    = '',I10)') ISEC1(NS1012)
!         WRITE(NOUT,'('' ANALYSIS TIME= '',I10)') NANTIM
!       ENDIF
      ENDIF

!*          1.4         REWIND THE FILE

 140  CONTINUE
      ILENIN   = NPBFLI
      ILENOUT  = ILENIN
      IUNITS   = 0
      IORQTYP  = NIORQTYP(41)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &            IREC,ILENIN,ILENOUT,IUNITS)
!    1           ZREC,ILENIN,ILENOUT,IUNITS)

!*          1.5         LOAD BUFR REPORTS

 150  CONTINUE
      IF(LIBUFMER)         THEN
        DO J0 = 1 , NPBFLI
          IREC(J0) = 0
        ENDDO
        CALL BUFRLOAD(IUNIT   ,CLUNIT  ,
     &   ZREC    ,IREC    ,
     &   PGLOBBUF,KGLOBBUF,KGLBUFP ,
     &   KIBUFMEL,KNOIBUFM,KSTAMESN,KENDMESN)
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

 2    CONTINUE
      RETURN
      END SUBROUTINE INIIBUFF
