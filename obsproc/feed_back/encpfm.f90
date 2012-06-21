      SUBROUTINE ENCPFM(KMXELM,KMXPKT,KMXPFM,KPAKET,KPLTFM,KSLOT,KOBF,
     &                  KREPUQN,KN,KBOBTYP,KBOBTSQ,KBSUTYP,KBSBTSQ,
     &                  KBUFO,KLENO,
     &                  KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &                  KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &                  CDNAMES,CDUNITS,CDVALS,PVALS)

!**** SUBROUTINE ENCPFM - ENCODE COMPRESSED BUFR RECORD

!        D. VASILJEVIC     ECMWF     9/10/92

!     PURPOSE
!     -------

!        ENCODE AND WRITE OUT COMPRESSED BUFR RECORD

!**   INTERFACE
!     ---------

!        CALL ENCPFM(KMXELM,KMXPKT,KMXPFM,KPAKET,KPLTFM,KSLOT,KOBF,
!                    KREPUQN,KN,KBOBTYP,KBOBTSQ,KBSUTYP,KBSBTSQ,
!                    KBUFO,KLENO,
!                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
!                    KTDLST,KTDLEN,KTDEXP,KTDEXL,
!                    CDNAMES,CDUNITS,CDVALS,PVALS)

!     WHERE: KMXELM  = 
!            KMXPKT  =
!            KMXPFM  =
!            KPAKET  = INPUT NUMBER OF ITEMS IN DATA PACKET
!            KPLTFM  = INPUT PLATFORM NUMBER
!            KSLOT   =
!            KOBF    =
!            KREPUQN =
!            KN      =
!            KBOBTYP =
!            KBOBTSQ =
!            KBSUTYP =
!            KBSBTSQ =
!            KBUFO   =
!            KLENO   =
!            KSUP    =
!            KSEC0   = INPUT BUFR SECTION 0 ARRAY
!            KSEC1   = INPUT BUFR SECTION 1 ARRAY
!            KSEC2   = INPUT BUFR SECTION 2 ARRAY
!            KSEC3   = INPUT BUFR SECTION 3 ARRAY
!            KSEC4   = INPUT BUFR SECTION 4 ARRAY
!            KKEY    = INPUT BUFR KEY ARRAY
!            KTDLST  =
!            KTDLEN  =
!            KTDEXP  =
!            KTDEXL  =
!            CDNAMES =
!            CDUNITS =
!            CDVALS  =
!            PVALS = INPUT VALUES ARRAY

!     ENCPFM IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE LATITUDE AND LONGITUDE BOUNDARIES, AND THE NUMBER OF
!     REPORTS IN THE PACKET ARE INSERTED INTO THE KEY. A COMPRESSED
!     BUFR RECORD IS THEN ENCODED AND WRITTEN TO UNIT KUNIT.

!     EXTERNALS
!     ---------

!        BUUKEY - UNPACK RDB KEY (BUFR LIB)
!        ENDRUN - ERROR EXIT ROUTINE
!        BUPKEY - PACK RDB KEY (BUFR LIB)
!        ENCBUFR- ENCODE BUFR REPORT (HAT ROUTINE)
!        BUFREN - ENCODE BUFR REPORT (BUFR LIB)
!        BUCOMP - ENCODE BUFR REPORT (BUFR LIB)

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBLATPOS ,NBLONPOS ,NPBFLI   ,NPSUP    ,
     &            NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,NPSEC4   ,
     &            NPKEY    ,NPELEM   ,NPVALS   ,NPDREP   ,LBSCOMPR ,
     &            LHATBUEN
      USE COMSEC3  , ONLY : NS3003   ,NS3004   ,NCMPBBP
      USE COMKEY   , ONLY : NKYLNW   ,NKYLTS   ,NKYLNE   ,NKYLTN   ,
     &            NKYNUM
      USE COMDIA   , ONLY : LODEBEN
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES (KMXELM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS (KMXELM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS  (KMXELM )

!-----------------------------------------------------------------------

      INTEGER
     & KBUFO   (NPBFLI )

     & ,KSUP    ( NPSUP ),KSEC0 (NPSEC0),KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2 ),KSEC3 (NPSEC3),KSEC4 (NPSEC4)
     & ,KKEY    ( NPKEY )

     & ,IKEY    ( NPKEY )

     & ,KTDLST  (NPELEM ),KTDEXP(NPELEM)

     & ,IDATA   (NPDREP )

!-----------------------------------------------------------------------

      REAL
     & ZBUFO   (NPBFLI )

     & ,ZSUP    ( NPSUP ),ZSEC0 (NPSEC0),ZSEC1 (NPSEC1)
     & ,ZSEC2   (NPSEC2 ),ZSEC3 (NPSEC3),ZSEC4 (NPSEC4)
     & ,ZKEY    ( NPKEY )

     & ,ZTDLST  (NPELEM ),ZTDEXP(NPELEM)

     & ,PVALS   (KMXELM,KMXPKT,KMXPFM,KOBF)

     & ,ZDATA   (NPDREP )

!-----------------------------------------------------------------------

#include "stmfun.h"

!*       0.             BRANCH OFF
!                       ----------

      IF(LBSCOMPR)                                 GO TO 2

!-----------------------------------------------------------------------


!*       1.             ENCODE COMPRESSED BUFR RECORD (DA CODE)
!                       ---------------------------------------


!*          1.0         FIND THE LATITUDE AND LONGITUDE POINTERS

      ILAT = NBLATPOS(KBSBTSQ,KBOBTSQ)
      ILON = NBLONPOS(KBSBTSQ,KBOBTSQ)

!*          1.1         FIND THE LATITUDE AND LONGITUDE BOUNDARIES
!                       OF THE PACKET OF TOVS DATA

      ZLATS=PVALS(ILAT,1,KPLTFM,KSLOT)
      ZLATN=PVALS(ILAT,1,KPLTFM,KSLOT)
      ZLONW=PVALS(ILON,1,KPLTFM,KSLOT)
      ZLONE=PVALS(ILON,1,KPLTFM,KSLOT)

      IF(ZLONW.LT.0.) THEN
        ZLONW2 = ZLONW + 360.
      ELSE
        ZLONW2 = ZLONW
      ENDIF
      ZLONE2 = ZLONW2

      DO J=1,KPAKET
        ZLAT = PVALS(ILAT,J,KPLTFM,KSLOT)
        ZLON = PVALS(ILON,J,KPLTFM,KSLOT)
        IF(ZLON.LT.0.) THEN
          ZLON2 = ZLON + 360.
        ELSE
          ZLON2 = ZLON
        ENDIF

        IF(ZLAT .LT.ZLATS )   ZLATS  = ZLAT
        IF(ZLAT .GT.ZLATN )   ZLATN  = ZLAT
        IF(ZLON .LT.ZLONW )   ZLONW  = ZLON
        IF(ZLON .GT.ZLONE )   ZLONE  = ZLON
        IF(ZLON2.LT.ZLONW2)   ZLONW2 = ZLON2
        IF(ZLON2.GT.ZLONE2)   ZLONE2 = ZLON2
      ENDDO

      IF(ZLONW2.LE.180..AND.
     &   ZLONE2.GT.180.     ) THEN
        ZLONW = ZLONW2
        ZLONE = ZLONE2 - 360.
      ENDIF

!*          1.2         UPDATE THE RDB KEY TO CONTAIN THE SW AND NE
!                       BOUNDARIES, AND THE NUMBER OF SUBSETS IN THE
!                       PACKET
      IERR=0
      CALL BUUKEY(KSEC1,KSEC2,IKEY,KSUP,IERR)
      IF(IERR.NE.0) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE ENCPFM'')')
        WRITE(NOUT,'('' ERROR EXPANDING RDB KEY'')')
        CALL ENDRUN
      ENDIF

      IKEY(NKYLTS) = NINT(ZLATS * 100 000.) +  9000000
      IKEY(NKYLNW) = NINT(ZLONW * 100 000.) + 18000000
      IKEY(NKYLTN) = NINT(ZLATN * 100 000.) +  9000000
      IKEY(NKYLNE) = NINT(ZLONE * 100 000.) + 18000000
      IKEY(NKYNUM) = KPAKET

      CALL BUPKEY(IKEY,KSEC1,KSEC2,IERR)
      IF(IERR.NE.0) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE ENCPFM'')')
        WRITE(NOUT,'('' ERROR INSERTING KEY INTO SECTION 2'')')
        CALL ENDRUN
      ENDIF

!*          1.3         SET COMPRESSED DATA BIT OF KSEC3(4) TO
!                       COMPRESSED (IE 1), AND NUMBER OF SUBSETS IN
!                       PACKET INTO KSEC3(3)
      KSEC3(NS3003) = KPAKET
      IF(KPAKET.GT.1)    THEN
        KSEC3(NS3004) = INSERT(KSEC3(NS3004),1,NCMPBBP)
      ELSE
        ICOMPRB = IBITS(KSEC3(NS3004),NCMPBBP,1)
        IF(ICOMPRB.EQ.1)   THEN
          KSEC3(NS3004) = IBCLR(KSEC3(NS3004),NCMPBBP)
        ENDIF
      ENDIF

!*          1.4         ENCODE COMPRESSED BUFR REPORT

!     LLDEBUG = .TRUE.
      LLDEBUG = LODEBEN
      IDIM1   = KMXELM
      IDIM2   = KMXELM * KPAKET
      ILENO   = NPBFLI
      IF(LHATBUEN)        THEN

!*          1.4.1       CALL HAT ENCODER

        CALL ENCBUFR(KREPUQN,KN,LLDEBUG,
     &   KBUFO,ZBUFO,ILENO,IDATA,ZDATA,
     &   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &   ZSUP,ZSEC0,ZSEC1,ZSEC2,ZSEC3,ZSEC4,ZKEY,
     &   KTDLST,ZTDLST,KTDLEN,
     &   KTDEXP,ZTDEXP,KTDEXL,
     &   PVALS(1,1,KPLTFM,KSLOT),CDNAMES,CDUNITS,CDVALS,
     &   IDIM1,IDIM2)

!*          1.4.2       CALL ENCODER STRAIGHT

      ELSE
        CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,
     &   KTDLEN,KTDLST,
     &   NPDREP,IDATA,
     &   IDIM1,IDIM2,PVALS(1,1,KPLTFM,KSLOT),CDVALS,
     &   ILENO,KBUFO,IERR)

!*          1.4.2.1     FATAL ERROR PROCESSING

        IF(IERR.GT.0) THEN
          WRITE(NOUT,'(''0FATAL ERROR IN SUBROUTINE ENCPFM'')')
          WRITE(NOUT,'('' ERROR ENCODING BUFR RECORD'')')
          WRITE(NOUT,'('' IERR            = '',I10)') IERR
          WRITE(NOUT,'('' PLATFORM = '',I10)') KPLTFM
          WRITE(NOUT,'('' TIME SLOT= '',I10)') KSLOT
          WRITE(NOUT,'('' PAKET    = '',I10)') KPAKET
          WRITE(NOUT,'('' TYPE     = '',I10)') KBOBTYP
          WRITE(NOUT,'('' SUBTYPE  = '',I10)') KBSUTYP
          WRITE(NOUT,'('' LIST OF UNEXPANDED DESCRIPTORS'',
     &     '' FOLLOWS:'')')
          DO JPR=1,KTDLEN
            WRITE(NOUT,'('' SEQ. NO.= '',I5,'' DESCRIPTOR='',I10)')
     &            JPR,KTDLST(JPR)
          ENDDO
          WRITE(NOUT,'('' LIST OF VALUES FOLLOWS:'')')
          DO JPR2=1,KPAKET
            WRITE(NOUT,'('' PAKET NO.= '',I5)') JPR2
            DO JPR1=1,KMXELM
              WRITE(NOUT,'('' SEQ. NO.= '',I5,'' VALUE: '',F15.5)')
     &         JPR1,PVALS(JPR1,JPR2,KPLTFM,KSLOT)
            ENDDO
          ENDDO
          CALL ENDRUN

!*          1.4.2.2     "NON-FATAL" ERROR PROCESSING

        ELSEIF(IERR.LT.  0) THEN
          IF(IERR.EQ.-28.OR.
     &     IERR.EQ.-33    )  THEN
            WRITE(NOUT,'(''0NON-FATAL ERROR IN SUBROUTINE ENCPFM'')')
            WRITE(NOUT,'('' WHEN ENCODING BUFR RECORD'')')
            WRITE(NOUT,'('' IERR = '',I10)') IERR
            WRITE(NOUT,'('' PLATFORM = '',I10)') KPLTFM
            WRITE(NOUT,'('' TIME SLOT= '',I10)') KSLOT
            WRITE(NOUT,'('' PAKET    = '',I10)') KPAKET
            WRITE(NOUT,'('' SUBTYPE  = '',I10)') KBSUTYP
          ELSE
            WRITE(NOUT,'(''0NON-FATAL ERROR IN SUBROUTINE ENCPFM'',
     &       '' HAS BECOME FATAL ONE'')')
            WRITE(NOUT,'('' ERROR ENCODING BUFR RECORD'')')
            WRITE(NOUT,'('' IERR = '',I10)') IERR
            WRITE(NOUT,'('' PLATFORM = '',I10)') KPLTFM
            WRITE(NOUT,'('' TIME SLOT= '',I10)') KSLOT
            WRITE(NOUT,'('' PAKET    = '',I10)') KPAKET
            WRITE(NOUT,'('' TYPE     = '',I10)') KBOBTYP
            WRITE(NOUT,'('' SUBTYPE  = '',I10)') KBSUTYP
            WRITE(NOUT,'('' LIST OF UNEXPANDED DESCRIPTORS'',
     &       '' FOLLOWS:'')')
            DO JPR=1,KTDLEN
              WRITE(NOUT,'('' SEQ. NO.= '',I5,'' DESCRIPTOR='',I10)')
     &         JPR,KTDLST(JPR)
            ENDDO
            WRITE(NOUT,'('' LIST OF VALUES FOLLOWS:'')')
            DO JPR2=1,KPAKET
              WRITE(NOUT,'('' PAKET NO.= '',I5)') JPR2
              DO JPR1=1,KMXELM
                WRITE(NOUT,'('' SEQ. NO.= '',I5,'' VALUE: '',F15.5)')
     &           JPR1,PVALS(JPR1,JPR2,KPLTFM,KSLOT)
              ENDDO
            ENDDO
            CALL ENDRUN
          ENDIF
        ENDIF
      ENDIF
      GO TO 3
!*
!-----------------------------------------------------------------------

!        2.       ENCODE COMPRESSED BUFR RECORD (MET. APS. CODE)
!                 ----------------------------------------------

 2    CONTINUE

!*          2.1         ENCODE IT


!*          2.1.1       CALL HAT ENCODER


!*          2.1.2       STREIGHT BUFR COMPRESS

      IFIRST   = 1
      ILAST    = KPAKET
      ILEN     = NPBFLI
      IDIM1    = KMXELM
      IERR     = 0
      CALL BUCOMP (IFIRST,ILAST,
     &             KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,
     &             IDIM1,CDNAMES,CDUNITS,
     &             NPVALS,PVALS(1,1,KPLTFM,KSLOT),CDVALS,
     &             KTDLEN,KTDLST,
     &             KTDEXL,KTDEXP,
     &             ILENO,KBUFO,IERR)

!*          2.1.2.1     FATAL ERROR PROCESSING

      IF(IERR.GT.0) THEN
        WRITE(NOUT,'(''0FATAL ERROR IN SUBROUTINE ENCPFM'')')
        WRITE(NOUT,'('' ERROR ENCODING BUFR RECORD'')')
        WRITE(NOUT,'('' IERR            = '',I10)') IERR
        WRITE(NOUT,'('' PLATFORM = '',I10)') KPLTFM
        WRITE(NOUT,'('' TIME SLOT= '',I10)') KSLOT
        WRITE(NOUT,'('' PAKET    = '',I10)') KPAKET
        WRITE(NOUT,'('' TYPE     = '',I10)') KBOBTYP
        WRITE(NOUT,'('' SUBTYPE  = '',I10)') KBSUTYP
        WRITE(NOUT,'('' LIST OF UNEXPANDED DESCRIPTORS'',
     &   '' FOLLOWS:'')')
        DO JPR=1,KTDLEN
          WRITE(NOUT,'('' SEQ. NO.= '',I5,'' DESCRIPTOR='',I10)')
     &     JPR,KTDLST(JPR)
        ENDDO
        WRITE(NOUT,'('' LIST OF VALUES FOLLOWS:'')')
        DO JPR2=1,KPAKET
          WRITE(NOUT,'('' PAKET NO.= '',I5)') JPR2
          DO JPR1=1,KMXELM
            WRITE(NOUT,'('' SEQ. NO.= '',I5,'' VALUE: '',F15.5)')
     &       JPR1,PVALS(JPR1,JPR2,KPLTFM,KSLOT)
          ENDDO
        ENDDO
        CALL ENDRUN

!*          2.1.2.2     "NON-FATAL" ERROR PROCESSING

      ELSEIF(IERR.LT.  0) THEN
        IF(IERR.EQ.-28.OR.
     &   IERR.EQ.-33    )  THEN
          WRITE(NOUT,'(''0NON-FATAL ERROR IN SUBROUTINE ENCPFM'')')
          WRITE(NOUT,'('' WHEN ENCODING BUFR RECORD'')')
          WRITE(NOUT,'('' IERR = '',I10)') IERR
          WRITE(NOUT,'('' PLATFORM = '',I10)') KPLTFM
          WRITE(NOUT,'('' PAKET    = '',I10)') KPAKET
          WRITE(NOUT,'('' TYPE     = '',I10)') KBOBTYP
          WRITE(NOUT,'('' SUBTYPE  = '',I10)') KBSUTYP
        ELSE
          WRITE(NOUT,'(''0NON-FATAL ERROR IN SUBROUTINE ENCPFM'',
     &     '' HAS BECOME FATAL ONE'')')
          WRITE(NOUT,'('' ERROR ENCODING BUFR RECORD'')')
          WRITE(NOUT,'('' IERR = '',I10)') IERR
          WRITE(NOUT,'('' PLATFORM = '',I10)') KPLTFM
          WRITE(NOUT,'('' TIME SLOT= '',I10)') KSLOT
          WRITE(NOUT,'('' PAKET    = '',I10)') KPAKET
          WRITE(NOUT,'('' TYPE     = '',I10)') KBOBTYP
          WRITE(NOUT,'('' SUBTYPE  = '',I10)') KBSUTYP
          WRITE(NOUT,'('' LIST OF UNEXPANDED DESCRIPTORS'',
     &     '' FOLLOWS:'')')
          DO JPR=1,KTDLEN
            WRITE(NOUT,'('' SEQ. NO.= '',I5,'' DESCRIPTOR='',I10)')
     &            JPR,KTDLST(JPR)
          ENDDO
          WRITE(NOUT,'('' LIST OF VALUES FOLLOWS:'')')
          DO JPR2=1,KPAKET
            WRITE(NOUT,'('' PAKET NO.= '',I5)') JPR2
            DO JPR1=1,KMXELM
              WRITE(NOUT,'('' SEQ. NO.= '',I5,'' VALUE: '',F15.5)')
     &         JPR1,PVALS(JPR1,JPR2,KPLTFM,KSLOT)
            ENDDO
          ENDDO
          CALL ENDRUN
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.       SET OUTPUT BUFR MASSGE LEN.
!                 ---------------------------

 3    CONTINUE
      KLENO = ILENO
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

      RETURN
      END SUBROUTINE ENCPFM
