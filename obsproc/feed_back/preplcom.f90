      SUBROUTINE PREPLCOM(CDSTID,KOBTYP,KOBTSQ,KOBSTP,KSBTSQ,
     &                    KREPUQN,KN,KSLOT,
     &                    KLOPFM,KLOCELM,
     &                    KNOPFM,KPTFELM,KPTFPACK,KNOF,
     &                    CDPLID,KPLTYP,KPLSTP,KPLPAKET,KPFMNUM,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &                    KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &                    CDNAMES,CDUNITS,CDVALS,PVALUES,KVLENO,
     &                    KPLSUP ,KPLSEC0,KPLSEC1,KPLSEC2,
     &                    KPLSEC3,KPLSEC4,KPLKEY,
     &                    KPLTDLST,KPLTDLEN,KPLTDEXP,KPLTDEXL,
     &                    CDPLNAM,CDPLUNI,CDPLVAL,PPLVAL,KPLNOELN,
     &                    KBUFO,KLEN,KNOREPS,LDENCODE)

!**** SUBROUTINE PREPLCOM - PREPARE BUFR DATA FOR COMPRESSION

!        D. VASILJEVIC   ECMWF     20/02/96

!     PURPOSE
!     -------



!**   INTERFACE
!     ---------



!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        BUCOMP -

!-----------------------------------------------------------------------

      USE YOMBOCTP , ONLY : NBOTSATS ,NBOTSATO ,NBOTERS1
      USE COMBUFR  , ONLY : NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPCVALS
      USE COMSUP   , ONLY : NSP005
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDSTID

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDNAMES (NPELEM ) , CDPLNAM(KPTFELM,KNOPFM,KNOF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS (NPELEM ) , CDPLUNI(KPTFELM,KNOPFM,KNOF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS  (NPCVALS) , CDPLVAL(KPTFELM,KNOPFM,KNOF)

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDPLID  (KNOPFM ,KNOF)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFO   (NPBFLI)

     & ,KPLPAKET(KNOPFM,KNOF),KPLTYP(KNOPFM,KNOF),KPLSTP(KNOPFM,KNOF)

     & ,KSUP    ( NPSUP),KSEC0 (NPSEC0),KSEC1 (NPSEC1)
     & ,KSEC2   (NPSEC2),KSEC3 (NPSEC3),KSEC4 (NPSEC4)
     & ,KKEY    ( NPKEY)
     & ,KTDLST  (NPELEM),KTDEXP(NPELEM)

     & ,KPLSUP  (NPSUP ,KNOPFM,KNOF),KPLSEC0 (NPSEC0,KNOPFM,KNOF)
     & ,KPLSEC1 (NPSEC1,KNOPFM,KNOF),KPLSEC2 (NPSEC2,KNOPFM,KNOF)
     & ,KPLSEC3 (NPSEC3,KNOPFM,KNOF),KPLSEC4 (NPSEC4,KNOPFM,KNOF)
     & ,KPLKEY  (NPKEY ,KNOPFM,KNOF)

     & ,KPLTDLST(NPELEM,KNOPFM,KNOF),KPLTDLEN(KNOPFM,KNOF)
     & ,KPLTDEXP(NPELEM,KNOPFM,KNOF),KPLTDEXL(KNOPFM,KNOF)

     & ,KPLNOELN(KNOPFM,KNOF)

     & ,KPFMNUM (KNOF)

!-----------------------------------------------------------------------

      REAL
     & PVALUES(KVLENO),

     & PPLVAL (NPVALS,KNOPFM,KNOF )
!*
!-----------------------------------------------------------------------

!        0.             CHECK IF COMPRESSION CAN BE DONE
!                       --------------------------------

      IF(KVLENO.GT.KLOCELM) THEN
        WRITE(NOUT,'(''0WARNING IN SUBROUTINE PREPLCOM'')')
        WRITE(NOUT,'('' REQUESTED COMPRESSION CAN NOT'',
     &   '' BE DONE'' )')
        WRITE(NOUT,'('' KVLENO ='',I10)') KVLENO
        WRITE(NOUT,'('' KLOCELM='',I10)') KLOCELM
        GO TO 3
      ENDIF

!*
!-----------------------------------------------------------------------

!        1.             PREPARE BUFR REPORTS FOR COMPRESSION
!                       ------------------------------------


!*          1.0         PRESET

      IDIM1  = KLOCELM
!
      LLSAT  = .FALSE.
      IF(KOBTYP.EQ.NBOTSATS.OR.
     &   KOBTYP.EQ.NBOTSATO.OR.
     &   KOBTYP.EQ.NBOTERS1    ) THEN
        LLSAT= .TRUE.
      ENDIF


!*          1.1         IS DATA FROM THIS PLATFORM ALREADY
!                       BEING ACCUMULATED?
      DO J=1,KNOPFM 
        LLID = .TRUE.
        IF(LLSAT) THEN
          IF(CDPLID(J,KSLOT).NE.CDSTID) LLID = .FALSE.
        ENDIF
        IF(LLID                   .AND.
     &   KPLTYP(J,KSLOT).EQ.KOBTYP.AND.  
     &   KPLSTP(J,KSLOT).EQ.KOBSTP     ) THEN
          IPLTFM      = J
          KPLPAKET(J,KSLOT) = KPLPAKET(J,KSLOT) + 1
          IPAKET      = KPLPAKET(J,KSLOT)
          GO TO 140
        ENDIF
      ENDDO

!*          1.2         IS THERE SPACE TO ADD A NEW PLATFORM TO THE
!                       LIST?
      IF(KPFMNUM(KSLOT).LT.KNOPFM ) THEN
        DO J=1,KNOPFM 
          IF(CDPLID(J,KSLOT).EQ.'        ') THEN
            CDPLID(J,KSLOT)   = CDSTID
            KPLTYP(J,KSLOT)   = KOBTYP
            KPLSTP(J,KSLOT)   = KOBSTP
            IPLTFM            = J
            KPLPAKET(J,KSLOT) = 1
            IPAKET            = KPLPAKET(J,KSLOT)
            KPFMNUM(KSLOT)    = KPFMNUM(KSLOT) + 1
            GO TO 140
          ENDIF
        ENDDO

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
        WRITE(NOUT,'('' INCONSISTENT PLATFORM LIST'')')
        WRITE(NOUT,'('' FOR TIME SLOT:'',I10)') KSLOT
        WRITE(NOUT,'('' CDPLID '')')
        WRITE(NOUT,'(1X,5(A8,5X))') (CDPLID(J,KSLOT),J=1,KNOPFM )
        CALL ENDRUN

!*          1.3         NO SPACE FOR NEW PLATFORM.

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
        WRITE(NOUT,'('' NO SPACE FOR NEW PLATFORM'')')
        WRITE(NOUT,'('' BUFR TYPE   :'',I10)') KOBTYP
        WRITE(NOUT,'('' BUFR SUBTYPE:'',I10)') KOBSTP
        CALL ENDRUN
      ENDIF

!*          1.4.0       CHECK THAT THIS REPORT HAS THE SAME BUFR FORM
!                       OUTPUT ARRAYS
 140  CONTINUE

!*          1.4.1       CHECK THAT THIS REPORT HAS THE SAME BUFR FORM
!                       OUTPUT ARRAYS
      IF(IPAKET.EQ.1) THEN
        DO J=1,NPSUP
          KPLSUP (J,IPLTFM,KSLOT) = KSUP (J)
        ENDDO

        DO J=1,NPSEC0
          KPLSEC0(J,IPLTFM,KSLOT) = KSEC0(J)
        ENDDO

        DO J=1,NPSEC1
          KPLSEC1(J,IPLTFM,KSLOT) = KSEC1(J)
        ENDDO

        DO J=1,NPSEC2
          KPLSEC2(J,IPLTFM,KSLOT) = KSEC2(J)
        ENDDO

        DO J=1,NPSEC3
          KPLSEC3(J,IPLTFM,KSLOT) = KSEC3(J)
        ENDDO

        DO J=1,NPSEC4
          KPLSEC4(J,IPLTFM,KSLOT) = KSEC4(J)
        ENDDO

        DO J=1,KTDLEN
          KPLTDLST(J,IPLTFM,KSLOT) = KTDLST(J)
        ENDDO
        KPLTDLEN(IPLTFM,KSLOT)   = KTDLEN

        DO J=1,KTDEXL
          KPLTDEXP(J,IPLTFM,KSLOT) = KTDEXP(J)
        ENDDO
        KPLTDEXL(IPLTFM,KSLOT)   = KTDEXL

        DO J=1,KVLENO
          CDPLVAL(J,IPLTFM,KSLOT) = CDVALS(J)
        ENDDO

        KPLNOELN(IPLTFM,KSLOT) = KVLENO
      ELSE
        IF(KPLTDLEN(IPLTFM,KSLOT).NE.KTDLEN)       THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
          WRITE(NOUT,'('' BUFR UNEXPANDED DESCRIPTORS LEN.'')')
          WRITE(NOUT,'('' FOR THIS REPORT DO NOT MATCH THOSE'')')
          WRITE(NOUT,'('' OF OTHER REPORTS FOR THIS PLATFORM'')')    
          WRITE(NOUT,'('' PLATFORM= '',I10)') IPLTFM
          WRITE(NOUT,'('' KTDLEN  = '',I10)') KTDLEN
          WRITE(NOUT,'('' KPLTDLEN= '',I10)') KPLTDLEN(IPLTFM,KSLOT)
          WRITE(NOUT,'('' TYPE    = '',I10)') KOBTYP
          WRITE(NOUT,'('' SUBTYPE = '',I10)') KOBSTP
          CALL ENDRUN
        ENDIF
        DO J=1,KTDLEN
          IF(KPLTDLST(J,IPLTFM,KSLOT).NE.KTDLST(J))  THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
            WRITE(NOUT,'('' BUFR UNEXPANDED DESCRIPTORS '')')
            WRITE(NOUT,'('' FOR THIS REPORT DO NOT MATCH THOSE'')')
            WRITE(NOUT,'('' OF OTHER REPORTS FOR THIS PLATFORM'')')    
            WRITE(NOUT,'('' PLATFORM= '',I10)') IPLTFM
            WRITE(NOUT,'('' J       = '',I10)') J
            WRITE(NOUT,'('' KTDLST  = '',I10)') KTDLST(J)
            WRITE(NOUT,'('' KPLTDLST= '',I10)') KPLTDLST(J,IPLTFM,KSLOT)
            WRITE(NOUT,'('' TYPE    = '',I10)') KOBTYP
            WRITE(NOUT,'('' SUBTYPE = '',I10)') KOBSTP
            CALL ENDRUN
          ENDIF
        ENDDO

        IF(KPLTDEXL(IPLTFM,KSLOT).NE.KTDEXL)          THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
          WRITE(NOUT,'('' BUFR EXPANDED DESCRIPTORS LEN.'')')
          WRITE(NOUT,'('' FOR THIS REPORT DO NOT MATCH THOSE'')')
          WRITE(NOUT,'('' OF OTHER REPORTS FOR THIS PLATFORM'')')    
          WRITE(NOUT,'('' PLATFORM= '',I10)') IPLTFM
          WRITE(NOUT,'('' KTDEXL  = '',I10)') KTDEXL
          WRITE(NOUT,'('' KPLTDEXL= '',I10)') KPLTDEXL(IPLTFM,KSLOT)
          WRITE(NOUT,'('' TYPE    = '',I10)') KOBTYP
          WRITE(NOUT,'('' SUBTYPE = '',I10)') KOBSTP
          CALL ENDRUN
        ENDIF
        DO J=1,KTDEXL
          IF(KPLTDEXP(J,IPLTFM,KSLOT).NE.KTDEXP(J))     THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
            WRITE(NOUT,'('' BUFR EXPANDED DESCRIPTORS '')')
            WRITE(NOUT,'('' FOR THIS REPORT DO NOT MATCH THOSE'')')
            WRITE(NOUT,'('' OF OTHER REPORTS FOR THIS PLATFORM'')')    
            WRITE(NOUT,'('' PLATFORM= '',I10)') IPLTFM
            WRITE(NOUT,'('' J       = '',I10)') J
            WRITE(NOUT,'('' KTDEXP  = '',I10)') KTDEXP(J)
            WRITE(NOUT,'('' KPLTDEXP= '',I10)') KPLTDEXP(J,IPLTFM,KSLOT)
            WRITE(NOUT,'('' TYPE    = '',I10)') KOBTYP
            WRITE(NOUT,'('' SUBTYPE = '',I10)') KOBSTP
            CALL ENDRUN
          ENDIF
        ENDDO

!        DO 14193 J=1,KVLENO
!        IF(CDPLVAL (J,IPLTFM).NE.CDVALS(J))     THEN
!           WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
!           WRITE(NOUT,'('' BUFR CVALS '')')
!           WRITE(NOUT,'('' FOR THIS REPORT DO NOT MATCH THOSE'')')
!           WRITE(NOUT,'('' OF OTHER REPORTS FOR THIS PLATFORM'')')    
!           WRITE(NOUT,'('' PLATFORM= '',I10)') IPLTFM
!           WRITE(NOUT,'('' J       = '',I10)') J
!           WRITE(NOUT,'('' CDVALS  = '',A)')   CDVALS(J)
!           WRITE(NOUT,'('' CDPLVAL = '',A)')   CDPLVAL (J,IPLTFM,KSLOT)
!           WRITE(NOUT,'('' TYPE    = '',I10)') KOBTYP
!           WRITE(NOUT,'('' SUBTYPE = '',I10)') KOBSTP
!           CALL ENDRUN
!        ENDIF
!4193    CONTINUE
!        GO TO 142

        IF(KPLNOELN(IPLTFM,KSLOT).NE.KVLENO)          THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREPLCOM'')')
          WRITE(NOUT,'('' NO. OF ELEMENTS '')')
          WRITE(NOUT,'('' FOR THIS REPORT DO NOT MATCH THOSE'')')
          WRITE(NOUT,'('' OF OTHER REPORTS FOR THIS PLATFORM'')')    
          WRITE(NOUT,'('' PLATFORM= '',I10)') IPLTFM
          WRITE(NOUT,'('' J       = '',I10)') J
          WRITE(NOUT,'('' CDVALS  = '',A)')   CDVALS(J)
          WRITE(NOUT,'('' CDPLVAL = '',A)')   CDPLVAL (J,IPLTFM,KSLOT)
          WRITE(NOUT,'('' TYPE    = '',I10)') KOBTYP
          WRITE(NOUT,'('' SUBTYPE = '',I10)') KOBSTP
          CALL ENDRUN
        ENDIF
      ENDIF

!*          1.4.2       COPY VALUES

 142  CONTINUE
      IPOINT = (IPAKET-1)*IDIM1
      DO J=1,KVLENO
        PPLVAL(J+IPOINT,IPLTFM,KSLOT) = PVALUES(J)
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             ENCODE OUTPUT BUFR MESSAGE, IF PACKET IS FULL
!                       ---------------------------------------------


!*          2.2         IF CURRENT PACKET IS FULL, ENCODE OUTPUT
!                       BUFR MESSAGE
      IF(IPAKET.EQ.KPTFPACK) THEN
        IVLENO = KPLSUP (NSP005,IPLTFM,KSLOT)
        KPLSUP (NSP005,IPLTFM,KSLOT) = KVLENO
        CALL ENCPFM(KLOCELM,KPTFPACK,KNOPFM,IPAKET,IPLTFM,
     &   KSLOT,KNOF,
     &   KREPUQN,KN,KOBTYP,KOBTSQ,KOBSTP,KSBTSQ,
     &   KBUFO,ILEN,
     &   KPLSUP  (1,IPLTFM,KSLOT),
     &   KPLSEC0 (1,IPLTFM,KSLOT),
     &   KPLSEC1 (1,IPLTFM,KSLOT),
     &   KPLSEC2 (1,IPLTFM,KSLOT),
     &   KPLSEC3 (1,IPLTFM,KSLOT),
     &   KPLSEC4 (1,IPLTFM,KSLOT),
     &   KPLKEY  (1,IPLTFM,KSLOT),
     &   KPLTDLST(1,IPLTFM,KSLOT),
     &   KPLTDLEN(  IPLTFM,KSLOT),
     &   KPLTDEXP(1,IPLTFM,KSLOT),
     &   KPLTDEXL(  IPLTFM,KSLOT),  
     &   CDPLNAM (1,IPLTFM,KSLOT),
     &   CDPLUNI (1,IPLTFM,KSLOT),
     &   CDPLVAL (1,IPLTFM,KSLOT),
     &   PPLVAL                                )
        KPLSUP (NSP005,IPLTFM,KSLOT) = IVLENO
        KNOREPS                = IPAKET
        KPLPAKET(IPLTFM,KSLOT) =  0
        KLEN                  = ILEN
        LDENCODE              = .TRUE.
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

 3    CONTINUE
      RETURN
      END SUBROUTINE PREPLCOM
