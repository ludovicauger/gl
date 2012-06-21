      SUBROUTINE ENCBUFR(KREPUQN,KN,LDDEBUG,
     &                   KBUFO,PBUFO,KLENO,KDATA,PDATA,
     &                   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &                   PSUP,PSEC0,PSEC1,PSEC2,PSEC3,PSEC4,PKEY, 
     &                   KTDLST,PTDLST,KTDLEN,
     &                   KTDEXP,PTDEXP,KTDEXL,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!**** SUBROUTINE ENCBUFR - ENCODE BUFR REPORT

!        D. VASILJEVIC   ECMWF     27/09/93

!     PURPOSE
!     -------

!        ENCODE BUFR REPORT

!**   INTERFACE
!     ---------


!        CALL ENCBUFR(KREPUQN,KN,LDDEBUG,
!                     KBUFO,PBUFO,KLENO,KDATA,PDATA,
!                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                     PSUP,PSEC0,PSEC1,PSEC2,PSEC3,PSEC4,PKEY, 
!                     KTDLST,PTDLST,KTDLEN,
!                     KTDEXP,PTDEXP,KTDEXL,
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
!     WHERE:
!            KREPUQN = BUFR MESSAGE (PACKET) NO.
!            KN      = BUFR REPORT NO. WITHIN THE MESSAGE
!            KBUFO   = ENCODED BUFR REPORT
!            PBUFO   = ENCODED BUFR REPORT
!            KLENO   = KBUFO LENGTH
!            LDDEBUG = DEBUG SWITCH
!            KDATA   = BUFR DATA ARRAY
!            PDATA   = BUFR DATA ARRAY
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            PSUP    = BUFR SUP. ARRAY
!            PSEC0   = BUFR SECTION 0
!            PSEC1   = BUFR SECTION 1
!            PSEC2   = BUFR SECTION 2
!            PSEC3   = BUFR SECTION 3
!            PSEC4   = BUFR SECTION 4
!            PKEY    = BUFR KEY
!            KTDLST  = NON EXPANDED DESCRIPTORS
!            PTDLST  = NON EXPANDED DESCRIPTORS
!            KTDLEN  = LEN. OF KTDLST/PTDLST
!            KTDEXP  = EXPANDED DESCRIPTORS
!            PTDEXP  = EXPANDED DESCRIPTORS
!            KTDEXL  = LEN. OF KTDEXP/PTDEXP
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  =
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2


!        ENCBUFR IS CALLED BY

!     METHOD
!     ------

!        BUFR ENCODER IS USED.

!     EXTERNALS
!     ---------

!        IOREQ  - IO
!        BUFREN - ENCODE BUFR REPORT (BUFR LIB)
!        ENDRUN - ABORT

!-----------------------------------------------------------------------



      USE COMBUFR  , ONLY : NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPDREP   ,NPCVALS
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMCIOD  , ONLY : CLUNIT   ,CBUGEN
      USE YOMIOD   , ONLY : NOUT     ,NBUGEN   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS  (NPCVALS)


!-----------------------------------------------------------------------

      REAL
     & PVALUES (NPVALS)  ,   PBUFO  (NPBFLI)
     & ,PTDLST  (NPELEM)  ,   PTDEXP (NPELEM)

     & ,PSUP    (NPSUP )  ,   PSEC0  (NPSEC0)    ,    PSEC1  (NPSEC1)
     & ,PSEC2   (NPSEC2)  ,   PSEC3  (NPSEC3)    ,    PSEC4  (NPSEC4)
     & ,PKEY    (NPKEY )

     & ,PDATA   (NPDREP)

     & ,ZTDLENA (     1)  ,   ZTDEXLA(     1)    ,    ZPELEMA(     1)
     & ,ZPDREPA (     1)  ,   ZDIM1A (     1)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFO  (NPBFLI)
     & ,KTDLST (NPELEM)   ,   KTDEXP (NPELEM)

     & ,KSUP   (NPSUP )   ,   KSEC0  (NPSEC0)    ,    KSEC1  (NPSEC1)
     & ,KSEC2  (NPSEC2)   ,   KSEC3  (NPSEC3)    ,    KSEC4  (NPSEC4)
     & ,KKEY   (NPKEY )

     & ,KDATA  (NPDREP)

     & ,ITDLENA(     1)   ,   ITDEXLA(     1)    ,    IPELEMA(     1)
     & ,IPDREPA(     1)   ,   IDIM1A (     1)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZTDLENA(1),ITDLENA(1))
!    2,(ZTDEXLA(1),ITDEXLA(1))
!    3,(ZPELEMA(1),IPELEMA(1))
!    4,(ZDIM1A (1),IDIM1A (1))
!    5,(ZPDREPA(1),IPDREPA(1))

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             ENCODE BUFR REPORT
!                       ------------------


!*          1.1         ENCODE SINGLE BUFR REPORT

      IERR = 0
      CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KTDLEN,KTDLST,
     &            NPDREP,KDATA,KDIM1,KDIM2,PVALUES,
     &            CDVALS,KLENO,KBUFO,IERR)
!    1            NPELEM,KDATA,KDIM1,KDIM1,PVALUES,
!    2            CDVALS,KLENO,KBUFO,IERR)

!*          1.2         ERROR HANDLING

      IF(IERR.NE.0) THEN

!*          1.2.1       NON-FATAL ERROR

        IF(IERR.EQ.-28.OR.
     &   IERR.EQ.-33    ) THEN
          WRITE(NOUT,'(''0NON-FATAL ERROR IN SUBROUTINE ENCBUFR'')')
          WRITE(NOUT,'('' WHEN ENCODING BUFR RECORD'')')
          WRITE(NOUT,'('' IERR                 = '',I10)') IERR
          WRITE(NOUT,'('' BUFR REPORT/PAKET    = '',I10)') KREPUQN
          WRITE(NOUT,'('' REP. NO. WITHIN PAKET= '',I10)') KN

          WRITE(NOUT,'('' UNEXPANDED DESCRIPTORS LEN.='',I10)') KTDLEN

          WRITE(NOUT,'('' UNEXPANDED DESCRIPTORS LIST FOLLOWS'')')
          DO JO = 1 , KTDLEN
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KTDLST(JO)
          ENDDO

          WRITE(NOUT,'('' EXPANDED DESCRIPTORS LEN.='',I10)') KTDEXL

          WRITE(NOUT,'('' EXPANDED DESCRIPTORS LIST FOLLOWS'')')
          DO JO = 1 , KTDEXL
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KTDEXP(JO)
          ENDDO

          WRITE(NOUT,'('' DIMENSION 1='',I10)') KDIM1

          WRITE(NOUT,'('' LIST OF VALUES FOLLOWS'')')
          DO JO = 1,KDIM1
            WRITE(NOUT,'('' '',I5,1X,F10.2)') JO,PVALUES(JO)
          ENDDO

!*          1.2.2       FATAL ERROR

        ELSE
          WRITE(NOUT,'(''0FATAL ERROR IN SUBROUTINE ENCBUFR'')')
          WRITE(NOUT,'('' WHEN ENCODING BUFR RECORD'')')
          WRITE(NOUT,'('' IERR                 = '',I10)') IERR
          WRITE(NOUT,'('' BUFR REPORT/PAKET    = '',I10)') KREPUQN
          WRITE(NOUT,'('' REP. NO. WITHIN PAKET= '',I10)') KN

!*          1.2.2.1     PRINT ARGUMENTS

          WRITE(NOUT,'('' SECTION 0'')')
          DO JO = 1 , NPSEC0
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC0(JO)
          ENDDO

          WRITE(NOUT,'('' SECTION 1'')')
          DO JO = 1 , NPSEC1
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC1(JO)
          ENDDO

          WRITE(NOUT,'('' SECTION 2'')')
          DO JO = 1 , NPSEC2
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC2(JO)
          ENDDO

          WRITE(NOUT,'('' SECTION 3'')')
          DO JO = 1 , NPSEC3
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC3(JO)
          ENDDO

          WRITE(NOUT,'('' SECTION 4'')')
          DO JO = 1 , NPSEC4
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KSEC4(JO)
          ENDDO

          WRITE(NOUT,'('' UNEXPANDED DESCRIPTORS LEN.='',I10)') KTDLEN

          WRITE(NOUT,'('' UNEXPANDED DESCRIPTORS LIST FOLLOWS'')')
          DO JO = 1 , KTDLEN
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KTDLST(JO)
          ENDDO

          WRITE(NOUT,'('' EXPANDED DESCRIPTORS LEN.='',I10)') KTDEXL

          WRITE(NOUT,'('' EXPANDED DESCRIPTORS LIST FOLLOWS'')')
          DO JO = 1 , KTDEXL
            WRITE(NOUT,'('' '',I5,1X,I10)') JO,KTDEXP(JO)
          ENDDO

          WRITE(NOUT,'('' DIMENSION 1='',I10)') KDIM1

          WRITE(NOUT,'('' LIST OF VALUES FOLLOWS'')')
          DO JO = 1,KDIM1
            WRITE(NOUT,'('' '',I5,1X,F10.2)') JO,PVALUES(JO)
          ENDDO

!*          1.2.2.2     WRITE OUT FOR DEBUGGING

          IF(.NOT.LDDEBUG)           GO TO 1223

          IUNIT = NBUGEN
          CLUNIT= CBUGEN
          IUNITS= 0
          IORQTYP  = NIORQTYP(21)
          CLFILE   = 'ORDINARY'
          IFILETYP = NFILETYP( 2)

          ILENIN = NPSEC0
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KSEC0  ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = NPSEC1
          ILENOUT= ILENIN
          CALL IOREQ (IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KSEC1  ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = NPSEC2
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KSEC2  ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = NPSEC3
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KSEC3  ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = NPSEC4
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KSEC4  ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN      = 1
          ILENOUT     = ILENIN
          ITDLENA (1) = KTDLEN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     ITDLENA,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = KTDLEN
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KTDLST ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN     = 1
          ILENOUT    = ILENIN
          ITDEXLA (1)= KTDEXL
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     ITDEXLA,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = KTDEXL
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KTDEXP ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN     = 1
          ILENOUT    = ILENIN
          IPELEMA(1) = NPELEM
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     IPELEMA,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN     = 1
          ILENOUT    = ILENIN
          IPDREPA(1) = NPDREP
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     IPDREPA,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = NPDREP
          ILENOUT= ILENIN
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     KDATA  ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN      = 1
          ILENOUT     = ILENIN
          IDIM1A  (1) = KDIM1
          CALL IOREQI(IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     IDIM1A ,ILENIN  ,ILENOUT,IUNITS        )

          ILENIN = KDIM1
          ILENOUT= ILENIN
          CALL IOREQ (IORQTYP,IFILETYP,CLFILE ,IUNIT ,CLUNIT,
     &     PVALUES,ILENIN  ,ILENOUT,IUNITS        )

          WRITE(NOUT,'('' DEBUGGING PARAMETERS SAVED ON ENCODING'',
     &     '' DEBUG FILE'')')

#ifdef FUJITSU
          CALL FLUSH(NBUGEN)
#endif

!*          1.2.2.3     FINISH FATAL ERROR PROCESING

 1223     CONTINUE
          CALL ENDRUN
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE ENCBUFR
