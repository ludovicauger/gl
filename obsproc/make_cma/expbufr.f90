      SUBROUTINE EXPBUFR(KBUFREP,PBUFREP,KBUFLEN,LDWDEBUG,KREPUQN,
     &                   KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY,
     &                   KTDLST,KTDLEN,KTDEXP,KTDEXL,
     &                   PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)

!**** SUBROUTINE EXPBUFR - EXPAND BUFR REPORT(S)

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        EXPAND BUFR REPORT(S)

!**   INTERFACE
!     ---------

!        CALL EXPBUFR(KBUFREP,KBUFLEN,KREPUQN,
!                     KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY
!                     KTDLST,KTDLEN,KTDEXP,KTDLST
!                     KTDLST ,KTDEXP
!                     PVALUES,CDNAMES,CDUNITS,CDVALS,KDIM1,KDIM2)
!     WHERE:
!            KBUFREP = UNEXPANDED BUFR REPORT(S)
!            KBUFLEN = LEN. OF BUFR REPORT(S)
!            LDWDEBUG= DEBUG WRITE SWITCH
!            KREPUQN = BUFR REPORT UNIQUE NO.
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            KTDLST  = NON EXPANDED DESCRIPTORS
!            KTDLEN  = LEN. OF KTDLST
!            KTDEXP  = EXPANDED DESCRIPTORS
!            KTDEXL  = LEN. OF KTDEXP
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  = EXPANDED VALUES (CH)
!            KDIM1   = DIMENSION 1
!            KDIM2   = DIMENSION 2

!        EXPBUFR IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE EXPANDED BUFR DECRIPTORS, NAMES AND UNITS ARRAYS ARE
!     CHECKED TO SEE IF THEY AGREE WITH THE EXPECTED FORMAT. THEN
!     THE CMA AIREP RECORD IS BUILT UP FROM THE BUFR ARRAYS.


!     EXTERNALS
!     ---------

!        IOREQ   - IO
!        BUFREX  - EXPAND BUFR VALUES
!        ENDRUN  - ABORT
!        BUSEL   - GET BUFR DESCRIPTORS
!        BUUKEY  - GET BUFR KEY

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMIOD   , ONLY : NOUT     ,NBUGDE   ,NIORQTYP ,NFILETYP
      USE YOMCIOD  , ONLY : CBUGDE

#include "implic.h"
      CHARACTER*14 CLUNIT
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
     & PVALUES(KDIM1,KDIM2),  PBUFREP(KBUFLEN)

!-----------------------------------------------------------------------

      INTEGER
     & KBUFREP(KBUFLEN)

     & ,KSUP   (NPSUP  )   ,   KSEC0  (NPSEC0 )    ,    KSEC1 (NPSEC1 )
     & ,KSEC2  (NPSEC2 )   ,   KSEC3  (NPSEC3 )    ,    KSEC4 (NPSEC4 ) 
     & ,KKEY   (NPKEY  )

     & ,KTDLST (NPELEM )   ,   KTDEXP (NPELEM )

!-----------------------------------------------------------------------

#include "stmfun.h"
!*

!        1.        BUFR EXPANSION
!                  --------------


!*          1.1    EXTRACT VLAUES

      IERR = 0
      CALL BUFREX(KBUFLEN,KBUFREP,
     &            KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,
     &            KDIM1,CDNAMES,CDUNITS,NPVALS,PVALUES,CDVALS,IERR)
      IF(IERR.NE.0) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE EXPBUFR'')')
        WRITE(NOUT,'('' ERROR EXPANDING BUFR RECORD'')')
        WRITE(NOUT,'('' IERR = '',I10)') IERR
        WRITE(NOUT,'('' DIMENSION 1= '',I10)') KDIM1
        WRITE(NOUT,'('' DIMENSION 2= '',I10)') KDIM2
        WRITE(NOUT,'('' REPORT NO. = '',I10)') KREPUQN
        IF(LDWDEBUG)    THEN 
          ILENIN = KBUFLEN
          ILENOUT= ILENIN
          IUNIT  = NBUGDE
          CLUNIT = CBUGDE
          IORQTYP  = NIORQTYP(21)  
          CLFILEN  = 'BUFR'
          IFILETYP = NFILETYP( 3)  
          CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     KBUFREP,ILENIN,ILENOUT,IBUGDNT)
!    1                  PBUFREP,ILENIN,ILENOUT,IBUGDNT)
          IF(IBUGDNT.NE.-1)       THEN
            WRITE(NOUT,'('' I/O PROBLEM ON DEBUG FILE'')')
          ENDIF 
#ifdef FUJITSU
          CALL FLUSH(NBUGDE)
#endif
          WRITE(NOUT,'('' REPORT SAVED ON DECODING DEBUG FILE'')')
        ENDIF 
        CALL ENDRUN
      ENDIF

!*          1.2    EXTRACT BUFR DESCRIPTORS

      IERR = 0
      CALL BUSEL (KTDLEN,KTDLST,KTDEXL,KTDEXP,IERR)
      IF(IERR.NE.0) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE EXPBUFR'')')
        WRITE(NOUT,'('' ERROR EXTRACTING BUFR DESCRIPTORS'')')
        WRITE(NOUT,'('' IERR      = '',I10)') IERR
        WRITE(NOUT,'('' REPORT NO.= '',I10)') KREPUQN
        IF(LDWDEBUG)    THEN 
          ILENIN   = KBUFLEN
          ILENOUT  = ILENIN
          IUNIT    = NBUGDE
          CLUNIT   = CBUGDE
          IORQTYP  = NIORQTYP(21)  
          CLFILEN  = 'BUFR'
          IFILETYP = NFILETYP( 3)  
          CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     KBUFREP,ILENIN,ILENOUT,IBUGDNT)
!    1                  PBUFREP,ILENIN,ILENOUT,IBUGDNT)
          IF(IBUGDNT.NE.-1)       THEN
            WRITE(NOUT,'('' I/O PROBLEM ON DEBUG FILE'')')
          ENDIF 
#ifdef FUJITSU
          CALL FLUSH(NBUGDE)
#endif
          WRITE(NOUT,'('' REPORT SAVED ON DECODING DEBUG FILE'')')
        ENDIF 
        CALL ENDRUN
      ENDIF

!*          1.3    EXPAND DATA BASE (RDB) KEY

      IERR = 0
      CALL BUUKEY(KSEC1,KSEC2,KKEY,KSUP,IERR)
      IF(IERR.NE.0) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE EXPBUFR'')')
        WRITE(NOUT,'('' ERROR EXPANDING KEY'')')
        WRITE(NOUT,'('' IERR      = '',I10)') IERR
        WRITE(NOUT,'('' REPORT NO.= '',I10)') KREPUQN
        IF(LDWDEBUG)    THEN 
          ILENIN   = KBUFLEN
          ILENOUT  = ILENIN
          IUNIT    = NBUGDE
          CLUNIT   = CBUGDE
          IORQTYP  = NIORQTYP(21)  
          CLFILEN  = 'BUFR'
          IFILETYP = NFILETYP( 3)  
          CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &     KBUFREP,ILENIN,ILENOUT,IBUGDNT)
!    1                  PBUFREP,ILENIN,ILENOUT,IBUGDNT)
          IF(IBUGDNT.NE.-1)       THEN
            WRITE(NOUT,'('' I/O PROBLEM ON DEBUG FILE'')')
          ENDIF 
#ifdef FUJITSU
          CALL FLUSH(NBUGDE)
#endif
          WRITE(NOUT,'('' REPORT SAVED ON DECODING DEBUG FILE'')')
        ENDIF 
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.        RETURN
!                  ------
      RETURN
      END SUBROUTINE EXPBUFR
