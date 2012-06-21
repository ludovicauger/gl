      SUBROUTINE DEBUGBEN(KBUFI,PBUFI,
     &                    KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
     &                    KTDLST,KTDEXP,
     &                    PVALUES,CDNAMES,CDUNITS,CDVALS)

!**** SUBROUTINE DEBUGBEN - DEBUG BUFR ENCODER

!        D. VASILJEVIC    ECMWF    17/10/1984

!     PURPOSE
!     -------

!        BUFR ENCODER FAILURE DABUG

!**   INTERFACE
!     ---------

!        CALL ENBUGBDE(KBUFI,PBUFI,
!                      KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4,KKEY, 
!                      KTDLST,KTDLEN,
!                      PVALUES,CDNAMES,CDUNITS,CDVALS)
!     WHERE:
!            KBUFI   = UNEXPANDED BUFR REPORT(S)
!            PBUFI   = UNEXPANDED BUFR REPORT(S)
!            KSUP    = BUFR SUP. ARRAY
!            KSEC0   = BUFR SECTION 0
!            KSEC1   = BUFR SECTION 1
!            KSEC2   = BUFR SECTION 2
!            KSEC3   = BUFR SECTION 3
!            KSEC4   = BUFR SECTION 4
!            KKEY    = BUFR KEY
!            KTDLST  = NON EXPANDED DESCRIPTORS
!            KTDEXP  = EXPANDED DESCRIPTORS
!            PVALUES = EXPANDED VALUES
!            CDNAMES = EXPANDED NAMES
!            CDUNITS = EXPANDED UNITS
!            CDVALS  = EXPANDED VALUES (CHARACTER)

!        DEBUGBEN IS CALLED BY SUBROUTINE TOOLS

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        IOREQ   - IO REQUEST
!        ENDRUN  - ABORT
!        BUPKEY  - ENCODE BUFR KEY
!        ENCBUFR - ENCODE BUFR REPORT

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NPBFLI   ,NPSUP    ,NPSEC0   ,NPSEC1   ,
     &            NPSEC2   ,NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,
     &            NPVALS   ,NPDREP   ,NPCVALS
      USE COMTOOLS , ONLY : LBUGKY
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMCIOD  , ONLY : CBUGDE   ,CBUGEN
      USE YOMIOD   , ONLY : NOUT     ,NBUGDE   ,NBUGEN   ,NIORQTYP ,
     &            NFILETYP
      USE COMDIA   , ONLY : LODEBENP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDNAMES(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDUNITS(NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*(*)
     & CDVALS (NPCVALS)


!-----------------------------------------------------------------------

      REAL
!    1 PVALUES(NPVALS )  ,   PBUFI  (NPBFLI)    ,    ZBUFO  (JPBFLI)
!    2,ZDATA  (JPDREP )
!    3,ZTDLST (JPELEM )  ,   ZTDEXP (JPELEM)
     & PVALUES(NPVALS )  ,   PBUFI  (NPBFLI)    ,    ZBUFO  (NPBFLI)
     & ,ZDATA  (NPDREP )
     & ,ZTDLST (NPELEM )  ,   ZTDEXP (NPELEM)

!    1,ZSUP   (JPSUP )   ,   ZSEC0  (JPSEC0)    ,    ZSEC1  (JPSEC1)
!    2,ZSEC2  (JPSEC2)   ,   ZSEC3  (JPSEC3)    ,    ZSEC4  (JPSEC4)
!    3,ZKEY   (JPKEY )
     & ,ZSUP   (NPSUP )   ,   ZSEC0  (NPSEC0)    ,    ZSEC1  (NPSEC1)
     & ,ZSEC2  (NPSEC2)   ,   ZSEC3  (NPSEC3)    ,    ZSEC4  (NPSEC4)
     & ,ZKEY   (NPKEY )

     & ,ZTDLENA(     1)   ,   ZTDEXLA(     1)    ,    ZPELEMA(     1)
     & ,ZPDREPA(     1)   ,   ZDIM1A (     1)

!-----------------------------------------------------------------------

      INTEGER
!    1 KBUFI  (NPBFLI)   ,   IBUFO  (JPBFLI)    ,    IDATA (JPDREP)
     & KBUFI  (NPBFLI)   ,   IBUFO  (NPBFLI)    ,    IDATA (NPDREP)

     & ,KSUP   (NPSUP )   ,   KSEC0  (NPSEC0)    ,    KSEC1 (NPSEC1)
     & ,KSEC2  (NPSEC2)   ,   KSEC3  (NPSEC3)    ,    KSEC4 (NPSEC4)
     & ,KKEY   (NPKEY )

!    1,ISUP   (JPSUP )   ,   ISEC0  (JPSEC0)    ,    ISEC1 (JPSEC1)
!    2,ISEC2  (JPSEC2)   ,   ISEC3  (JPSEC3)    ,    ISEC4 (JPSEC4)
!    3,IKEY   (JPKEY )
     & ,ISUP   (NPSUP )   ,   ISEC0  (NPSEC0)    ,    ISEC1 (NPSEC1)
     & ,ISEC2  (NPSEC2)   ,   ISEC3  (NPSEC3)    ,    ISEC4 (NPSEC4)
     & ,IKEY   (NPKEY )

     & ,KTDLST (NPELEM)   ,   KTDEXP (NPELEM)
!    2,ITDLST (JPELEM)   ,   ITDEXP (JPELEM)
     & ,ITDLST (NPELEM)   ,   ITDEXP (NPELEM)

     & ,ITDLENA(     1)   ,   ITDEXLA(     1)    ,    IPELEMA(     1) 
     & ,IPDREPA(     1)   ,   IDIM1A (     1)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZBUFO(1),IBUFO(1))

!    1,(ZSUP (1),ISUP (1)),(ZSEC0(1),ISEC0(1)),(ZSEC1(1),ISEC1(1))
!    2,(ZSEC2(1),ISEC2(1)),(ZSEC3(1),ISEC3(1)),(ZSEC4(1),ISEC4(1))
!    3,(ZKEY (1),IKEY (1))

!    1,(ZDATA(1),IDATA(1))

!    1,(ZTDLST (1),ITDLST (1)),(ZTDEXP (1),ITDEXP (1))

!    1,(ZTDLENA(1),ITDLENA(1))
!    2,(ZTDEXLA(1),ITDEXLA(1))
!    3,(ZPELEMA(1),IPELEMA(1))
!    4,(ZDIM1A (1),IDIM1A (1))
!    5,(ZPDREPA(1),IPDREPA(1))

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             PRE-HANDLE BUFR
!                       ---------------


!*          1.2         PRE SET SWITCHES/PARAMETERS

      ITDLEN  =NPELEM
      ITDEXL  =NPELEM
!*
!-----------------------------------------------------------------------

!        2.             READ IN BUGGED BUFR REPORT AND TRY TO DECODE IT
!                       -----------------------------------------------

      IF(LBUGKY)                                    GO TO 3
      IPASS = 0

!*          2.0         PRESET

      LLPRIN   = .FALSE.
      IUNIT    = NBUGEN
      CLUNIT   = CBUGEN
      IUNITS   = 0  
      IORQTYP  = NIORQTYP(11)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)

!*          2.1         READ IN SECTION 0

 210  CONTINUE
      ILENIN = NPSEC0
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ISEC0  ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (SECTION 0)'')')
         GO TO 219
      ENDIF  

!*          2.1.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' SECTION 0'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC0(JWRI)
         ENDDO
      ENDIF

!*          2.2         READ IN SECTION 1

      ILENIN = NPSEC1 
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ISEC1  ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (SECTION 1)'')')
         GO TO 219
      ENDIF  

!*          2.2.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' SECTION 1'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC1(JWRI)
         ENDDO
      ENDIF

!*          2.3         READ IN SECTION 2

      ILENIN = NPSEC2
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ISEC2  ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (SECTION 2)'')')
         GO TO 219
      ENDIF  

!*          2.3.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' SECTION 2'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC2(JWRI)
         ENDDO
      ENDIF

!*          2.4         READ IN SECTION 3

      ILENIN = NPSEC3
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ISEC3  ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (SECTION 3)'')')
         GO TO 219
      ENDIF  

!*          2.4.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' SECTION 3'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC3(JWRI)
         ENDDO
      ENDIF

!*          2.5         READ IN SECTION 4

      ILENIN = NPSEC4
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ISEC4  ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (SECTION 4)'')')
         GO TO 219
      ENDIF  

!*          2.5.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' SECTION 4'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC4(JWRI)
         ENDDO
      ENDIF

!*          2.6         READ IN LEN. OF UNEXPANDED DESCRIPTOR LIST

      ILENIN = 1
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ITDLENA,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (LEN. OF UNEXPANDED DESCRIPTOR'',
     &                '' LIST)'')')
         GO TO 219
      ENDIF  
      ITDLEN = ITDLENA(1)

!*          2.6.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' LEN. OF UNEXPANDED DESCRIPTOR LIST:'',I10)')
     &                ITDLEN
      ENDIF

!*          2.7         READ IN UNEXPANDED DESCRIPTOR LIST

      ILENIN = ITDLEN
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ITDLST ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (UNEXPANDED DESCRIPTOR LIST)'')')
         GO TO 219
      ENDIF  

!*          2.7.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' UNEXPANDED DESCRIPTOR LIST'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ITDLST(JWRI)
         ENDDO
      ENDIF

!*          2.8         READ IN LEN. OF EXPANDED DESCRIPTOR LIST

      ILENIN = 1
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ITDEXLA,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (LEN. OF EXPANDED DESCRIPTOR'',
     &                '' LIST)'')')
         GO TO 219
      ENDIF  
      ITDEXL = ITDEXLA(1)

!*          2.8.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' LEN. OF EXPANDED DESCRIPTOR LIST:'',I10)')
     &                ITDEXL
      ENDIF

!*          2.9         READ IN EXPANDED DESCRIPTOR LIST

      ILENIN = ITDEXL
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            ITDEXP ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (EXPANDED DESCRIPTOR LIST)'')')
         GO TO 219
      ENDIF  

!*          2.9.1       PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' EXPANDED DESCRIPTOR LIST'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ITDEXP(JWRI)
         ENDDO
      ENDIF

!*          2.10        READ IN NPELEM PARAMETER

      ILENIN = 1
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            IPELEMA,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (NPELEM)'')')
         GO TO 219
      ENDIF  
      IPELEM = IPELEMA(1) 

!*          2.10.1      PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' IPELEM:'',I10)') IPELEM
      ENDIF

!*          2.11        READ IN NPDREP PARAMETER

      ILENIN = 1
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            IPDREPA,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (NPDREP)'')')
         GO TO 219
      ENDIF  
      IPDREP = IPDREPA(1) 

!*          2.11.1      PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' IPDREP:'',I10)') IPDREP
      ENDIF

!*          2.12        READ IN IDATA ARRAY

      ILENIN = IPDREP
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            IDATA  ,ILENIN  ,ILENOUT,IUNITS        )

!*          2.12.1      PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' DATA'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,IDATA  (JWRI)
         ENDDO
      ENDIF

!*          2.13        READ IN DIMENSION 1

      ILENIN = 1
      ILENOUT= ILENIN
      CALL IOREQI(IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            IDIM1A ,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (DIMENSION 1)'')')
         GO TO 219
      ENDIF  
      IDIM1  = IDIM1A(1)

!*          2.13.1      PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' IDIM1:'',I10)') IDIM1
      ENDIF

!*          2.14        READ IN VALUES

      ILENIN = IDIM1
      ILENOUT= ILENIN
      CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IUNIT ,CLUNIT,
     &            PVALUES,ILENIN  ,ILENOUT,IUNITS        )
      IF(IUNITS.EQ.0)     THEN
         WRITE(NOUT,'('' END OF FILE (VALUES)'')')
         GO TO 219
      ENDIF  

!*          2.14.1      PRINT

      IF(LODEBENP)       THEN
         WRITE(NOUT,'('' VALUES'')')
         DO JWRI = 1 , ILENIN
           WRITE(NOUT,'('' '',I5,1X,F10.2)') JWRI,PVALUES(JWRI)
         ENDDO
      ENDIF

!*          2.15        UPDATE COUNTER

      IPASS = IPASS + 1

!*          2.16        TRY TO ENCODE IT

      ILENO   = NPBFLI
      LLDEBUG = .FALSE.
      CALL ENCBUFR(IPASS,1,LLDEBUG,
     &             IBUFO,ZBUFO,ILENO,IDATA,ZDATA,
     &             ISUP,ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,IKEY,
     &             ZSUP,ZSEC0,ZSEC1,ZSEC2,ZSEC3,ZSEC4,ZKEY,
     &             ITDLST,ZTDLST,ITDLEN,
     &             ITDEXP,ZTDEXP,ITDEXL,
     &             PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,IDIM1)
!    6             PVALUES,CDNAMES,CDUNITS,CDVALS,IDIM1,1)

!*          2.17        WRITE IT OUT FOR DECODER DEBUGER

      ILENIN = ILENO
      ILENOUT= ILENIN
      IUNIT  = NBUGDE
      CLUNIT = CBUGDE
      IORQTYP  = NIORQTYP(21)  
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT  ,CLUNIT,
     &           IBUFO  ,ILENIN  ,ILENOUT,IBDEUNT        )
      IF(IBDEUNT.NE.-1)     THEN  
        WRITE(NOUT,'(''0WARNING SUBROUTINE DEBUGBEN'')')
        WRITE(NOUT,'('' IO PROBLEM WRITING ENCODED REPORT'',
     &   '' FOR LATER DEBUGGING '')')
        WRITE(NOUT,'('' UNIT NO.   :  '',I5)') NBUGDE
        WRITE(NOUT,'('' UNIT NAME  :  '',A)')  CBUGDE
        WRITE(NOUT,'('' UNIT STATUS:  '',I5)') IBDEUNT
      ENDIF

!*          2.18       GO FOR NEXT ONE (THERE IS NO NEXT ONE)

      GO TO 210


!*          2.19       EXIT

 219  CONTINUE
      WRITE(NOUT,'(''0SUBROUTINE DEBUGBEN; REPORT ENCODENG OK'')')
      WRITE(NOUT,'('' NUMBER OF ENCODED REPORTS:'',I10)') IPASS

      GO TO 4
!*
!-----------------------------------------------------------------------

!        3.             READ IN BUGGED BUFR REPORT KEY
!                       ------------------------------

 3    CONTINUE
      IUNIT    = NBUGEN
      CLUNIT   = CBUGEN
      IUNITS   = 0  
      IORQTYP  = NIORQTYP(11)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)

!*          3.1         READ IN KEY

      ILENIN = NPKEY
      ILENOUT= ILENIN
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           IKEY ,ILENIN,ILENOUT,IUNITS)

!*          3.1.1       PRINT

      WRITE(NOUT,'('' KEY 1'')')
      DO JWRI = 1 , NPKEY
        WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,IKEY (JWRI)
      ENDDO

!*          3.2         READ IN SECTION 1

      ILENIN = NPSEC1
      ILENOUT= ILENIN
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ISEC1,ILENIN,ILENOUT,IUNITS)
!    1           ZSEC1,ILENIN,ILENOUT,IUNITS)

!*          3.2.1       PRINT

      WRITE(NOUT,'('' SECTION 1'')')
      DO JWRI = 1 , NPSEC1
        WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC1(JWRI)
      ENDDO

!*          3.3         READ IN SECTION 2

      ILENIN = NPSEC2
      ILENOUT= ILENIN
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ISEC2,ILENIN,ILENOUT,IUNITS)
!    1           ZSEC2,ILENIN,ILENOUT,IUNITS)

!*          3.3.1       PRINT

      WRITE(NOUT,'('' SECTION 2'')')
      DO JWRI = 1 , NPSEC2
        WRITE(NOUT,'('' '',I5,1X,I10)') JWRI,ISEC2(JWRI)
      ENDDO

!*          3.4        TRY TO ENCODE KEY

      IERR = 0
      CALL BUPKEY(IKEY,ISEC1,ISEC2,IERR)
      IF(IERR.NE.0) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE DEBUGBEN'')')
        WRITE(NOUT,'('' ERROR INSERTING KEY INTO SECTION 2'')')
        WRITE(NOUT,'('' IERR = '',I10)') IERR
        CALL ENDRUN
      ENDIF
      WRITE(NOUT,'(''0SUBROUTINE DEBUGBEN; KEY ENCODENG OK'')')
!*
!-----------------------------------------------------------------------

!        4.       RETURN
!                 ------

 4    CONTINUE
      RETURN
      END SUBROUTINE DEBUGBEN
