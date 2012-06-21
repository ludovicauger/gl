      SUBROUTINE GETOCMAR(KSLOT   ,
     &                    PREPORT ,KREPORT ,KREPLEN,KNEXTCR,
     &                    PGLOBCMA,KGLOBCMA,KCMAARL,KGLCMAP,KNOCMAR,
     &                    LDEND                                     )  

!**** SUBROUTINE GETOCMAR - GET OUTPUT CMA REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        GET OUTPUT CMA REPORT EITHER FROM A FILE OR ARRAY

!**   INTERFACE
!     ---------

!        CALL GETOCMAR(KSLOT   ,
!                      PREPORT ,KREPORT ,KREPLEN ,
!                      PGLOBCMA,KGLOBCMA,KGLCMAP ,
!                      LDEND                      )  
!     WHERE:
!           KSLOT    = TIME SLOT INDEX
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           PGLOBCMA = GLOBAL CMA ARRAY
!           KGLOBCMA = GLOBAL CMA ARRAY
!           KGLCMAP  = CURRENT OF THE GLOBAL CMA ARRAY

!        GETOCMAR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A CMA REPORT.

!     EXTERNALS
!     ---------

!        IOREQ    - IO
!        ENDRUN   - ABORT
!        RTOI     - REAL TO INTEGER CONVERTION
!        CONRCMTI - CONVERT REAL TO INTEGER CMA
!        CONRCMTC - CONVERT REAL TO CHARACTER CMA

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXCRL   ,LOCMAMER
      USE YOMCMHDR , ONLY : NCMRLN
      USE YOMCIOD  , ONLY : CCMAIO
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NCMAIO   ,NIORQTYP ,
     &            NFILETYP

#include "implic.h"
      REAL
     & PREPORT (NMXCRL  )

     & ,PGLOBCMA(NMXGRCML)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NMXCRL   )

     & ,KGLOBCMA(NMXGICML)
!*
!-----------------------------------------------------------------------

!        1.             GET A CMA REPORT FROM A FILE
!                       ----------------------------

      IF(LOCMAMER)                                    GO TO 2

!*          1.1         CMA FILE

      IFILE   = NCMAIO(KSLOT)
      CLFILE  = CCMAIO(KSLOT)
      IORQTYP = NIORQTYP(11)
      IFILETYP= NFILETYP( 4)
      CLFILEN = 'CMA'

!*          1.2         READ


!*          1.2.1       INITIAL (IN CASE OF PB..)/COMPLETE READ

      IF(.NOT.LBUFERIO)         THEN
        ILENIN = 1
      ELSE
        ILENIN = KREPLEN
      ENDIF
      ILENOUT   = ILENIN
      ICMAUNT   = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,
     &            PREPORT(NCMRLN  ),ILENIN,ILENOUT,ICMAUNT)

!*          1.2.1.1     NORMAL IO COMPLITION

      IF(ICMAUNT.EQ.-1)          THEN
        LDEND   = .FALSE.
        KREPLEN = ILENOUT
        GO TO 122
      ENDIF

!*          1.2.1.2     END OF FILE

      IF(ICMAUNT.EQ. 0)          THEN
        LDEND    = .TRUE.
        GO TO 3
      ENDIF

!*          1.2.1.3     ABNORMAL IO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETOCMAR; IO ERROR'')')
      WRITE(NOUT,'('' ICMAUNT='',I10)') ICMAUNT
      WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
      CALL ENDRUN

!*          1.2.2       CONVERT FIRST REAL WORD INTO INTEGER

 122  CONTINUE
      CALL RTOI(PREPORT(NCMRLN  ),KREPORT(NCMRLN  ),1)

!*          1.2.3       FURTHER READ IN CASE OF PB..

      IF(.NOT.LBUFERIO)    THEN
        ILENIN  = KREPORT(NCMRLN) - 1
        ILENOUT = ILENIN
        ICMAUNT = 0
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,
     &   PREPORT(NCMRLN+1),ILENIN,ILENOUT,ICMAUNT)

!*          1.2.3.1     NORMAL IO COMPLITION

        IF(ICMAUNT.EQ.-1)          THEN
          LDEND   = .FALSE.
          KREPLEN = ILENOUT
          GO TO 3
        ENDIF

!*          1.2.3.2     END OF FILE

        IF(ICMAUNT.EQ. 0)          THEN
          LDEND    = .TRUE.
          GO TO 3
        ENDIF

!*          1.2.3.3     ABNORMAL IO

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETOCMAR; IO ERROR'')')
        WRITE(NOUT,'('' ICMAUNT='',I10)') ICMAUNT
        WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
        CALL ENDRUN

!*          1.2.4       OTHERWISE EXIT

      ELSE
        GO TO 3
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             GET A CMA REPORT FROM MEMORY
!                       ----------------------------

 2    CONTINUE

!*          2.1         CHECK IF:
!                       1. PAST TOTAL NO. OF OUTPUT CMA REPORTS
!                       2. PAST THE END OF ARRAY

      IF(KNEXTCR.GT.KNOCMAR)           THEN
        LDEND = .TRUE.
        GO TO 4
      ELSE
        LDEND = .FALSE.
      ENDIF

      IF(KGLCMAP.GE.KCMAARL)           THEN
        LDEND = .TRUE.
        GO TO 4
      ELSE
        LDEND = .FALSE.
      ENDIF

!*          2.2         COPY

!     KREPLEN = KGLOBCMA(KGLCMAP+NCMRLN)
      CALL RTOI(PGLOBCMA(KGLCMAP+NCMRLN),KREPORT(NCMRLN  ),1)
      KREPLEN = KREPORT(NCMRLN  )
      DO JCOPY = 1 , KREPLEN
        PREPORT(JCOPY) = PGLOBCMA(KGLCMAP+JCOPY)
      ENDDO

!*          2.3         UPDATE GLOBAL CMA ARRAY POSITION

      KGLCMAP = KGLCMAP + KREPLEN
!*
!-----------------------------------------------------------------------

!        3.             CONVERT REALS TO INTEGERS/CHARACTERS
!                       ------------------------------------

 3    CONTINUE

!*          3.1         CONVERSION


!*          3.1.1       REAL TO INTEGER

      CALL CONRCM2I(PREPORT,KREPORT)

!*          3.1.2       REAL TO CHARACTER

      CALL CONRCM2C(PREPORT,KREPORT)
!*
!-----------------------------------------------------------------------

!        4.             RETURN
!                       ------

 4    CONTINUE
      RETURN
      END SUBROUTINE GETOCMAR
