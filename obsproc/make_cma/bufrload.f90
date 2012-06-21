      SUBROUTINE BUFRLOAD(KFILE   ,CDUNIT  ,
     &                    PREPORT ,KREPORT ,
     &                    PGLOBBUF,KGLOBBUF,KGLBUFP ,
     &                    KIBUFMEL,KNOIBUFM,KSTAMESN,KENDMESN)

!**** SUBROUTINE BUFRLOAD - LOAD INPUT BUFR REPORTS INTO MEMORY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        LOAD INPUT BUFR REPORTS INTO MEMORY

!**   INTERFACE
!     ---------

!        CALL BUFRLOAD(KFILE   ,CDUNIT  ,
!                      PREPORT ,KREPORT ,
!                      PGLOBBUF,KGLOBBUF,KGLBUFP,
!                      KIBUFMEL,KNOIBUFM         )
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           PGLOBBUF = GLOBAL BUFR ARRAY
!           KGLOBBUF = GLOBAL BUFR ARRAY
!           KGLBUFP  = CURRENT OF THE GLOBAL BUFR ARRAY
!           KIBUFMEL = LENGTHS OF INDIVIDUAL BUFR MESSAGES
!           KNOIBUFM = BUFR MESSAGE SQ. NO.

!        BUFRLOAD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A BUFR REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI
      USE YOMIOD   , ONLY : NOUT     ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT

!-----------------------------------------------------------------------

      REAL
     & PREPORT (NPBFLI  )

     & ,PGLOBBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT (NPBFLI  )

     & ,KGLOBBUF(NMXGIBUL)

     & ,KIBUFMEL(NMXBR   )
!*
!-----------------------------------------------------------------------

!        1.             LOAD BUFR REPORTS FROM A FILE
!                       -----------------------------


!*          1.1         SEE WHICH FILE TO READ

      IFILE    = KFILE
      CLFILE   = CDUNIT  
      IGLBUFP  = KGLBUFP + 1
      ISPACE   = 0
      INOIBUFM = KNOIBUFM
      LLFIRST  = .TRUE.

!*          1.2         READ

 120  CONTINUE
      ILENIN   = NPBFLI
      IREPLEN  = ILENIN
      ILENOUT  = ILENIN
      IORQTYP  = NIORQTYP(11)
      CLNAME   = 'BUFR'
      IFILETYP = NFILETYP( 3)
      IBUFUNT    = 0
      CALL IOREQ (IORQTYP,IFILETYP,CLNAME,IFILE,CLFILE,
     &            KREPORT,ILENIN,ILENOUT,IBUFUNT)
!    1            PREPORT,ILENIN,ILENOUT,IBUFUNT)

!*          1.2.1       NORMAL IO COMPLETION

      IF(IBUFUNT.EQ.-1)          THEN
        IREPLEN = ILENOUT
        GO TO 130
      ENDIF

!*          1.2.2       END OF FILE

      IF(IBUFUNT.EQ. 0)          THEN
        GO TO 2
      ENDIF

!*          1.2.3       ABNORMAL IO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUFRLOAD; IO ERROR'')')
      WRITE(NOUT,'('' UNIT STATUS='',I10)') IBUFUNT
      WRITE(NOUT,'('' UNIT NO.   ='',I10)') IFILE
      WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLFILE
      CALL ENDRUN

!*          1.3         STORE IT IN MEMORY

 130  CONTINUE

!*          1.3.1       FIND OUT NEW SPACE TO BE TAKEN

      ISPACE = ISPACE + IREPLEN

!*          1.3.2       CHECK IF:
!                       1. THERE IS ENOUGH SPACE
!                       2. MAX. NO. OF BUFR MESSAGES EXCEEDED

      IPOS = KGLBUFP + IREPLEN
      IF(IPOS.GT.NMXGIBUL)               THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUFRLOAD'')')
        WRITE(NOUT,'('' NOT ENOUGH SPACE TO STORE BUFR REPORT'')')
        WRITE(NOUT,'('' LEN. OF SPACE PROVIDED: '',I10)') NMXGIBUL
        WRITE(NOUT,'('' LEN. OF SPACE ASKED   : '',I10)') IPOS
        CALL ENDRUN
      ENDIF

      INOM = KNOIBUFM + 1
      IF(INOM.GT.NMXBR   )               THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE BUFRLOAD'')')
        WRITE(NOUT,'('' MORE BUFR MESSAGES THAN EXPECTED'')')
        WRITE(NOUT,'('' NO. OF BUFR MESSAGES EXPECTED: '',I10)') NMXBR
        CALL ENDRUN
      ENDIF

!*          1.3.3       COPY

      DO JCOPY = 1 , IREPLEN
!     PGLOBBUF(KGLBUFP+JCOPY) = PREPORT(JCOPY)
        KGLOBBUF(KGLBUFP+JCOPY) = KREPORT(JCOPY)
      ENDDO

!*          1.3.4       SET NEW POSITION WITHIN BUFR GLOBAL ARRAY

      KGLBUFP   = KGLBUFP + IREPLEN

!*          1.3.5       UPDATE BUFR MESSAGE SEQUENCE NO.

      KNOIBUFM  = KNOIBUFM + 1

!*          1.3.6       SAVE THE LENGTH OF THE REPORT

      KIBUFMEL(KNOIBUFM) = IREPLEN

!*          1.3.7       UPDATE END MESSAGE NO. AND IF FIRST MESSAGE
!                       UPDATE MESSAGE START NO.

      IF(LLFIRST)              THEN
        KSTAMESN = KSTAMESN + 1
        LLFIRST  = .FALSE.
      ENDIF
      KENDMESN = KENDMESN + 1

!*          1.4         GO FOR NEXT REPORT

      GO TO 120
!*
!-----------------------------------------------------------------------

!        2.             INPUT BUFR OBS. LOADED INTO MEMORY
!                       ----------------------------------

 2    CONTINUE
      INOBUFME = KNOIBUFM - INOIBUFM
      WRITE(NOUT,'('' BUFR MESSAGES LOADED INTO MEMORY'')')
      WRITE(NOUT,'('' MEMORY START ADDRESS:'',I10)') IGLBUFP
      WRITE(NOUT,'('' MEMORY END ADDRESS  :'',I10)') KGLBUFP
      WRITE(NOUT,'('' MEMORY SPACE TAKEN  :'',I10)') ISPACE
      WRITE(NOUT,'('' NO. OF BUFR MESSAGES:'',I10)') INOBUFME
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE BUFRLOAD
