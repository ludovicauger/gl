      SUBROUTINE ADDBUFRR(PREPORT ,KREPORT ,KREPLEN,
     &                    KSLOT   ,KUNIT   ,CDUNIT ,
     &                    PGLOBBUF,KGLOBBUF,KGLBUFP,
     &                    KBUFMEL ,KBUFARL ,KNOBUFM )

!**** SUBROUTINE ADDBUFRR - ADD BUFR REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE BUFR REPORT EITHER ON A FILE OR COLLECTION ARRAY

!**   INTERFACE
!     ---------

!        CALL ADDBUFRR(PREPORT ,KREPORT ,KREPLEN,
!                      KSLOT   ,KUNIT   ,CDUNIT ,
!                      PGLOBBUF,KGLOBBUF,KGLBUFP,
!                      KBUFMEL ,KBUFARL ,KNOBUFM )
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           KSLOT    = 1HR TIME SLOT INDEX
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME
!           PGLOBBUF = GLOBAL BUFR ARRAY
!           KGLOBBUF = GLOBAL BUFR ARRAY
!           KGLBUFP  = CURRENT OF THE GLOBAL BUFR ARRAY
!           KBUFMEL  = OUTPUT BUFR REPORT LENGTHS
!           KBUFARL  = OUTPUT BUFR ARRAY LENGTH
!           KNOBUFM  = NO. OF OUTPUT BUFR REPORTS

!        ADDBUFRR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE WRITE OUT/COPY OF A BUFR REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO
!        ENDRUN - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI   ,
     &            LOBUFMER
!     USE YOMCIOD  , ONLY : CLUNIT
      USE YOMIOD   , ONLY : NOUT     ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDUNIT

!-----------------------------------------------------------------------

      REAL
     & PREPORT (NPBFLI  )

     & ,PGLOBBUF(NMXGRBUL)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT(NPBFLI   )

     & ,KGLOBBUF(NMXGIBUL)

     & ,KBUFMEL (NMXBR   ) 
!*
!-----------------------------------------------------------------------

!        1.             STORE BUFR REPORT
!                       -----------------


!*          1.1         FILE RESIDENT (WRITE IT OUT)

      IF(.NOT.LOBUFMER)                  THEN
        ILENIN   = KREPLEN
        ILENOUT  = ILENIN
        IUNIT    = KUNIT
        CLUNIT   = CDUNIT
        IUNITS   = 0
        IORQTYP  = NIORQTYP(21)
        CLFILEN  = 'BUFR'
        IFILETYP = NFILETYP( 3)
        CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &   KREPORT,ILENIN,ILENOUT,IUNITS)
!    1              PREPORT,ILENIN,ILENOUT,IUNITS)
        IF(IUNITS.NE.-1)      THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDBUFRR; IO ERROR'')')
          WRITE(NOUT,'('' UNIT STATUS= '',I10)') IUNITS
          WRITE(NOUT,'('' UNIT NAME  = '',A)')   CLUNIT
          WRITE(NOUT,'('' UNIT NO.   = '',I10)') IUNIT
          CALL ENDRUN
        ENDIF

!*          1.2         MEMORY RESIDENT (COPY IT)

      ELSE

!*          1.2.1       PRESET

        INOBUFM = KNOBUFM + 1
        IGLBUFP = KGLBUFP + KREPLEN

!*          1.2.2       CHECK IF:
!                       1. ENOUGH SPACE
!                       2. TOTOAL NO. OF BUFR MESSAGES NOT EXCEEDED

        IF(IGLBUFP.GT.NMXGIBUL)               THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDBUFRR'')')
          WRITE(NOUT,'('' NOT ENOUGH SPACE TO STORE BUFR REPORT'')')  
          WRITE(NOUT,'('' LEN. OF SPACE PROVIDED: '',I10)') NMXGIBUL 
          WRITE(NOUT,'('' LEN. OF SPACE ASKED   : '',I10)') IGLBUFP
          CALL ENDRUN
        ENDIF

        IF(INOBUFM.GT.NMXBR   )               THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDBUFRR'')')
          WRITE(NOUT,'('' TOO MANY BUFR OUTPUT MESSAGES'')')  
          WRITE(NOUT,'('' EXPECTED NO. MESSAGES: '',I10)') NMXBR
          CALL ENDRUN
        ENDIF

!*          1.2.3       COPY

        DO JCOPY = 1 , KREPLEN
!        PGLOBBUF(KGLBUFP+JCOPY) = PREPORT(JCOPY)
          KGLOBBUF(KGLBUFP+JCOPY) = KREPORT(JCOPY)
        ENDDO

!*          1.2.4       UPDATE OUTPUT BUFR ARRAY POSITION

        KGLBUFP = IGLBUFP

!*          1.2.5       UPDATE BUFR LENGTHS TABLE

        KBUFMEL(INOBUFM) = KREPLEN

!*          1.2.6       UPDATE NO. OF OUTPUT BUFR REPORTS

        KNOBUFM  = INOBUFM

!*          1.2.7       UPDATE LENGTH OF OUTPUT BUFR ARRAY

        KBUFARL  = KBUFARL + KREPLEN
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE ADDBUFRR
