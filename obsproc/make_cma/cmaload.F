      SUBROUTINE CMALOAD(KFILE   ,CDUNIT  ,
     &                   PREPORT ,KREPORT ,
     &                   PGLOBCMA,KGLOBCMA,KGLCMAP,KNOICMAR)

!**** SUBROUTINE CMALOAD - LOAD INPUT CMA REPORTS INTO MEMORY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        LOAD INPUT CMA REPORTS INTO MEMORY

!**   INTERFACE
!     ---------

!        CALL CMALOAD(KFILE   ,CDUNIT  ,
!                     PREPORT ,KREPORT ,
!                     PGLOBCMA,KGLOBCMA,KGLCMAP,KNOICMAR)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           PGLOBCMA = GLOBAL CMA ARRAY
!           KGLOBCMA = GLOBAL CMA ARRAY
!           KGLCMAP  = CURRENT POINTER OF THE GLOBAL CMA ARRAY
!           KNOICMAR = CMA MESSAGE SQ. NO.

!        CMALOAD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A CMA REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO
!        RTOI   - REAL TO INTEGER CONVERSION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXCRL
      USE YOMCMHDR , ONLY : NCMRLN
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT

!-----------------------------------------------------------------------

      REAL
     & PREPORT (NMXCRL  )

     & ,PGLOBCMA(NMXGRCML)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXCRL  )

     & ,KGLOBCMA(NMXGICML)
!*
!-----------------------------------------------------------------------

!        1.             LOAD CMA REPORTS FROM A FILE
!                       ----------------------------


!*          1.1         SEE WHICH FILE TO READ

      IFILE    = KFILE
      CLFILE   = CDUNIT  
      IGLCMAP  = KGLCMAP + 1
      ISPACE   = 0
      INOICMAR = KNOICMAR
      LLFIRST  = .TRUE.

!*          1.2         READ

 120  CONTINUE

!*          1.2.1       INITIAL (IN CASE OF PB..)/COMPLETE READ

      IF(.NOT.LBUFERIO)         THEN
        ILENIN = 1
      ELSE
        ILENIN = NMXCRL
      ENDIF
      ILENOUT   = ILENIN
      IORQTYP   = NIORQTYP(11)
      CLNAME    = 'CMA'
      IFILETYP  = NFILETYP( 4)
      ICMAUNT   = 0
      CALL IOREQ(IORQTYP,IFILETYP,CLNAME,IFILE,CLFILE,
     &           PREPORT(NCMRLN  ),ILENIN,ILENOUT,ICMAUNT)

!*          1.2.1.1     NORMAL IO COMPLITION

      IF(ICMAUNT.EQ.-1)          THEN
        GO TO 122
      ENDIF

!*          1.2.1.2     END OF FILE

      IF(ICMAUNT.EQ. 0)          THEN
        GO TO 2
      ENDIF

!*          1.2.1.3     ABNORMAL IO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMALOAD; IO ERROR'')')
      WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMAUNT
      WRITE(NOUT,'('' UNIT NO.   ='',I10)') IFILE
      WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLFILE
      CALL ENDRUN

!*          1.2.2       CONVERT REAL INTO INTEGER

 122  CONTINUE
      CALL RTOI(PREPORT(NCMRLN  ),KREPORT(NCMRLN  ),1)
      IREPLEN = KREPORT(NCMRLN  )

!*          1.2.3       FURTHER READ IN CASE OF PB..

      IF(.NOT.LBUFERIO)    THEN
        ILENIN  = KREPORT(NCMRLN) - 1
        ILENOUT = ILENIN
        ICMAUNT = 0
        CALL IOREQ (IORQTYP,IFILETYP,CLNAME,IFILE,CLFILE,
     &   PREPORT(NCMRLN+1),ILENIN,ILENOUT,ICMAUNT)

!*          1.2.3.1     NORMAL IO COMPLITION

        IF(ICMAUNT.EQ.-1)          THEN
          LDEND   = .FALSE.
          GO TO 130
        ENDIF

!*          1.2.3.2     END OF FILE

        IF(ICMAUNT.EQ. 0)          THEN
          LDEND    = .TRUE.
          GO TO 2
        ENDIF

!*          1.2.3.3     ABNORMAL IO

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMALOAD; IO ERROR'')')
        WRITE(NOUT,'('' ICMAUNT='',I10)') ICMAUNT
        WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
        CALL ENDRUN
      ENDIF

!*          1.3         STORE IT IN MEMORY

 130  CONTINUE

!*          1.3.1       FIND OUT NEW SPACE TO BE TAKEN

      ISPACE = ISPACE + IREPLEN

!*          1.3.2       CHECK IF:
!                       1. THERE IS ENOUGH SPACE
!                       2. MAX. NO. OF CMA MESSAGES EXCEEDED

      IPOS = KGLCMAP + IREPLEN
      IF(IPOS.GT.NMXGRCML)               THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE CMALOAD'')')
        WRITE(NOUT,'('' NOT ENOUGH SPACE TO STORE CMA REPORT'')')
        WRITE(NOUT,'('' LEN. OF SPACE PROVIDED: '',I10)') NMXGRCML
        WRITE(NOUT,'('' LEN. OF SPACE ASKED   : '',I10)') IPOS
        CALL ENDRUN
      ENDIF


!*          1.3.3       COPY

      DO JCOPY = 1 , IREPLEN
        PGLOBCMA(KGLCMAP+JCOPY) = PREPORT(JCOPY)
      ENDDO

!*          1.3.4       SET NEW POSITION WITHIN CMA GLOBAL ARRAY

      KGLCMAP   = KGLCMAP + IREPLEN

!*          1.3.5       UPDATE CMA MESSAGE SEQUENCE NO.

      KNOICMAR  = KNOICMAR + 1

!*          1.4         GO FOR NEXT REPORT

      GO TO 120
!*
!-----------------------------------------------------------------------

!        2.             INPUT CMA OBS. LOADED INTO MEMORY
!                       ---------------------------------

 2    CONTINUE
      INOCMAME = KNOICMAR - INOICMAR
      WRITE(NOUT,'('' CMA REPORTS LOADED INTO MEMORY'')')
      WRITE(NOUT,'('' MEMORY START ADDRESS:'',I10)') IGLCMAP
      WRITE(NOUT,'('' MEMORY END ADDRESS  :'',I10)') KGLCMAP
      WRITE(NOUT,'('' MEMORY SPACE TAKEN  :'',I10)') ISPACE
      WRITE(NOUT,'('' NO. OF CMA REPORTS  :'',I10)') INOCMAME
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CMALOAD
