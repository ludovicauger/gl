      SUBROUTINE SIMLOAD(KFILE   ,CDUNIT  ,
     &                   PREPORT ,KREPORT ,
     &                   PGLOBSIM,KGLOBSIM,KGLSIMP,KNOISIMR)

!**** SUBROUTINE SIMLOAD - LOAD INPUT SIM REPORTS INTO MEMORY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        LOAD INPUT SIM REPORTS INTO MEMORY

!**   INTERFACE
!     ---------

!        CALL SIMLOAD(KFILE   ,CDUNIT  ,
!                     PREPORT ,KREPORT ,
!                     PGLOBSIM,KGLOBSIM,KGLSIMP,KNOISIMR)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           PGLOBSIM = GLOBAL SIM ARRAY
!           KGLOBSIM = GLOBAL SIM ARRAY
!           KGLSIMP  = CURRENT POINTER OF THE GLOBAL SIM ARRAY
!           KNOISIMR = SIM MESSAGE SQ. NO.

!        SIMLOAD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE READ IN/COPY OF A SIM REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMSIM   , ONLY : NMXGISML ,NMXGRSML ,NMXSRL
      USE YOMSIMF  , ONLY : NSIMHEL  ,NSIRLN   ,NSILEV   ,NSIMBEL
      USE YOMIOD   , ONLY : NOUT     ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT

!-----------------------------------------------------------------------

      REAL
     & PREPORT (NMXSRL  )

     & ,PGLOBSIM(NMXGRSML)

!-----------------------------------------------------------------------

      INTEGER
     & KREPORT (NMXSRL  )

     & ,KGLOBSIM(NMXGISML)
!*
!-----------------------------------------------------------------------

!        1.             LOAD SIM REPORTS FROM A FILE
!                       ----------------------------


!*          1.1         SEE WHICH FILE TO READ

      IFILE    = KFILE
      CLFILE   = CDUNIT  
      IGLSIMP  = KGLSIMP + 1
      ISPACE   = 0
      INOISIMR = KNOISIMR
      LLFIRST  = .TRUE.
      IREPLEN  = 0

      IORQTYP = NIORQTYP(11)
      IFILETYP= NFILETYP( 6)
      CLFILEN = 'ORDINARY'

!*          1.2         READ

 120  CONTINUE

!*          1.2.1       GET HEADER

      ILENIN  = NSIMHEL
      ILENOUT = ILENIN
      ISIMUNT = 0
      CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,
     &            PREPORT(NSIRLN  ),ILENIN,ILENOUT,ISIMUNT)

!*          1.2.1.1     NORMAL IO COMPLITION

      IF(ISIMUNT.EQ.-1)          THEN
        IREPLEN = NINT(PREPORT(NSIRLN  ))
        GO TO 122
      ENDIF

!*          1.2.1.2     END OF FILE

      IF(ISIMUNT.EQ. 0)          THEN
        GO TO 2
      ENDIF

!*          1.2.1.3     ABNORMAL IO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETISIMR; IO ERROR'')')
      WRITE(NOUT,'('' ISIMUNT='',I10)') ISIMUNT
      WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
      CALL ENDRUN

!*          1.2.2       FURTHER READ OF BODY ENTRIES

 122  CONTINUE
      INOLEV  = NINT(PREPORT(NSILEV))
      IPOINT  = NSIMHEL - NSIMBEL + 1
      DO JLEV = 1 , INOLEV
        ILENIN  = NSIMBEL
        ILENOUT = ILENIN
        ISIMUNT = 0
        IPOINT  = IPOINT + NSIMBEL
        CALL IOREQ (IORQTYP,IFILETYP,CLFILEN,IFILE,CLFILE,
     &   PREPORT(IPOINT),ILENIN,ILENOUT,ISIMUNT)

!*          1.2.2.1     NORMAL IO COMPLITION

        IF(ISIMUNT.EQ.-1)          THEN
          GO TO 1224
        ENDIF

!*          1.2.2.2     END OF FILE

        IF(ISIMUNT.EQ. 0)          THEN
          GO TO 2
        ENDIF

!*          1.2.2.3     ABNORMAL IO

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETISIMR; IO ERROR'')')
        WRITE(NOUT,'('' ISIMUNT='',I10)') ISIMUNT
        WRITE(NOUT,'('' CLFILE ='',A)')   CLFILE
        CALL ENDRUN

!*          1.2.2.4     CLOSE THE LOOP

 1224   continue
      ENDDO

!*          1.3         STORE IT IN MEMORY


!*          1.3.1       FIND OUT NEW SPACE TO BE TAKEN

      ISPACE = ISPACE + IREPLEN

!*          1.3.2       CHECK IF:
!                       1. THERE IS ENOUGH SPACE
!                       2. MAX. NO. OF SIM MESSAGES EXCEEDED

      IPOS = KGLSIMP + IREPLEN
      IF(IPOS.GT.NMXGRSML)               THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE SIMLOAD'')')
        WRITE(NOUT,'('' NOT ENOUGH SPACE TO STORE SIM REPORT'')')
        WRITE(NOUT,'('' LEN. OF SPACE PROVIDED: '',I10)') NMXGRSML
        WRITE(NOUT,'('' LEN. OF SPACE ASKED   : '',I10)') IPOS
        CALL ENDRUN
      ENDIF


!*          1.3.3       COPY

      DO JCOPY = 1 , IREPLEN
        PGLOBSIM(KGLSIMP+JCOPY) = PREPORT(JCOPY)
      ENDDO

!*          1.3.4       SET NEW POSITION WITHIN SIM GLOBAL ARRAY

      KGLSIMP   = KGLSIMP + IREPLEN

!*          1.3.5       UPDATE SIM MESSAGE SEQUENCE NO.

      KNOISIMR  = KNOISIMR + 1

!*          1.4         GO FOR NEXT REPORT

      GO TO 120
!*
!-----------------------------------------------------------------------

!        2.             INPUT SIM OBS. LOADED INTO MEMORY
!                       ---------------------------------

 2    CONTINUE
      INOSIMME = KNOISIMR - INOISIMR
      WRITE(NOUT,'('' SIM REPORTS LOADED INTO MEMORY'')')
      WRITE(NOUT,'('' MEMORY START ADDRESS:'',I10)') IGLSIMP
      WRITE(NOUT,'('' MEMORY END ADDRESS  :'',I10)') KGLSIMP
      WRITE(NOUT,'('' MEMORY SPACE TAKEN  :'',I10)') ISPACE
      WRITE(NOUT,'('' NO. OF SIM REPORTS  :'',I10)') INOSIMME
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE SIMLOAD
