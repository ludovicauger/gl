SUBROUTINE ADDCMAR(PREPORT ,KREPORT ,KREPLEN,&
                   &KSLOT   ,&
                   &PGLOBCMA,KGLOBCMA,KGLCMAL,KGLCMAP,KNOCMAM)

!**** SUBROUTINE ADDCMAR - ADD CMA REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE CMA REPORT EITHER ON A FILE OR COLLECTION ARRAY

!**   INTERFACE
!     ---------

!        CALL ADDCMAR(PREPORT ,KREPORT ,KREPLEN,
!                     KSLOT   ,
!                     PGLOBCMA,KGLOBCMA,KGLCMAL,KGLCMAP,KNOCMAM)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           KSLOT    = TIME SLOT INDEX
!           PGLOBCMA = "GLOBAL" CMA ARRAY
!           KGLOBCMA = "GLOBAL" CMA ARRAY
!           KGLCMAL  = LENGTH OF OUTPUT "GLOBAL" CMA ARRAY
!           KGLCMAP  = CURRENT POSITION OF "GLOBAL" CMA ARRAY  
!           KNOCMAM  = NO. OF OUTPUT CMA REPORTS

!        ADDCMAR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE WRITE OUT/COPY OF A CMA REPORT.

!     EXTERNALS
!     ---------

!        IOREQ    - IO
!        CONICM2R - CONVERT INTEGER CMA TO REAL
!        ENDRUN   - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXCRL   ,LOCMAMER
USE YOMCIOD  , ONLY : CCMAIO   ,CACMAO
USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NCMAIO   ,NACMAO   ,&
            &NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGLCMAL
INTEGER_M :: KGLCMAP
INTEGER_M :: KNOCMAM
INTEGER_M :: KREPLEN
INTEGER_M :: KSLOT

CHARACTER*14 CLUNIT
REAL_B ::PREPORT (NMXCRL  ),PGLOBCMA(NMXGRCML)


!-----------------------------------------------------------------------

INTEGER_M ::KREPORT (NMXCRL  ),KGLOBCMA(NMXGICML)


!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMAUNT, IFILETYP, IGLCMAP, ILENIN, ILENOUT,&
             &IORQTYP, IUNIT, JCOPY

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN

!*
!-----------------------------------------------------------------------

!        0.             CONVERT INTEGER/CHARACTER TO REAL
!                       ---------------------------------

CALL CONICM2R(PREPORT,KREPORT)
CALL CONCCM2R(PREPORT,KREPORT)
!*
!-----------------------------------------------------------------------

!        1.             STORE CMA REPORT
!                       ----------------


!*          1.1         FILE RESIDENT (WRITE IT OUT)

IF(.NOT.LOCMAMER)                  THEN
  ILENIN  = KREPLEN
  ILENOUT = ILENIN
  IF(.NOT.LBUFERIO)                  THEN
    IUNIT   = NCMAIO(KSLOT)
    CLUNIT  = CCMAIO(KSLOT)
  ELSE
    IUNIT   = NACMAO(KSLOT)
    CLUNIT  = CACMAO(KSLOT)
  ENDIF
  ICMAUNT = 0
  IORQTYP = NIORQTYP(21)
  IFILETYP= NFILETYP( 4)
  CLFILEN = 'CMA'
  CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,&
   &PREPORT,ILENIN,ILENOUT,ICMAUNT)
  IF(ICMAUNT /= -1)           THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDCMAR; IO ERROR'')')
    WRITE(NOUT,'('' UNIT STATUS='',I10)') ICMAUNT
    WRITE(NOUT,'('' UNIT NAME  ='',A)')   CLUNIT
    WRITE(NOUT,'('' UNIT NO.   ='',I10)') IUNIT
    CALL ABOR1('SUBROUTINE ADDCMAR')
  ENDIF

!*          1.2         MEMORY RESIDENT (COPY IT)

ELSE

!*          1.2.1       PRESET

  IGLCMAP = KGLCMAP + KREPLEN

!*          1.2.2       CHECK IF ENOUGH SPACE

  IF(IGLCMAP > NMXGRCML)               THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDCMAR'')')
    WRITE(NOUT,'('' NOT ENOUGH SPACE TO STORE CMA REPORT'')')
    WRITE(NOUT,'('' LEN. OF SPACE PROVIDED: '',I10)') NMXGRCML
    WRITE(NOUT,'('' LEN. OF SPACE ASKED   : '',I10)') IGLCMAP
    CALL ABOR1('SUBROUTINE ADDCMAR')
  ENDIF

!*          1.2.3       COPY

  DO JCOPY = 1 , KREPLEN
    PGLOBCMA(KGLCMAP+JCOPY) = PREPORT(JCOPY)
  ENDDO

!*          1.2.4       UPDATE NO. OF OUTPUT CMA REPORTS

  KNOCMAM = KNOCMAM + 1

!*          1.2.5       UPDATE POSITION OF OUTPUT "GLOBAL" CMA ARRAY

  KGLCMAP = IGLCMAP

!*          1.2.6       UPDATE TOTAL LENGTH OF OUTPUT "GLOBAL" CMA ARRAY

  KGLCMAL   = KGLCMAL + KREPLEN
ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE ADDCMAR
