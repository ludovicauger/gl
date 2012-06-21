SUBROUTINE ADDOCMAR(PREPORT,KREPORT,KSLOT,&
                    &PGLOCMA,KGLOCMA,KGLCMAL,KGLCMAP,KNOCMAM)

!**** SUBROUTINE ADDOCMAR - ADD OLD CMA REPORT

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE OLD CMA REPORT ON A FILE

!**   INTERFACE
!     ---------

!        CALL ADDOCMAR(PREPORT,KREPORT,PGLOCMA,KGLOCMA,KSLOT)
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KSLOT    = TIME SLOT INDEX
!           PGLOCMA  = "GLOBAL" CMA ARRAY
!           KGLOCMA  = "GLOBAL" CMA ARRAY
!           KGLCMAL  = LENGTH OF OUTPUT "GLOBAL" CMA ARRAY
!           KGLCMAP  = CURRENT POSITION OF "GLOBAL" CMA ARRAY
!           KNOCMAM  = NO. OF OUTPUT CMA REPORTS

!        ADDOCMAR IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE COPY OF A OLD CMA REPORT.

!     EXTERNALS
!     ---------

!        IOREQ  - IO
!        ENDRUN - ABORT

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMOCMA  , ONLY : LOOCMMER ,NMXGLOCL ,NMXOCMRL
USE YOMOCMAF , ONLY : NOCMRLN
USE YOMIOD   , ONLY : NOUT


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KGLCMAL
INTEGER_M :: KGLCMAP
INTEGER_M :: KNOCMAM
INTEGER_M :: KSLOT

REAL_B ::PGLOCMA (NMXGLOCL)  ,  PREPORT (NMXOCMRL)

!-----------------------------------------------------------------------

INTEGER_M ::KGLOCMA (NMXGLOCL)  ,  KREPORT (NMXOCMRL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLCMAP, IREPLEN, JCOPY

!*
!-----------------------------------------------------------------------

!        1.             STORE OLD CMA REPORT
!                       --------------------


!*          1.1         FILE RESIDENT (WRITE IT OUT); NOT IMPLEMENTED

IF(.NOT.LOOCMMER)                  THEN
  WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDOCMAR;'',&
   &'' FILE RESIDENT OLD CMA NOT IMPLEMENTED'')')
  CALL ABOR1('SUBROUTINE ADDOCMAR')

!*          1.2         MEMORY RESIDENT (COPY IT)

ELSE

!*          1.2.1       PRESET

  IREPLEN = KREPORT(NOCMRLN)
  IGLCMAP = KGLCMAP + IREPLEN

!*          1.2.2       CHECK IF ENOUGH SPACE

  IF(IGLCMAP > NMXGLOCL)               THEN
    WRITE(NOUT,'(''0ERROR IN SUBROUTINE ADDOCMAR'')')
    WRITE(NOUT,'('' NOT ENOUGH SPACE TO STORE CMA REPORT'')')
    WRITE(NOUT,'('' LEN. OF SPACE PROVIDED: '',I10)') NMXGLOCL
    WRITE(NOUT,'('' LEN. OF SPACE ASKED   : '',I10)') IGLCMAP
    CALL ABOR1('SUBROUTINE ADDOCMAR')
  ENDIF

!*          1.2.3       COPY

  DO JCOPY = 1 , IREPLEN
    PGLOCMA(KGLCMAP+JCOPY) = PREPORT(JCOPY)
  ENDDO

!*          1.2.4       UPDATE NO. OF OUTPUT CMA REPORTS

  KNOCMAM = KNOCMAM + 1

!*          1.2.5       UPDATE POSITION OF OUTPUT "GLOBAL" CMA ARRAY

  KGLCMAP = IGLCMAP

!*          1.2.6       UPDATE TOTAL LENGTH OF OUTPUT "GLOBAL" CMA ARRAY

  KGLCMAL   = KGLCMAL + IREPLEN
ENDIF
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE ADDOCMAR
