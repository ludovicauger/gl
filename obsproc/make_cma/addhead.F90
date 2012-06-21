SUBROUTINE ADDHEAD(PREPORT,KREPORT,KREPLEN ,PHEADER,KHEADER,KHEADERL )

!**** SUBROUTINE ADDHEAD - ADD REPORT'S HEADER INTO REPORT'S ARRAY

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        STORE REPORT'S HEADER INTO REPORT'S ARRAY

!**   INTERFACE
!     ---------

!        CALL ADDHEAD(PREPORT,KREPORT,KREPLEN ,
!                     PHEADER,KHEADER,KHEADERL )
!     WHERE:
!           PREPORT  = REPORT'S ARRAY
!           KREPORT  = REPORT'S ARRAY
!           KREPLEN  = CURRENT REPORT'S LEN.
!           PHEADER  = REPORT'S HEADER ARRAY
!           KHEADER  = REPORT'S HEADER ARRAY
!           KHEADERL = REPORT'S HEADER LEN.

!        ADDHEAD IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        SIMPLE COPY OF REPORT'S HEADER INTO REPORT'S ARRAY.

!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCMA   , ONLY : NMXCRL


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KHEADERL
INTEGER_M :: KREPLEN

REAL_B ::PREPORT(NMXCRL) , PHEADER(KHEADERL)

!-----------------------------------------------------------------------

INTEGER_M ::KREPORT(NMXCRL) , KHEADER(KHEADERL)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JCOPY

!*
!-----------------------------------------------------------------------

!        1.             STORE REPORT'S HEADER INTO REPORT'S ARRAY
!                       -----------------------------------------


!*          1.1         ADD IT

DO JCOPY = 1 ,  KHEADERL
  PREPORT(JCOPY) = PHEADER(JCOPY)
ENDDO

DO JCOPY = 1 ,  KHEADERL
  KREPORT(JCOPY) = KHEADER(JCOPY)
ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE ADDHEAD
