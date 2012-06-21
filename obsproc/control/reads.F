      SUBROUTINE READS(KUNIT,PA,KLEN)

!**** SUBROUTINE READS - READ RECORD FROM SEQUENTIAL FILE

!        JAN HASELER     ECMWF     24/2/92

!     PURPOSE
!     -------

!        READ A RECORD FROM A SEQUENTIAL FILE

!**   INTERFACE
!     ---------

!        CALL READS(KUNIT,PA,KLEN)

!     WHERE KUNIT         = I/O DEVICE NUMBER
!           PA            = ADDRESS OF READ
!           KLEN          = RECORD LENGTH

!     METHOD
!     ------

!        AN ASYNCHRONOUS READ IS ISSUED FOR THE NEXT RECORD OF UNIT
!     KUNIT.

!-----------------------------------------------------------------------


      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PA(KLEN)

!-----------------------------------------------------------------------

!*       1.       READ A RECORD
!                 -------------

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE READS'')')  
      WRITE(NOUT,'('' BUFFER IN/OUT OPTION IS TAKEN AWAY'')')  
      CALL ENDRUN

!*          1.1   READ IT
#ifdef CRAY
      BUFFER IN(KUNIT,1) (PA(1),PA(KLEN))
#endif

      RETURN
      END SUBROUTINE READS
