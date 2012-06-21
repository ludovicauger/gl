      SUBROUTINE BODYST(KNOBDYE,KREPLEN,KBODYEL)

!**** SUBROUTINE BODYST - UPDATE REPORTS BODY STATISTICS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        ACCOUNT FOR A NEW REPORTS BODY ENTRY

!**   INTERFACE
!     ---------

!        CALL BODYST(KNOBDYE,KREPLEN,KBODYEL)
!     WHERE:
!            KNOBDYE - NO. OF BODY ENTRIES COUNTER
!            KREPLEN - TOTAL LENGTH OF A REPORT
!            KBODYEL - BODY ENTRY LENGTH

!        BODYST IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        NO. OF BODY ENTRIES IS UPDATED AS WELL AS TOTAL LENGTH OF A 
!     REPORT.


!     EXTERNALS
!     ---------

!        NONE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------



#include "implic.h"


!           1.          ACCOUNT FOR A NEW BODY ENTRY

      KNOBDYE=KNOBDYE+1
      KREPLEN=KREPLEN+KBODYEL
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE BODYST
