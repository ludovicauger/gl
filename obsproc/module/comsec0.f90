MODULE COMSEC0


#include "tsmbkind.h"

IMPLICIT NONE


!*     COMSEC0 - BUFR SECTION 0

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NS0001           I   LEN. OF SEC. 0 IN BYTES
!      NS0002           I   TOTAL LEN. OF BUFR MESSAGE
!      NS0003           I   BUFR EDITION NO.


INTEGER_M :: NS0001
INTEGER_M :: NS0002
INTEGER_M :: NS0003

!-----------------------------------------------------------------------

END MODULE COMSEC0
