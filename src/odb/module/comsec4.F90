MODULE COMSEC4


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!*     COMSEC4 - BUFR SECTION 4

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NS4001           I   LEN. OF SECTION 4 IN BYTES
!      NS4002           I   RESERVED

INTEGER(KIND=JPIM) :: NS4001
INTEGER(KIND=JPIM) :: NS4002

!-----------------------------------------------------------------------

END MODULE COMSEC4
