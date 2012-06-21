MODULE COMSEC0


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!*     COMSEC0 - BUFR SECTION 0

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NS0001           I   LEN. OF SEC. 0 IN BYTES
!      NS0002           I   TOTAL LEN. OF BUFR MESSAGE
!      NS0003           I   BUFR EDITION NO.


INTEGER(KIND=JPIM) :: NS0001
INTEGER(KIND=JPIM) :: NS0002
INTEGER(KIND=JPIM) :: NS0003

!-----------------------------------------------------------------------

END MODULE COMSEC0
