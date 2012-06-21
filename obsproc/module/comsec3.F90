MODULE COMSEC3


USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE


!*     COMSEC3 - BUFR SECTION 3

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NS3001           I   LEN. OF SECTION 3 IN BYTES
!      NS3002           I   RESERVED
!      NS3003           I   NO. OF SUBSETS
!      NS3004           I   FLAG (DATA TYPE, COMPRESSION)
!      NCMPBBP          I   COMPRESSION FLAG BIT POSITION

INTEGER(KIND=JPIM) :: NS3001
INTEGER(KIND=JPIM) :: NS3002
INTEGER(KIND=JPIM) :: NS3003
INTEGER(KIND=JPIM) :: NS3004
INTEGER(KIND=JPIM) :: NCMPBBP

!-----------------------------------------------------------------------

END MODULE COMSEC3
