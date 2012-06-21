      MODULE COMSEC3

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

      INTEGER NS3001 
      INTEGER NS3002 
      INTEGER NS3003 
      INTEGER NS3004 
      INTEGER NCMPBBP 

!-----------------------------------------------------------------------

      END MODULE COMSEC3
