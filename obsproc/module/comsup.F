      MODULE COMSUP

      IMPLICIT NONE

!*     COMSUP - BUFR SUPPLEMENTARY ARRAY

!          D. VASILJEVIC   ECMWF    27/9/93


!      NAME            TYPE             MEANING
!      ----            ----             -------
!      NSUP  (JPSUP )   I   SUPPLEMENTARY ARRAY
!      NSP001           I   DIMENSION OF SECTION 1
!      NSP002           I   DIMENSION OF SECTION 2
!      NSP003           I   DIMENSION OF SECTION 3
!      NSP004           I   DIMENSION OF SECTION 4
!      NSP005           I   REAL NO. OF EXPANDED ELEMENTS
!      NSP006           I   NO. SUBSETS
!      NSP007           I   REAL NO. OF ELEMENTS IN CVALS ARRAY
!      NSP008           I   TOTAL BUFR MESSAGE LEN. IN BYTES
!      NSP009           I   DIMENSION OF SECTION 0

      INTEGER NSP001 
      INTEGER NSP002 
      INTEGER NSP003 
      INTEGER NSP004 
      INTEGER NSP005 
      INTEGER NSP006 
      INTEGER NSP007 
      INTEGER NSP008 
      INTEGER NSP009 

!-----------------------------------------------------------------------

      END MODULE COMSUP
