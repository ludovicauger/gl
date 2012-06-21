      MODULE YOMRINC

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

! NTLMAX  : TRUNCATION OF THE VARIATIONAL JOB
! NTLEFRE : (NTLMAX+1)*(NTLMAX+1)
! NTLPEC2G: (NTLMAX+1)*(NTLMAX+2)
! NTLPLEN : LENGTH OF THE PHYSICAL ARRAYS.
! LNEGHYP : .T. WE constrain Q to be between 0. and 1.1 Qsat
! QNLMINQ : minimum Q returned by QNEGLIM (and TOVCLR)
! QNLCURV : controls curvature of QNEGLIM transfer function for small Q
! LIORINC : .T. => increment saved in file

! SPA3I   : array to hold increment in the case LIORINC=.F.
! SPA2I   : array to hold increment in the case LIORINC=.F.

!     ------------------------------------------------------------------

      INTEGER NTLMAX 
      INTEGER NTLEFRE 
      INTEGER NTLPEC2G
      INTEGER NTLPLEN 

      REAL,ALLOCATABLE:: SPA3I(:,:,:) 
      REAL,ALLOCATABLE:: SPA2I(:,:) 

      LOGICAL LNEGHYP 
      LOGICAL LIORINC 
      REAL QNLMINQ 
      REAL QNLCURV 


      END MODULE YOMRINC
