      MODULE YOMPM3A

      IMPLICIT NONE
      SAVE

!     ----------------------------------------------------------------
      INTEGER, PARAMETER :: JPPOINT=10 

      INTEGER NLON(JPPOINT) 
      INTEGER NGL(JPPOINT) 
      INTEGER NTINC 
      INTEGER NPMSTART 
      INTEGER NKVERT 
      REAL QPRES(JPPOINT) 
      CHARACTER*8 CCEXP 
      CHARACTER*16 CCFILE(30) 
      LOGICAL LTESK3D 
      LOGICAL LOPE 
      LOGICAL LCORR 
      LOGICAL LVERT 
      LOGICAL LASS 
      LOGICAL LRTRJ 
      LOGICAL LWTRJ 
      LOGICAL LP0 
!     ----------------------------------------------------------------
      INTEGER NPOINT 
      INTEGER NINC 
      INTEGER NECH 
      INTEGER NCORR 
      INTEGER NFIC 
      INTEGER MPARAM 
      INTEGER MSMAX 
      INTEGER MLON 
      INTEGER MGL 
      INTEGER MSEFRE 
      LOGICAL LOPP 
!     -----------------------------------------------------------------
      END MODULE YOMPM3A
