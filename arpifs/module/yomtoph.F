      MODULE YOMTOPH

      IMPLICIT NONE
      SAVE

!*
!     ------------------------------------------------------------------
!     Top limits of parametrization call
!     we have one by parameterization,
!              ETXXXX : Top pressure
!              NTXXXX : Corresponding level in standard atmosphere

!       ETQSAT,ETDIFU,ETCOEF,ETDRAG,ETCVIM,ETPLUI,ETRADI,ETNEBU
!       ETOZON,ETDRME,ETCOEFE
!       NTQSAT,NTDIFU,NTCOEF,NTDRAG,NTCVIM,NTPLUI,NTRADI,NTNEBU
!       NTOZON,NTDRME,NTCOEFE

!     Constants for Mesospheric drag parameterization

!       XDRMUK  : Mesospheric drag coefficient for U and V
!       XDRMUP  : Bottom pressure for U and V
!       XDRMTK  : Mesospheric drag coefficient for T
!       XDRMTP  : Bottom pressure for T

!       RMESOU(NFLEV)  : Vertical mesospheric drag profil for U and V
!       RMESOT(NFLEV)  : Vertical mesospheric drag profil for T


      REAL,ALLOCATABLE:: RMESOU(:) 
      REAL,ALLOCATABLE:: RMESOT(:) 

      INTEGER NTQSAT 
      INTEGER NTDIFU 
      INTEGER NTCOEF 
      INTEGER NTDRAG 
      INTEGER NTCVIM 
      INTEGER NTPLUI 
      INTEGER NTRADI 
      INTEGER NTNEBU 
      INTEGER NTOZON 
      INTEGER NTDRME 
      INTEGER NTCOEFE
      REAL ETQSAT 
      REAL ETDIFU 
      REAL ETCOEF 
      REAL ETDRAG 
      REAL ETCVIM 
      REAL ETPLUI 
      REAL ETRADI 
      REAL ETNEBU 
      REAL ETOZON 
      REAL ETDRME 
      REAL ETCOEFE
      REAL XDRMUK 
      REAL XDRMUP 
      REAL XDRMTK 
      REAL XDRMTP 




!     ------------------------------------------------------------------
      END MODULE YOMTOPH
