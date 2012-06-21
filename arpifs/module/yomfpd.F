      MODULE YOMFPD

      USE PARFPOS

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Horizontal dimensions and accuracy of the horizontal (sub)domain(s)

!========== FOR ALL KINDS OF OUTPUT (SUB)DOMAINS =========

! NLAT : number of latitudes, poles are not included if Gaussian grid
!        (DM-global).
! NLON : number of longitudes (DM-global).
! RLATN : northern limit (DM-global)   !
! RLATS : southern limit (DM-global)   !  IN DEGREES !!!!!
! RLONW : western limit  (DM-global)   !
! RLONE : eastern limit  (DM-global)   !
! NFPSIZEG : number of points in each subdomain (DM-global).
! NFPSIZEL : DM-local version for NFPSIZEG (DM-local).
! NFPGP : maximum number of output points (DM-global).
! NFPD1 : first dimension of the array to be written on output file (DM-global)

!========== FOR ALADIN SUBDOMAIN AS OUTPUT ONLY =============

! NFPLUN: actual first row of longitude (DM-global).
! NFPLUX: actual last row of longitude (DM-global).
! NFPGUN: actual first row of latitude (DM-global).
! NFPGUX: actual last row of latitude (DM-global).
! NFPZONL: Half the size of area I in x (DM-global).
! NFPZONG: Half the size of area I in y (DM-global).


      INTEGER NLAT(JPOSDOM) 
      INTEGER NLON(JPOSDOM) 
      REAL RLATN(JPOSDOM) 
      REAL RLATS(JPOSDOM) 
      REAL RLONW(JPOSDOM) 
      REAL RLONE(JPOSDOM) 
      INTEGER NFPSIZEG(JPOSDOM) 
      INTEGER NFPSIZEL(JPOSDOM) 

      INTEGER NFPLUN 
      INTEGER NFPLUX 
      INTEGER NFPGUN 
      INTEGER NFPGUX 
      INTEGER NFPGP 
      INTEGER NFPZONL 
      INTEGER NFPZONG 
      INTEGER NFPD1 
!     ------------------------------------------------------------------
      END MODULE YOMFPD
