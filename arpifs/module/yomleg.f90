      MODULE YOMLEG

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------
!*    Description of Legendre polynomials

! LRELEG: .TRUE., Legendre Polynomials read on file
! LWRLEG: .TRUE., Legendre Polynomials written on file

! RPNM(NLEI3,NSPOLEG)  : Legendre polynomials
!        Are kept the polynomials from m=0 to NSMAX
!     and for a given m from n=NTMAX+1 to m

! RW(NDGL)           : weights of the gaussian quadrature
! RMU(NDGSA:NDGEN)   : mu              sin(theta)
! R1MU2(NDGSA:NDGEN) : 1.-MU*MU        cos(theta)**2
! R1MUI(NDGSA:NDGEN) : 1./R1MU2      1/cos(theta)**2
! R1MUA(NDGSA:NDGEN) : 1./R1MU2/RA   1/(a*cos(theta)**2)
! RSQM2(NDGSA:NDGEN) : SQRT(R1MU2)     cos(theta)
! R1QM2(NDGSA:NDGEN) : 1./SQRT(R1MU2) 1/cos(theta)
! RACTHE(NDGSA:NDGEN): 1./SQRT(R1MU2) 1/(a*cos(theta))
! RLATIG(NDGSA:NDGEN): arcsin(mu)      theta  GLOBAL VIEW
! RLATI(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : arcsin(mu)      theta
! RIPI0(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : bi-cubic interpolation coefficients
! RIPI1(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : bi-cubic interpolation coefficients
! RIPI2(NDGSAL-NSLWIDE:NDGENL+NSLWIDE) : bi-cubic interpolation coefficients
! NPMT(0:NSMAX)      : adress for legendre polynomial for given M (NTMAX)
! NPMS(0:NSMAX)      : adress for legendre polynomial for given M (NSMAX)
! NPMG(0:NSMAX)      : Global version of NPMS
!         e.g RPNM(.,NPMT(JM)+JN) gives m=JM,n=NTMAX+2-JN
!             RPNM(.,NPMS(JM)+JN) gives m=JM,n=NSMAX+2-JN

      REAL,ALLOCATABLE:: RPNM(:,:) 
      REAL,ALLOCATABLE:: RW(:) 
      REAL,ALLOCATABLE:: RMU(:) 
      REAL,ALLOCATABLE:: R1MU2(:) 
      REAL,ALLOCATABLE:: R1MUI(:) 
      REAL,ALLOCATABLE:: R1MUA(:) 
      REAL,ALLOCATABLE:: RSQM2(:) 
      REAL,ALLOCATABLE:: R1QM2(:) 
      REAL,ALLOCATABLE:: RACTHE(:) 
      REAL,ALLOCATABLE:: RLATIG(:) 
      REAL,ALLOCATABLE:: RLATI(:) 
      REAL,ALLOCATABLE:: RIPI0(:) 
      REAL,ALLOCATABLE:: RIPI1(:) 
      REAL,ALLOCATABLE:: RIPI2(:) 
      INTEGER,ALLOCATABLE:: NPMT(:) 
      INTEGER,ALLOCATABLE:: NPMS(:) 
      INTEGER,ALLOCATABLE:: NPMG(:) 
      LOGICAL LRELEG 
      LOGICAL LWRLEG 

!      YOMLEG





!     ------------------------------------------------------------------
      END MODULE YOMLEG
