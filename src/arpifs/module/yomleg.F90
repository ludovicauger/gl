MODULE YOMLEG

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Description of Legendre polynomials

! 1/ Gaussian grid and geometry:
! RW          : weights of the gaussian quadrature
! RMU         : mu              sin(theta)
! R1MU2       : 1.-MU*MU        cos(theta)**2
! R1MUI       : 1./R1MU2      1/cos(theta)**2
! R1MUA       : 1./R1MU2/RA   1/(a*cos(theta)**2)
! RSQM2       : SQRT(R1MU2)     cos(theta)
! R1QM2       : 1./SQRT(R1MU2) 1/cos(theta)
! RACTHE      : 1./SQRT(R1MU2) 1/(a*cos(theta))
! RLATIG      : arcsin(mu)      theta  GLOBAL VIEW
! RLATI       : arcsin(mu)      theta
! 2/ Help arrays for interpolators
! RIPI0,RIPI1,RIPI2: bi-cubic interpolation coefficients
!               (obsolescent, to be progressively replaced by RIPI)
! RIPI        : bi-cubic interpolation coefficients: RIPI(.,j)=RIPI[j-1](.)
! RSLD1,RSLD2,RSLD3: auxiliary quantity for SLHD interpolation weights
!               (obsolescent, to be progressively replaced by RSLD)
! RSLD        : auxiliary quantity for SLHD interpolation weights: RSLD(.,j)=RSLD[j](.)
! RSLDW       : weights for SLHD  Laplacian smoother in latitude
! R3DTW       : weights for 3D turb. Laplacian smoother in latitude

REAL(KIND=JPRB),ALLOCATABLE:: RW(:)
REAL(KIND=JPRB),ALLOCATABLE:: RMU(:)
REAL(KIND=JPRB),ALLOCATABLE:: R1MU2(:)
REAL(KIND=JPRB),ALLOCATABLE:: R1MUI(:)
REAL(KIND=JPRB),ALLOCATABLE:: R1MUA(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSQM2(:)
REAL(KIND=JPRB),ALLOCATABLE:: R1QM2(:)
REAL(KIND=JPRB),ALLOCATABLE:: RACTHE(:)
REAL(KIND=JPRB),ALLOCATABLE:: RLATIG(:)
REAL(KIND=JPRB),ALLOCATABLE:: RLATI(:)
REAL(KIND=JPRB),ALLOCATABLE:: RIPI0(:)
REAL(KIND=JPRB),ALLOCATABLE:: RIPI1(:)
REAL(KIND=JPRB),ALLOCATABLE:: RIPI2(:)
REAL(KIND=JPRB),ALLOCATABLE:: RIPI(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLD1(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLD2(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLD3(:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLD(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RSLDW(:,:,:)
REAL(KIND=JPRB),ALLOCATABLE:: R3DTW(:,:,:)

END MODULE YOMLEG
