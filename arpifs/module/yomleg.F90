MODULE YOMLEG

USE PARKIND1  ,ONLY : JPIM     ,JPRB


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

TYPE TCSGLEG
  REAL(KIND=JPRB),POINTER :: RW(:)     => NULL()
  REAL(KIND=JPRB),POINTER :: RMU(:)    => NULL()
  REAL(KIND=JPRB),POINTER :: R1MU2(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: R1MUI(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: R1MUA(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: RSQM2(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: R1QM2(:)  => NULL()
  REAL(KIND=JPRB),POINTER :: RACTHE(:) => NULL()
  REAL(KIND=JPRB),POINTER :: RLATIG(:) => NULL()
  REAL(KIND=JPRB),POINTER :: RLATI(:)  => NULL()
END TYPE TCSGLEG

TYPE(TCSGLEG) :: YRCSGLEG


! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------


SUBROUTINE DEALLO_TCSGLEG(YDCSGLEG)
TYPE(TCSGLEG) :: YDCSGLEG
IF(ASSOCIATED(YDCSGLEG%RW    )) DEALLOCATE(YDCSGLEG%RW    )
IF(ASSOCIATED(YDCSGLEG%RMU   )) DEALLOCATE(YDCSGLEG%RMU   )
IF(ASSOCIATED(YDCSGLEG%R1MU2 )) DEALLOCATE(YDCSGLEG%R1MU2 )
IF(ASSOCIATED(YDCSGLEG%R1MUI )) DEALLOCATE(YDCSGLEG%R1MUI )
IF(ASSOCIATED(YDCSGLEG%R1MUA )) DEALLOCATE(YDCSGLEG%R1MUA )
IF(ASSOCIATED(YDCSGLEG%RSQM2 )) DEALLOCATE(YDCSGLEG%RSQM2 )
IF(ASSOCIATED(YDCSGLEG%R1QM2 )) DEALLOCATE(YDCSGLEG%R1QM2 )
IF(ASSOCIATED(YDCSGLEG%RACTHE)) DEALLOCATE(YDCSGLEG%RACTHE)
IF(ASSOCIATED(YDCSGLEG%RLATIG)) DEALLOCATE(YDCSGLEG%RLATIG)
IF(ASSOCIATED(YDCSGLEG%RLATI )) DEALLOCATE(YDCSGLEG%RLATI )
END SUBROUTINE DEALLO_TCSGLEG

!     ------------------------------------------------------------------
END MODULE YOMLEG
