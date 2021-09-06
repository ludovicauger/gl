SUBROUTINE limit_rh(nx,ny,nz,af,bf,ps,t,q)

  USE glkind, ONLY: jpim,jprb

  IMPLICIT NONE

! args
  INTEGER(KIND=jpim), INTENT(IN) :: nx, ny, nz
  REAL(KIND=jprb), INTENT(IN) :: af(nz), bf(nz)
  REAL(KIND=jprb), INTENT(IN) :: ps(nx,ny), t(nx,ny,nz)
  REAL(KIND=jprb), INTENT(INOUT) :: q(nx,ny,nz)

! local vars
  INTEGER(KIND=jpim) :: i,j,k,toplev
  REAL(KIND=jprb) :: zrh(nx,ny,nz), zqsat
  REAL(KIND=jprb),PARAMETER :: psref = 1.0E5_jprb
  REAL(KIND=jprb),PARAMETER :: ptop = 3.0E4_jprb
  REAL(KIND=jprb),PARAMETER :: qlim = 1.0e-6_jprb
  REAL(KIND=jprb),PARAMETER :: rhmin = 0.05_jprb
  REAL(KIND=jprb),PARAMETER :: rhmax = 1.15_jprb


! determine toplev (ptop=90hPa should not be hardcoded)
  toplev = 1
  do k=1,nz
     if ( af(k) + bf(k)*psref > ptop ) then
        toplev = max(1,k-1)
        exit
     endif
  enddo
  write(6,*) 'toplev:',toplev

  q(:,:,:) = max(qlim,q(:,:,:))
  CALL qtorh_gl(q(1,1,toplev),zrh(1,1,toplev),t(1,1,toplev),ps, &
       af,bf,nx,ny,nz,toplev)
!!  write(6,*)'RH top,nlev:',zrh(1,1,toplev),zrh(1,1,nz)

!$omp parallel do private(i,j,k,zqsat)
  do k=toplev,nz
     do j=1,ny
        do i=1,nx
           zqsat = q(i,j,k)/zrh(i,j,k)
           q(i,j,k) = max(rhmin*zqsat,min(q(i,j,k),rhmax*zqsat))
        enddo
     enddo
  enddo
!$omp end parallel do

END SUBROUTINE limit_rh
