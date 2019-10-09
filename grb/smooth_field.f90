SUBROUTINE smooth_field(nx,ny,nz,eps,f)

  USE glkind, ONLY: jpim,jprb

! args
  INTEGER(KIND=jpim), INTENT(IN) :: nx, ny, nz
  REAL(KIND=jprb), INTENT(IN) :: eps
  REAL(KIND=jprb), INTENT(INOUT) :: f(nx,ny,nz)

! local vars
  INTEGER(KIND=jpim) :: i,j,k,m,n
  REAL(KIND=jprb) :: ztmp(nx,ny)
  REAL(KIND=jprb), PARAMETER :: zi16 = 1.0_jprb / 16.0_jprb

! What type of smoothing?
  if ( eps < 5.5_jprb ) then

     m = max(1,nint(eps))
     WRITE(6,*) 'Smoothing perturbations with ',m,' times "E-zone" smoothing'
     do n = 1,m
!$omp parallel do private(i,j,k,ztmp)
        do k = 1,nz
           ztmp(:,:) = f(:,:,k)
           do j = 2,ny-1
              do i = 2,nx-1
                 ztmp(i,j) = zi16*( 4.0_jprb*f(i,j,k) + &
                      2.0_jprb*( f(i-1,j,k) + f(i+1,j,k) + f(i,j-1,k) + f(i,j+1,k) ) + &
                      f(i-1,j-1,k) + f(i+1,j-1,k) + f(i-1,j+1,k) + f(i+1,j+1,k) )
              enddo
           enddo
           f(:,:,k) = ztmp(:,:)
        enddo
!$omp end parallel do
     enddo

  else

     WRITE(6,*) 'Smoothing perturbations with Raymond filter, eps = ',eps
     call raymond(f,nx,ny,nz,eps)

  endif

END SUBROUTINE smooth_field
