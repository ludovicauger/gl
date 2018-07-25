      subroutine SmoothFLD (nx,ny,fld)

      use mod_kons , only : missing, jprb, jpim
      use mod_fldalgn, only : edata, lenf, digfilt

      implicit none

      integer(kind=jpim), intent(in) :: nx, ny
      real(kind=jprb), intent(inout) :: fld(nx,ny)
 
      integer(kind=jpim) :: i1, i2, j1, j2 

      if ( nx > size(edata,1) .or. ny > size(edata,2) ) then
      write(*,*) 'SmoothFLD:  nx > size(edata,1) .or. ny > size(edata,2)'
      CALL abort
      endif

      if ( maxval(edata(:,:,6)) /= missing ) then
      write(*,*) 'SmoothFLD: edata(:,:,6) /= missing ?'
      CALL abort 
      endif

      edata(:,:,6)=0.0_jprb

      do i1=1,nx
      do j1=1,ny

        do i2=-lenf,lenf
        do j2=-lenf,lenf

        if ( i1-i2 < 1 .or. i1-i2 > nx .or. j1-j2 < 1 .or. j1-j2 > ny ) cycle

        edata(i1,j1,6)=edata(i1,j1,6) + fld(i1-i2,j1-j2) * digfilt(i2,j2)

        enddo
        enddo

      enddo
      enddo

      fld(1:nx,1:ny)=edata(1:nx,1:ny,6)
      edata(:,:,6)=0.0_jprb

      end subroutine SmoothFLD 
