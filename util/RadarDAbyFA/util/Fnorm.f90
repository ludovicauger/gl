      subroutine Fnorm(data,dim,max,min,mean,stdev,clabel,lverbose)

      use mod_kons, only : jprb, jpim 
      use mod_luio, only : nout
      use mod_mpi, only  : myproc

      implicit none

      real(kind=jprb), intent(in)  :: data(1:dim)
      integer,  intent(in)  :: dim
      real(kind=jprb), intent(out) :: max,min,mean,stdev 
      logical, intent(in)   :: lverbose
      character(len=*),intent(in) :: clabel

      real(kind=jprb) :: ave,adev,var,sdev,skew,curt

      max=maxval(data(1:dim))
      min=minval(data(1:dim))
      mean=max
      stdev=0.0_jprb

      if ( max > min .and. abs(max) > epsilon(max) .and. dim > 1 ) then
      call mymoment (data(1:dim),ave,adev,sdev,var,skew,curt)      
      mean=ave
      stdev=sdev
      endif

      if (lverbose) then
      write(nout(myproc),'(A6,I2.2,A,E10.4,3(A7,E10.4))') & 
      'myproc: ',myproc,' : '//trim(adjustl(clabel))//' max= ',max,'  min= ',min,' mean= ',mean,' stdev=',stdev
      endif

      CONTAINS

	SUBROUTINE mymoment(data,ave,adev,sdev,var,skew,curt)
	IMPLICIT NONE
	REAL(jprb), INTENT(OUT) :: ave,adev,sdev,var,skew,curt
	REAL(jprb), DIMENSION(:), INTENT(IN) :: data
	INTEGER(jpim) :: n
	REAL(jprb) :: ep
	REAL(jprb), DIMENSION(size(data)) :: p,s
	n=size(data)
	ave=sum(data(:))/n
	s(:)=data(:)-ave
	ep=sum(s(:))
	adev=sum(abs(s(:)))/n
	p(:)=s(:)*s(:)
	var=sum(p(:))
	p(:)=p(:)*s(:)
	skew=sum(p(:))
	p(:)=p(:)*s(:)
	curt=sum(p(:))
	var=(var-ep**2/n)/(n-1)
	sdev=sqrt(var)
	if (var /= 0.0) then
		skew=skew/(n*sdev**3)
		curt=curt/(n*var**2)-3.0_jprb 
	else
		write(nout(myproc),*) 'mymoment: no skew or kurtosis when zero variance'
	end if
	END SUBROUTINE mymoment

      end subroutine Fnorm
