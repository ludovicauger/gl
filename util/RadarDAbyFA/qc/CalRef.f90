      subroutine CalRef(data,mask,dim,clabel,scan,lverbose)

      use mod_kons, only : missing
      use mod_radar, only : JPIM, JPRB, obscal, modcal, simrefcal, simdowcal
      use mod_luio, only : nout
      use mod_mpi, only : myproc

      implicit none

      real(kind=JPRB), intent(in)  :: data(1:dim)
      logical, intent(in)   :: mask(1:dim), lverbose
      integer(kind=JPIM),  intent(in)  :: dim, scan
      character(len=*),intent(in) :: clabel

      real(kind=JPRB) :: ave,adev,var,sdev,skew,curt
      real(kind=JPRB) :: maxi,mini

      maxi=maxval(data(1:dim),mask=(mask .AND. data /= missing))
      mini=minval(data(1:dim),mask=(mask .AND. data /= missing))
      ave=maxi
      sdev=0.0_JPRB

      if ( maxi > mini .and. abs(maxi) > epsilon(maxi) ) then
      call mymoment (pack(data(1:dim),mask(1:dim)),ave,adev,sdev,var,skew,curt)      
      endif

      if ( clabel(1:len_trim(clabel)) == "OBSREFSCAN" ) then
      obscal(1,scan)=mini
      obscal(2,scan)=maxi
      obscal(3,scan)=ave
      obscal(4,scan)=sdev
      endif

      if ( clabel(1:len_trim(clabel)) == "MODREFSCAN" ) then
      modcal(1,scan)=mini
      modcal(2,scan)=maxi
      modcal(3,scan)=ave
      modcal(4,scan)=sdev
      endif

      if ( clabel(1:len_trim(clabel)) == "SIMREFSCAN" ) then
      simrefcal(1,scan)=mini
      simrefcal(2,scan)=maxi
      simrefcal(3,scan)=ave
      simrefcal(4,scan)=sdev
      endif

      if ( clabel(1:len_trim(clabel)) == "SIMDOWSCAN" ) then
      simdowcal(1,scan)=mini
      simdowcal(2,scan)=maxi
      simdowcal(3,scan)=ave
      simdowcal(4,scan)=sdev
      endif

      if ( lverbose ) then
      write(nout(myproc),'(A,E10.4,3(A7,E10.4))') clabel(1:len_trim(clabel))//' mini= ',mini,'  maxi= ',maxi,' mean= ',ave,&
      & ' stdev=',sdev
      endif

      CONTAINS

        SUBROUTINE mymoment(data,ave,adev,sdev,var,skew,curt)
        IMPLICIT NONE
        REAL(JPRB), INTENT(OUT) :: ave,adev,sdev,var,skew,curt
        REAL(JPRB), DIMENSION(:), INTENT(IN) :: data
        INTEGER(JPIM) :: n
        REAL(JPRB) :: ep
        REAL(JPRB), DIMENSION(size(data)) :: p,s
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
                curt=curt/(n*var**2)-3.0_JPRB
        else
        if ( lverbose ) write(nout(myproc),*) 'mymoment: no skew or kurtosis when zero variance'
        end if
        END SUBROUTINE mymoment

      end subroutine CalRef
