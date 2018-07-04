      subroutine Verify

      use mod_kons, only : missing
      use mod_nml, only : vdate, vtime, nscans
      use mod_luio, only : nout
      use mod_radar , only : idim, jdim, wmoid, OBSDOWSCAN, MODDOWSCAN, rdnam, OBSREFSCAN, MODREFSCAN, THREF, ldiskmask
      use mod_radar , only : radarelev, radarsensib
      use mod_radar , only : radslopZ, radoffsZ, radslopD, radoffsD
 
      use mod_mpi, only : myproc
      use mod_flds, only : Cub1
      use mod_domain, only : fctime

      implicit none

      character(len=7) :: clabel
      integer :: isc 
      real :: nv(10), delta(10), delta2(10), vardelta(10), cc(6)

    !
    !! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    !

      call PreProcessFields
       
      call RadarObOp

      call PseudoImages('VER')

      clabel='VERDOW:'

      delta=missing
      delta2=missing
      vardelta=missing

      do isc=1,nscans
      Cub1(:,:,1)=0.0
      where( MODDOWSCAN(:,:,isc) /= missing .and. OBSDOWSCAN(:,:,isc) /= missing ) Cub1(:,:,1) = OBSDOWSCAN(:,:,isc) - MODDOWSCAN (:,:,isc) 
      nv(isc)= count (  MODDOWSCAN(:,:,isc) /= missing .and. OBSDOWSCAN(:,:,isc) /= missing )
      if ( nv(isc) > 10 ) then
      delta(isc)= sum( Cub1(1:idim,1:jdim,1) )/nv(isc)
      delta2(isc)=sum( Cub1(1:idim,1:jdim,1)*Cub1(1:idim,1:jdim,1) )/nv(isc)
      vardelta(isc)=delta2(isc) - delta(isc)**2 
      vardelta(isc)=sqrt(vardelta(isc))
      endif
      write(nout(myproc),100) clabel(1:7)//trim(adjustl(rdnam))//' ',wmoid,& 
      vdate,vtime,int(fctime(5)),&
      isc,radarelev(isc),&
      radoffsD(isc),radslopD(isc),&
      nv(isc),delta(isc),vardelta(isc)
      enddo

100   format(A23,I5.5,X,I8.8,X,I6.6,2(X,I2.2),6(X,F8.3))

      clabel='VERREF:'

      do isc=1,nscans
      cc(1)=count( MODREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. OBSREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. ldiskmask(:,:,isc) )
      cc(2)=count( MODREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. OBSREFSCAN(:,:,isc) <= THREF(:,:,isc) .AND. ldiskmask(:,:,isc) )
      cc(3)=count( MODREFSCAN(:,:,isc) <= THREF(:,:,isc) .AND. OBSREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. ldiskmask(:,:,isc) )
      cc(4)=count( MODREFSCAN(:,:,isc) <= THREF(:,:,isc) .AND. OBSREFSCAN(:,:,isc) <= THREF(:,:,isc) .AND. ldiskmask(:,:,isc) )
      cc(5)=count( MODREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. ldiskmask(:,:,isc) )
      cc(6)=count( OBSREFSCAN(:,:,isc) > THREF(:,:,isc) .AND. ldiskmask(:,:,isc) )
      write(nout(myproc),101) clabel(1:7)//trim(adjustl(rdnam))//' ',wmoid,&
      vdate,vtime,int(fctime(5)),&
      isc,radarelev(isc),&
      radarsensib,radoffsZ(isc),radslopZ(isc),&
      cc(1),cc(2),cc(3),cc(4),cc(5),cc(6) 
      enddo

101   format(A23,I5.5,X,I8.8,X,I6.6,2(X,I2.2),4(X,F8.3),6(X,F7.1))

      end subroutine Verify
