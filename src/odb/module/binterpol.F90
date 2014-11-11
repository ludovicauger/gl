! --------------------------------------------------------------------
! Hans Hersbach ECMWF, March 2012; from bilinear interpol code by Lars Isaksen
!
! grib_api compliant

  module binterpol

    use grib_api
    implicit none

    private
    public ini_interpol, end_interpol, interpol

    type field

!     Date/time, type, file location, geophysical parameter
      integer*4        :: andate,antime,fcstep
      character*120    :: fname    ! grib file name
      integer          :: ipar     ! grib code of geophysical parameter

!     Values
      real   ,pointer  :: xval(:)    => NULL()
      integer          :: nval
      real             :: rmiss, umiss ! undefined value GRIB, user requested, respectively

!     Grid
      integer          :: ngptot                ! number of gridpoints
      integer          :: ndgl                  ! number of latitudes
      real             :: flon                  ! first longitude in grid (degrees)
      real   ,pointer  :: glat(:)    => NULL()  ! Latitudes (degrees)
      integer,pointer  :: nloen(:)   => NULL()  ! Number of longitudes on latitude line
      integer,pointer  :: nlatoff(:) => NULL()  ! offset in grid index

!     Bilinear weights
      integer          :: nn(4)
      real             :: ww(4)

    end type field
    type (field), pointer :: fld(:)  => NULL()

    integer               :: npar

  contains
! --------------------------------------------------------------------

  subroutine ini_interpol(fname,umiss,kpar)

    integer         ,intent(in) ::       kpar
    character(len=*),intent(in) :: fname(kpar)
    real            ,intent(in) :: umiss(kpar)

    integer :: i

    npar=kpar
    if (associated(fld)) deallocate(fld) ; allocate(fld(npar))

    do i=1,npar
       fld(i)%fname = trim(fname(i))
       fld(i)%umiss = umiss(i)

       call decode_gribfield(fld(i))
    enddo

  end subroutine ini_interpol

! --------------------------------------------------------------------

  subroutine end_interpol
!-Clean up memory
    integer :: i

    if (associated(fld)) then
      do i=1,npar
         if( associated(fld(i)%xval   ) ) deallocate(fld(i)%xval   )
         if( associated(fld(i)%glat   ) ) deallocate(fld(i)%glat   )
         if( associated(fld(i)%nloen  ) ) deallocate(fld(i)%nloen  )
         if( associated(fld(i)%nlatoff) ) deallocate(fld(i)%nlatoff)
      enddo
      deallocate(fld)
    endif
  end subroutine end_interpol
 
! --------------------------------------------------------------------

  subroutine interpol(xint,plat,plon,kpar)

    real   ,intent(out) :: xint(kpar)
    real   ,intent( in) :: plat,plon ! degrees
    integer,intent( in) :: kpar

    integer :: i

!   Interpolate, using non-missing values only
    do i=1, min(kpar,npar)
       call find_weights(plat,plon,fld(i))
       call bilin(xint(i),fld(i))
    enddo

  end subroutine interpol

! --------------------------------------------------------------------
!
  subroutine bilin(xint,ff)

    real          ,intent(out) :: xint
    type (field) , intent( in) :: ff

    real    :: xmod,wsum
    integer :: k

    xint=0.0
    wsum=0.0
    do k=1,4
        xmod=ff%xval(ff%nn(k))
         if (xmod/=ff%rmiss) then
            xint=xint+ff%ww(k)*xmod
            wsum=wsum+ff%ww(k)
         endif
    enddo
    if (wsum==0.0) then
        xint=ff%umiss
    else
        xint=xint/wsum
    endif 

  end subroutine bilin

! --------------------------------------------------------------------
!
  subroutine find_weights(plat,plon,ff)
!
!   Determine the four grid points closest to (plat,plon)
!   and associated weights

    real        ,intent(in   ) :: plat,plon
    type (field),intent(inout) :: ff

    real    :: zlat,zlon,zdlat,zslatweight,znlatweight
    real    :: zdelonn,zdelons,zlonnw,zlonsw,x
    real    :: zneweight,znwweight,zseweight,zswweight
    integer :: ilats,ilatn,ilatfg,ilonnw,ilonne,ilonsw,ilonse,ndgl

!   ----------------------------------------------------------------
    zlat=plat
    zlon=mod(plon+3600.-ff%flon,360.)
    ndgl=ff%ndgl

!   first guess based on a regular grid
    x=(ff%glat(1)-zlat)/(ff%glat(1)-ff%glat(ndgl))*(ndgl-1)
    ilatfg=max(min(int(x),ndgl),1)

    if (ff%glat(ilatfg)>zlat) then ! fg is north of zlat
       do ilats=ilatfg,ndgl
          if(ff%glat(ilats)<=zlat) exit
       enddo
       ilatn=ilats-1
    else                        ! fg is south of zlat
       do ilatn=ilatfg,1,-1
          if(ff%glat(ilatn)>zlat) exit
       enddo
       ilats=ilatn+1
    endif
    ilats=min(max(ilats,1),ndgl)
    ilatn=min(max(ilatn,1),ndgl)

!   if(ff%glat(ilatn)<zlat)write(*,*)'Incorrect Northern point'
!   if(ff%glat(ilats)>zlat)write(*,*)'Incorrect Sourthern point'

!   ----------------------------------------------------------------
    zdelonn=360./ff%nloen(ilatn)
    ilonnw=int(zlon/360.*ff%nloen(ilatn)+1)
    if (ilonnw.lt.ff%nloen(ilatn)) then
      ilonne=ilonnw+1
    else
      ilonne=1
    endif
    zlonnw=(ilonnw-1)*360./ff%nloen(ilatn)
    zneweight=(zlon-zlonnw)/zdelonn
    znwweight=1.-zneweight

    zdelons=360./ff%nloen(ilats)
    ilonsw=int(zlon/360.*ff%nloen(ilats)+1)
    if (ilonsw.lt.ff%nloen(ilats)) then
      ilonse=ilonsw+1
    else
      ilonse=1
    endif
    zlonsw=(ilonsw-1)*360./ff%nloen(ilats)
    zseweight=(zlon-zlonsw)/zdelons
    zswweight=1.-zseweight

!   ----------------------------------------------------------------
    zdlat=ff%glat(ilatn)-ff%glat(ilats)
    if(zdlat==0) then
       zslatweight=0.
    else
       zslatweight=abs(ff%glat(ilatn)-zlat)/zdlat
    endif
    znlatweight=1.-zslatweight

!   ----------------------------------------------------------------
!     1    2
!        x
!    3      4
!
    ff%ww(1)=znwweight*znlatweight
    ff%ww(2)=zneweight*znlatweight
    ff%ww(3)=zswweight*zslatweight
    ff%ww(4)=zseweight*zslatweight

    if (ilatn.eq.0) then
      ilatn=1
      ilonnw=ilonnw+ff%nloen(1)/2+1
      ilonne=ilonne+ff%nloen(1)/2-1
    elseif (ilats.eq.ndgl+1) then
      ilats=ndgl
      ilonsw=ilonsw+ff%nloen(ndgl)/2+1
      ilonse=ilonse+ff%nloen(ndgl)/2-1
    endif

    ff%nn(1)=ff%nlatoff(ilatn)+ilonnw
    ff%nn(2)=ff%nlatoff(ilatn)+ilonne
    ff%nn(3)=ff%nlatoff(ilats)+ilonsw
    ff%nn(4)=ff%nlatoff(ilats)+ilonse

  end subroutine find_weights

!   --------------------------------------------------------------------

  subroutine decode_gribfield(ff)

    type (field), intent(inout) :: ff
 
    integer            :: ifile,igrib,iret
    integer            :: jgp,jlat,jj(1)

    integer            :: ngptot,ndgl
    real*8             :: rmiss,xlprev
    real*8,allocatable :: lats(:),lons(:),values(:)
      

!   Fill values, and get missing value indicator
!   --------------------------------------------

    call grib_open_file(ifile,trim(ff%fname),'r')
    call grib_new_from_file(ifile,igrib,iret)

    call grib_get(igrib,'numberOfPoints',ngptot) ; ff%ngptot= ngptot
    call grib_get(igrib,'Nj'            ,ndgl  ) ; ff%ndgl  = ndgl
    call grib_get(igrib,'missingValue'  ,rmiss ) ; ff%rmiss = rmiss

    allocate(lats(ngptot),lons(ngptot),values(ngptot))
    call grib_get_data(igrib,lats,lons,values)

    if (associated(ff%xval)) deallocate(ff%xval) ; allocate(ff%xval(ngptot))
        ff%xval(:)=values

!   Determine the underlying grid
!   -----------------------------
    if(associated(ff%glat   ))deallocate(ff%glat)   ; allocate(ff%glat   (ndgl  ))
    if(associated(ff%nloen  ))deallocate(ff%nloen  ); allocate(ff%nloen  (ndgl  ))
    if(associated(ff%nlatoff))deallocate(ff%nlatoff); allocate(ff%nlatoff(ndgl+1))

    jlat=0 ; xlprev=maxval(lats)+1.0
    do jgp=1,ngptot
       if (lats(jgp)/=xlprev) then ; xlprev=lats(jgp)
          jlat=jlat+1
          ff%glat   (jlat)=lats(jgp)
          ff%nlatoff(jlat)=jgp-1
       endif
    enddo
    if(jlat/=ndgl)write(*,*)"Inconsistent number of latitudes"

    ff%nlatoff(ndgl+1)=ngptot
    do jlat=1,ndgl
       ff%nloen(jlat)=ff%nlatoff(jlat+1)-ff%nlatoff(jlat)
    enddo

    ff%flon=lons(1)

    write(*,*)
    write(*,'(2A)'     )"-Interpol read Grib file: ",trim(ff%fname)
    write(*,'(A,I10 )' )" Number of grid points  : ",ngptot
    write(*,'(A,I10 )' )" Number of latitudes    : ",ndgl
    write(*,'(A,F10.4 )')" First longitude        : ",ff%flon
    write(*,'(A,2F10.4)')" First/last Latitude    : ",ff%glat(1),ff%glat(ndgl)

!   write(*,'(A6,2X,A7,A6,A8)')"index","lat","nlon","offset"
!   do jlat=1,ndgl
!      write(*,'(I6,2X,,F7.3,2I10)')jlat,ff%glat(jlat),ff%nloen(jlat),ff%nlatoff(jlat)
!   enddo

!   Print min/max values and locations
!   ----------------------------------
    jj=maxloc(values,mask=values/=rmiss) 
       write(*,'(A,2F10.4,E12.4)')"    (lat, lon, maximum) : ",lats(jj),lons(jj),values(jj)
    jj=minloc(values,mask=values/=rmiss) 
       write(*,'(A,2F10.4,E12.4)')"    (lat, lon, minimum) : ",lats(jj),lons(jj),values(jj)
    write(*,*)

!   Clean up
!   --------
    deallocate(lats,lons,values)
    call grib_release(igrib)

  end subroutine decode_gribfield

! --------------------------------------------------------------------
  end module binterpol
