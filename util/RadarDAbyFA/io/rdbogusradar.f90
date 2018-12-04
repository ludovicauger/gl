      SUBROUTINE rdbogusradar(radarname,vdate,vtime,loc,altd,nppis,nrbins)

      use mod_kons
      use mod_mpi, only : myproc
      use mod_luio, only : nout
      use mod_flds, only : mxfldalgxdim
 
      use iso_c_binding, only: c_char, c_null_char, c_int, c_float

      use eggangles, only : angle_domain
      use eggpack, only : lola, param_proj, xy, &
      & ref_datas, info_pp_print, &
      & latlon_to_xy, xy_to_latlon, &
      & xy_std_to_new_origin, xy_new_to_std_origin

      use mod_domain, only : mgeom, nxmod, nymod
      use mod_radar
      use mod_flds, only : LATGP, LONGP, InitializeModelFields

      implicit none

      integer, intent(in) :: vdate, vtime, loc(2), altd, nppis, nrbins(1:nppis)
      character(len=15), intent(in) :: radarname

      integer :: icc

      integer(kind=jpim) :: nfdlun, nfdlux, nfdgux, nfdgun
      real(kind=jprb)    :: zlatlim
      real(kind=jprb)    :: eflon0, eflat0, eflonc, eflatc, eflon1, eflat1
      real(kind=jprb)    :: efdelx, efdely
      real(kind=jprb)    :: zx, zy, zx1, zx2, zy1, zy2
      real(kind=jprb)    :: z_origin_lat_in_rad

      type(lola)         :: yl_ref_coord, yl_cen_coord
      type(lola)         :: yl_origin0_coord, yl_origin_coord
      type(lola)         :: yl_obs0_coord, yl_obs_coord
      type(xy)           :: yl_obs0_xy, yl_obs_xy
      type(param_proj)   :: yl_p_pj

      real(kind=jprb) :: xtrlat(ncols,nrows,mxnscans),xtrlon(ncols,nrows,mxnscans)

      integer(kind=jpim) :: ippi, icol, jrow
      integer(kind=jpim) :: year,month,day,hour,minute,sec,ispindir,npul,wmoblock,wmostat
      real(kind=jprb)    :: lat0,lon0,altsta,radarc,beamwidth,anheight,mfreq,prf,pulsew,dbzmin
      real(kind=jprb)    :: twowayatt, rangestep, anglestep, stoprange, startangle, ds, dfi
      real(kind=jprb)    :: alfaZ, betaZ, alfaDow, betaDow, mindbz, zalt

      real(kind=jprb), allocatable :: work(:,:,:),work2(:,:,:)

      real(kind=jprb)    :: zelev, zalpha, zlat, zlon

      real(kind=jprb)    :: trlatmn, trlatmx, trlonmn, trlonmx, dist, w
      integer(kind=jpim) :: i, j, ii, jj, k, l, fdim, ix, jy

      real(kind=jprb) :: cosa, zdist, betangl
      real(kind=jprb) :: zazim, zdlon, zdlat

      integer(kind=jpim) :: ndis, ndow, ntot, ncsk
!
!!  End of dclarations 
!
!
!!  Set-up model coordinate transformations 
!

      nfdlux=nxmod
      nfdlun=1
      nfdgux=nymod
      nfdgun=1
      eflat1=mgeom%south
      eflon1=mgeom%west
      eflat0=mgeom%latc
      eflatc=mgeom%latc
      eflon0=mgeom%lonc
      eflonc=mgeom%lonc
      efdelx=mgeom%dlon
      efdely=mgeom%dlat

      yl_ref_coord%lat=eflat0
      yl_ref_coord%lon=eflon0
      yl_ref_coord=angle_domain(yl_ref_coord,RPI,"-+","D")

      yl_cen_coord%lat=eflatc
      yl_cen_coord%lon=eflonc
      yl_cen_coord=angle_domain(yl_cen_coord,RPI,"-+","D")

      yl_p_pj=ref_datas(yl_ref_coord,RA,yl_cen_coord,.false.)

      yl_origin0_coord%lat=eflat1
      yl_origin0_coord%lon=eflon1
      yl_origin_coord=angle_domain(yl_origin0_coord,RPI,"-+","D")

      z_origin_lat_in_rad=eflat1*zd2r

      zx1 = real(nfdlun-1,kind=jprb)
      zx2 = real(nfdlux-1,kind=jprb)
      zy1 = real(nfdgun-1,kind=jprb)
      zy2 = real(nfdgux-1,kind=jprb)

      zlatlim=RPI/4.0_jprb

!

      xtrlat=missing
      xtrlon=missing

      radarelev=missing
      radaratte=missing
      radarsensib=missing
      radarbeamw=missing
      radarlat=missing
      radarlon=missing
      radaralt=missing

      year=vdate/10000
      month=(vdate-year*10000)/100
      day=vdate-year*10000-month*100

      hour=vtime/10000
      minute=(vtime-hour*10000)/100
      sec=vtime-hour*10000-minute*100

      yl_obs_xy%x=loc(1)*efdelx
      yl_obs_xy%y=loc(2)*efdely

      yl_obs_xy=xy_new_to_std_origin(yl_origin_coord,yl_obs_xy,yl_p_pj,RPI)
      yl_obs_coord=xy_to_latlon(yl_obs_xy,yl_p_pj,RPI)

      lat0=yl_obs_coord%lat*zr2d ! in degrees
      lon0=yl_obs_coord%lon*zr2d
     
      altsta=altd/RG

      write(nout(myproc),*) 'rdbogusradar: input ',radarname,vdate,vtime,loc,altd,nppis,nrbins

      call InitializeBmetadata

      do i=1,34
      write(nout(myproc),*) 'rdbogusradar: bmetadata ',i,bmetadata(i)
      enddo

      call flush(nout(myproc))
 
      do ippi=1,nppis

        if ( bmetadata(26) /= nrows .or. int(bmetadata(25)) /= nrbins(ippi) ) then
        write(*,*) 'rdbogusradar: FATAL ERROR(2): wrong scan dimensions nr=',bmetadata(26),&
        ' nc= ',bmetadata(25),' proc=',myproc
        call abort 
        endif

! pulse width (microsecs) to discriminate short and long range scanning modes

        if ( bmetadata(17) >= 1. ) then
        write(*,*) 'rdbogusradar: FATAL ERROR(6) Wrong scan type proc=',myproc
        call abort 
        endif 

        bmetadata(3)=year
        bmetadata(4)=month
        bmetadata(5)=day
        bmetadata(6)=hour
        bmetadata(7)=minute
        bmetadata(8)=sec

        wmoblock=int(bmetadata(1),kind=jpim)
        wmostat=myproc
        bmetadata(2)=wmostat

        bmetadata(9)=lat0
        bmetadata(10)=lon0
        bmetadata(11)=altsta

        radarc=real(bmetadata(12),kind=jprb)
        beamwidth=real(bmetadata(13),kind=jprb)

        zelev=0.5_jprb + (nppis-ippi)*1.0_jprb
        bmetadata(27)=zelev

        if ( bmetadata(14) == 255. ) then
        anheight   = 0.0_jprb
        else
        anheight   = real(bmetadata(14),kind=jprb)
        endif

        mfreq=real(bmetadata(15),kind=jprb)
        prf=real(bmetadata(16),kind=jprb)
        pulsew=real(bmetadata(17),kind=jprb)
        dbzmin=real(bmetadata(18),kind=jprb)
        npul=int(bmetadata(19),kind=jpim)
        twowayatt=real(bmetadata(20),kind=jprb)
        rangestep=real(bmetadata(21),kind=jprb)
        anglestep=real(bmetadata(22),kind=jprb)

        if ( abs (anglestep*nrows - 360.) > anglestep ) then
        write(*,*) 'rdbogusradar: inconsistent parameters proc=',myproc
        write(*,*) "rdbogusradar: anglestep, nrows, anglestep*nrows - 360. ",anglestep, nrows, anglestep*nrows - 360. 
        call abort
        endif

        stoprange=real(bmetadata(23),kind=jprb)
        startangle=real(bmetadata(24),kind=jprb)

! bmetadata=1 clockwise, 2 counter-clockwise
        ispindir=1
        if ( bmetadata(28) == 2 ) ispindir=-1

        alfaZ=real(bmetadata(30),kind=jprb) ! increment
        betaZ=real(bmetadata(29),kind=jprb) ! offset

        alfaDow=real(bmetadata(32),kind=jprb) ! increment
        betaDow=real(bmetadata(31),kind=jprb) ! offset

! THESE ARE GLOBAL

        wmoid=1000*wmoblock+wmostat
        rdnam=radarname
        radarlat=lat0
        radarlon=lon0
        radaralt=altsta
        radarbeamw=beamwidth
        radarsensib=dbzmin
        radaratte=twowayatt
        radarelev(ippi)=zelev
        radslopZ(ippi)=alfaZ
        radoffsZ(ippi)=betaZ
        radslopD(ippi)=alfaDow
        radoffsD(ippi)=betaDow 
        radartime(1)=real(year,kind=jprb) 
        radartime(2)=real(month,kind=jprb)
        radartime(3)=real(day,kind=jprb)
        radartime(4)=real(hour,kind=jprb)
        radartime(5)=real(minute,kind=jprb)
        radartime(6)=real(sec,kind=jprb)

    !
    ! assume PPI active 
    !
        radaractive(ippi,1:2)=1

    !
    !===>  Navigate radar data
    !

      do jrow=1,nrows
      do icol=1,ncols
 
        ds = rangestep * (icol - 0.5) + stoprange                  ! range (m)
        dfi = ispindir * anglestep * ( jrow - 0.5) + startangle    ! degrees

        zalt = sin(zelev*zd2r) * ds + ds**2/2./REFF + radaralt  ! beam height (m) above msl
                                                                ! using the 4/3 model 
! 
! calculation of alpha (consistent with OBOP : DOPPSIM ):
! 
! alpha by the second method is bigger. The distance difference on the Earth surface can amount (for a 120 Km beam range)
! up to 30 Km.  
!
!        zalpha = asin ( cos (zelev*zd2r) * ds / ( REFF + zalt ) ) ! angle (radians) 

        zalpha = asin ( cos (zelev*zd2r) * ds / ( RA + zalt ) )
        
        zlat = zr2d * asin( sin(lat0*zd2r) * cos(zalpha) + &
       &  cos(lat0*zd2r)  * sin(zalpha) * cos(dfi*zd2r) )                        ! latitude (degrees)

        zlon = lon0  + zr2d * asin( sin(zalpha)*sin(dfi*zd2r) /cos(zlat*zd2r) )  ! longitude (degrees)

        yl_obs0_coord%lat=zlat*zd2r
        yl_obs0_coord%lon=zlon*zd2r
        yl_obs_coord=angle_domain(yl_obs0_coord,RPI,"-+","R")

      IF ( abs(yl_obs_coord%lat - z_origin_lat_in_rad) > zlatlim ) THEN
      write(nout(myproc),'(A)')  'rdbogusradar: WARNING ZLATLIM not satisfied'
      ENDIF

        yl_obs0_xy=latlon_to_xy(yl_obs_coord,yl_p_pj,RPI)
        yl_obs_xy=xy_std_to_new_origin(yl_origin_coord,yl_obs0_xy,yl_p_pj,RPI)

        zx=yl_obs_xy%x/efdelx
        zy=yl_obs_xy%y/efdely
!
!! xtrlat, xtrlon fail to be populated
!
      IF ( zx < zx1 .or. zx > zx2 .or. zy < zy1 .or. zy > zy2 ) THEN
      write(nout(myproc),'(A)') 'WARNING POINT OUTSIDE C+I ZONE - Radar not used'
      radaractive(ippi,1:2) = 0
      cycle
      ENDIF

      xtrlat(icol,jrow,ippi) = zy
      xtrlon(icol,jrow,ippi) = zx

      enddo ! on columns
      enddo ! on rows
      enddo ! on scans

    !
    !! corresponding  area in model 
    !

        imn=-999
        imx=-999
        idim=-999
        jmn=-999
        jmx=-999
        jdim=-999

        trlatmn = minval(xtrlat(:,:,1:nppis), xtrlat(:,:,1:nppis) /= missing)
        trlatmx = maxval(xtrlat(:,:,1:nppis), xtrlat(:,:,1:nppis) /= missing)
        trlonmn = minval(xtrlon(:,:,1:nppis), xtrlon(:,:,1:nppis) /= missing)
        trlonmx = maxval(xtrlon(:,:,1:nppis), xtrlon(:,:,1:nppis) /= missing)

        kmn=-999
        kmx=-999
        kdim=-999

!
!! Populate mod_radar : 
!

        jmn=floor(trlatmn)
        jmx=ceiling(trlatmx)

        imn=floor(trlonmn)
        imx=ceiling(trlonmx)

        idim=imx-imn+1
        jdim=jmx-jmn+1

        fdim=max(idim,jdim)

        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)') 'rdbogusradar: Model Area Dimensions  (FG) : imn, imx ',imn, imx,' idim ',idim
        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)') 'rdbogusradar:                             : jmn, jmx ',jmn, jmx,' jdim ',jdim

        if ( fdim < 80 ) then
        fdim=96
        else if ( fdim < 100 ) then
        fdim=120
        else
        write(*,*) 'rdbogusradar: fdim ? proc=',myproc 
        call abort
        endif

        if ( fdim .gt. mxfldalgxdim ) then
        write(*,*) 'rdbogusradar: fdim > mxfldalgxdim proc=',myproc
        call abort 
        endif

        yl_obs0_coord%lat=lat0*zd2r
        yl_obs0_coord%lon=lon0*zd2r
        yl_obs_coord=angle_domain(yl_obs0_coord,RPI,"-+","R")

        IF ( abs(yl_obs_coord%lat - z_origin_lat_in_rad) > zlatlim ) THEN
        write(nout(myproc),*)  'rdbogusradar: WARNING ZLATLIM not satisfied for lat0,lon0'
        ENDIF

        yl_obs0_xy=latlon_to_xy(yl_obs_coord,yl_p_pj,RPI)
        yl_obs_xy=xy_std_to_new_origin(yl_origin_coord,yl_obs0_xy,yl_p_pj,RPI)

        zx=yl_obs_xy%x/efdelx
        zy=yl_obs_xy%y/efdely

        xic=zx
        yjc=zy

        ic = nint( xic )
        jc = nint( yjc )

        if ( mod(fdim,2) == 0 ) then
! one shifted to the right
        imx = min(ic + fdim/2,int(zx2))
        jmx = min(jc + fdim/2,int(zy2))
        imn = max(ic - fdim/2 + 1,int(zx1))
        jmn = max(jc - fdim/2 + 1,int(zy1))
        else
        imx = min(ic + fdim/2,int(zx2))
        jmx = min(jc + fdim/2,int(zy2))
        imn = max(ic - fdim/2,int(zx1))
        jmn = max(jc - fdim/2,int(zy1)) 
        endif

        idim=fdim
        jdim=fdim

        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)')  'rdbogusradar: Model Area Dimensions : imn, imx = ',imn, imx,' idim= ',idim
        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)')  'rdbogusradar:                       : jmn, jmx = ',jmn, jmx,' jdim= ',jdim
        write(nout(myproc),'(A,2(I4.4,X),A,2(F8.2,X))') 'rdbogusradar:                         ic,  jc  = ',ic,jc,' xic, yjc=',xic,yjc
        write(nout(myproc),'(A,I4.4,X,I4.4)' )          'rdbogusradar:                         centre   =',ic-imn+1,jc-jmn+1  
!!
!
       call InitializeRadarVolume(idim,jdim,nppis)

       if ( allocated(work) .or. allocated(work2) ) then
       write(*,*) 'rdradar: auxiliary arrays already allocated? proc=',myproc
       call abort
       else
       allocate (work(idim,jdim,3), work2(idim,jdim,3))
       endif

       do ippi=1,nppis

       work=0.
       work2=0.
       ldiskmask(:,:,ippi)=.FALSE.

       do jrow=1,nrows
       do icol=1,ncols

       if ( xtrlat(icol,jrow,ippi) == missing .or. xtrlon(icol,jrow,ippi) == missing ) cycle

       ds = rangestep * (icol - 0.5) + stoprange
       mindbz=radarsensib + 20.0*log10(ds/1000.) + radaratte*ds/1000.

       jj=nint(xtrlat(icol,jrow,ippi))

       ii=nint(xtrlon(icol,jrow,ippi))

       if ( ii-imn+1 > idim .or. jj-jmn+1 > jdim ) then
       write (*,*) 'rdradar: ii or jj out of range proc=',myproc
       call abort
       endif

       dist=(ii -xtrlon(icol,jrow,ippi))**2 + (jj - xtrlat(icol,jrow,ippi))**2

       w=0.

! GP more than one model cell away from radar disk will not be populated
       if ( dist >= 1.0_jprb ) cycle

       ldiskmask(ii-imn+1,jj-jmn+1,ippi)=.TRUE.
       w=sqrt(1.0_jprb-dist)

       work (ii-imn+1,jj-jmn+1,1)=work (ii-imn+1,jj-jmn+1,1) + w * 10.0_JPRB ** (mindbz/10.0_JPRB)
       work2(ii-imn+1,jj-jmn+1,2)=work2(ii-imn+1,jj-jmn+1,2) + w

       enddo
       enddo

       where ( work2(:,:,2) > 0. ) THREF(:,:,ippi)=work(:,:,1)/work2(:,:,2)

       call CalRef(THREF(1:idim,1:jdim,ippi),ldiskmask(1:idim,1:jdim,ippi),idim*jdim,'THREF',ippi,.TRUE.)

       enddo
!
!! Model Equivalents
!
       call InitializeModelFields(idim,jdim,.TRUE.)

! calculations needed for ObOp

       do i=1,idim
       do j=1,jdim

       ii=imn+i-1
       jj=jmn+j-1
!
! compute LAT/LON
!
       if ( ii < zx1 .or. ii > zx2 .or. jj  < zy1 .or. jj >  zy2 ) then
       write(*,*) 'rdbogusradar: LAT/LONGP out of domain? (2) proc=',myproc
       call abort
       endif

       yl_obs_xy%x=ii*efdelx
       yl_obs_xy%y=jj*efdely

       yl_obs_xy=xy_new_to_std_origin(yl_origin_coord,yl_obs_xy,yl_p_pj,RPI)
       yl_obs_coord=xy_to_latlon(yl_obs_xy,yl_p_pj,RPI)

       LATGP(i,j)=yl_obs_coord%lat*zr2d ! in degrees
       LONGP(i,j)=yl_obs_coord%lon*zr2d

! ... and Azimuth 

       zdlon=(LONGP(i,j) - radarlon)*zd2r
       zdlat=(LATGP(i,j) - radarlat)*zd2r

       zdist=SQRT(zdlon**2+zdlat**2)

       IF(zdist > 0.) THEN
       IF(zdlat >= 0.) zazim=ASIN(zdlon/zdist)
       IF(zdlat < 0.)  zazim=RPI-ASIN(zdlon/zdist)
       ELSE
       zazim = 0.
       ENDIF

       cosazim(i,j)=COS(zazim)
       sinazim(i,j)=SIN(zazim)
!
! .... and ALTBEAMSCAN

       cosa = cos(LATGP(i,j)*zd2r)*cos(radarlat*zd2r)*cos((LONGP(i,j)-radarlon)*zd2r) + sin(LATGP(i,j)*zd2r)*sin(radarlat*zd2r)

       do l=1,nppis
       if ( radarelev(l) == missing ) then
       write(*,*) 'rdbogusradar: radarele for ',l,' missing ? proc=',myproc
       call abort
       endif

       betangl = RPI/2.0 - acos(cosa) - radarelev(l)*zd2r

!   zdist = (REFF + radaralt) * sqrt( 1 - cosa**2 )/sin(betangl)
!   ALTBEAMSCAN(i,j,l)=sin(radarelev(l)*zd2r) * zdist + zdist**2/2./REFF + radaralt ! in meters

       ALTBEAMSCAN(i,j,l)= ( RA + radaralt )*(cos(radarelev(l)*zd2r)/sin(betangl)) - RA ! in meters

! .... and projVR  ( very close to 1.0 )

       projVR(i,j,l)=sin(betangl)
       enddo

       enddo
       enddo

       deallocate(work,work2)
      END SUBROUTINE rdbogusradar
