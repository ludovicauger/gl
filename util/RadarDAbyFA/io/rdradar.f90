      SUBROUTINE rdradar(radarname,lun,nppis,nrbins)

      use mod_kons
      use mod_nml, only : lhydro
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

      integer, intent(in) :: lun, nppis, nrbins(1:nppis)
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

      integer(kind=c_int) :: iret
      character(len=7,kind=c_char) :: infile

      real(kind=c_float), dimension(ncols,nrows) :: dbzdata, vrdata, wdata
      real(kind=c_float), dimension(34)          :: metadata

      real(kind=jprb) :: xtrlat(ncols,nrows,mxnscans),xtrlon(ncols,nrows,mxnscans)
      real(kind=jprb) :: dbzrad(ncols,nrows,mxnscans), dowrad(ncols,nrows,mxnscans)

      logical, dimension(ncols,nrows) :: lflag

      integer(kind=jpim) :: ippi, icol, jrow
      integer(kind=jpim) :: year,month,day,hour,minute,sec,ispindir,npul,time,wmoblock,wmostat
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

!! fort.11, fort.12 .... for the different radar PPIs 
!
      infile(1:5)="fort."

      xtrlat=missing
      xtrlon=missing

      dbzrad=missing
      dowrad=missing

      radarelev=missing
      radaratte=missing
      radarsensib=missing
      radarbeamw=missing
      radarlat=missing
      radarlon=missing
      radaralt=missing

      do ippi=1,nppis

        write(infile(6:7),'(I2.2)') lun+ippi-1 

        iret=0
        dbzdata=missing
        vrdata=missing
        wdata=missing

        call aemetoperal2(infile//c_null_char, metadata,  dbzdata(1:nrbins(ippi),1:nrows), &
        & vrdata(1:nrbins(ippi),1:nrows), wdata(1:nrbins(ippi),1:nrows), iret)

        if ( iret /= 0 ) then
        write(*,*) 'rdradar: FATAL ERROR(1): Error in aemetoperal2 iret= ',iret,' infile ',infile(1:7),' proc=',myproc
        call abort
        endif

        if ( metadata(26) /= nrows .or. int(metadata(25)) /= nrbins(ippi) ) then
        write(*,*) 'rdradar: FATAL ERROR(2): wrong scan dimensions nr=',metadata(26),&
        ' nc= ',metadata(25),' infile ',infile(1:7),' proc=',myproc
        call abort 
        endif

! dbzdata, vrdata, wdata now strictly in the range [0,255]

        lflag(1:nrbins(ippi),1:nrows)=.false.
        where ( dbzdata(1:nrbins(ippi),1:nrows) == missing ) lflag(1:nrbins(ippi),1:nrows)=.true.
        icc=count(lflag(1:nrbins(ippi),1:nrows))
        if ( icc > 0 ) then
        write(*,*) 'rdradar: FATAL ERROR(3) decoding dbzdata icc=',icc,' infile ',infile(1:7),' proc=',myproc
        call abort
        endif

        lflag(1:nrbins(ippi),1:nrows)=.false.
        where ( vrdata(1:nrbins(ippi),1:nrows) == missing ) lflag(1:nrbins(ippi),1:nrows)=.true.
        icc=count(lflag(1:nrbins(ippi),1:nrows))
        if ( icc > 0 ) then
        write(*,*) 'rdradar: FATAL ERROR(4) decoding vrdata icc=',icc,' infile ',infile(1:7),' proc=',myproc
        call abort 
        endif

        lflag(1:nrbins(ippi),1:nrows)=.false.
        where ( wdata(1:nrbins(ippi),1:nrows) == missing ) lflag(1:nrbins(ippi),1:nrows)=.true.
        icc=count(lflag(1:nrbins(ippi),1:nrows))
        if ( icc > 0 ) then
        write(*,*) 'rdradar: FATAL ERROR(5) decoding wdata icc=',icc,' infile ',infile(1:7),' proc=',myproc
        call abort 
        endif

! pulse width (microsecs) to discriminate short and long range scanning modes

        if ( metadata(17) >= 1. ) then
        write(*,*) 'rdradar: FATAL ERROR(6) Wrong scan type infile ',infile(1:7),' proc=',myproc
        call abort 
        endif 

        year= int(metadata(3),kind=jpim)
        month=int(metadata(4),kind=jpim)
        day=int(metadata(5),kind=jpim)
        hour=int(metadata(6),kind=jpim)
        minute=int(metadata(7),kind=jpim)
        sec=int(metadata(8),kind=jpim)
        time=minute*100+sec

        zelev=real(metadata(27),kind=jprb)

        wmoblock=int(metadata(1),kind=jpim)
        wmostat=int(metadata(2),kind=jpim)

        write(nout(myproc),'(A,I2.2,X,I4.4,A)') 'rdradar: wmoblock, wmostat radarname ',wmoblock,wmostat,trim(adjustl(radarname))

        lat0=real(metadata(9),kind=jprb)
        lon0=real(metadata(10),kind=jprb)
        altsta=real(metadata(11),kind=jprb)
        radarc=real(metadata(12),kind=jprb)
        beamwidth=real(metadata(13),kind=jprb)

        if ( metadata(14) == 255. ) then
        anheight   = 0.0_jprb
        else
        anheight   = real(metadata(14),kind=jprb)
        endif

        mfreq=real(metadata(15),kind=jprb)
        prf=real(metadata(16),kind=jprb)
        pulsew=real(metadata(17),kind=jprb)
        dbzmin=real(metadata(18),kind=jprb)
        npul=int(metadata(19),kind=jpim)
        twowayatt=real(metadata(20),kind=jprb)
        rangestep=real(metadata(21),kind=jprb)
        anglestep=real(metadata(22),kind=jprb)

        if ( abs (anglestep*nrows - 360.) > anglestep ) then
        write(*,*) 'rdradar: inconsistent parameters (1) infile ',infile(1:7),' proc=',myproc
        write(*,*) "rdradar: anglestep, nrows, anglestep*nrows - 360. ",anglestep, nrows, anglestep*nrows - 360. 
        call abort
        endif

        stoprange=real(metadata(23),kind=jprb)
        startangle=real(metadata(24),kind=jprb)

        ispindir=1
        if ( metadata(28) == 2 ) ispindir=-1

    !
    ! Sanity check (consistency within fort.*'s) 
    !

    ! generate some print out

        write(nout(myproc),'(A,I2.2,A6,I4.4,A6,F5.1,A6,F6.1,A10,I2.2,A16,F5.2,6(A6,F6.1))') &
      & 'rdradar: unit=fort.',lun-1+ippi,' time ',time,' elev ',zelev,&
      & ' PRF= ',prf,' npulses= ',npul,' psw(microsec)= ',pulsew,' C(dB)',radarc,' dbZo=',dbzmin,&
      & '  rgs=',rangestep,'  srg=',stoprange,' angs=',anglestep,' sang=',startangle

        alfaZ=real(metadata(30),kind=jprb) ! increment
        betaZ=real(metadata(29),kind=jprb) ! offset

        alfaDow=real(metadata(32),kind=jprb) ! increment
        betaDow=real(metadata(31),kind=jprb) ! offset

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

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !===>  Populate Scans, but first translate missing value indicators
    !
        lflag(1:nrbins(ippi),1:nrows)=.true.
        where ( dbzdata(1:nrbins(ippi),1:nrows) == 255 ) lflag(1:nrbins(ippi),1:nrows)=.false.
        where ( lflag(1:nrbins(ippi),1:nrows) ) dbzrad(1:nrbins(ippi),1:nrows,ippi) = alfaZ  *dbzdata(1:nrbins(ippi),1:nrows) + betaZ

    !
    ! assume PPI active by default (VrFilt)
    !
        if ( wmoblock /= 1 ) then

        radaractive(ippi,1:2)=1

        call VrFilt(vrdata(1:nrbins(ippi),1:nrows),dowrad(1:nrbins(ippi),1:nrows,ippi),nrbins(ippi),nrows,alfaDow,betaDow,ippi)

        else

        write(nout(myproc),*) 'rdradar: RUNNING ON SIMULATED OBS: No QC for DOW DATA'

        lflag=.true.
        where ( vrdata(1:nrbins(ippi),1:nrows) == 255  ) lflag(1:nrbins(ippi),1:nrows)=.false.
        where ( lflag(1:nrbins(ippi),1:nrows) ) dowrad(1:nrbins(ippi),1:nrows,ippi) = alfaDow*vrdata(1:nrbins(ippi),1:nrows)  + betaDow

        radaractive(ippi,1:2)=1

        endif

    !
    !===>  Navigate radar data
    !

      do jrow=1,nrows
      do icol=1,ncols
 
        ds = rangestep * (icol - 0.5) + stoprange                  ! range (m)
        dfi = ispindir * anglestep * ( jrow - 0.5) + startangle    ! degrees

        mindbz=radarsensib + 20.0*log10(ds/1000.) + radaratte*ds/1000.

        if ( dbzrad(icol,jrow,ippi) /= missing ) &
        &    dbzrad(icol,jrow,ippi)=max(dbzrad(icol,jrow,ippi),mindbz)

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
      write(nout(myproc),'(A)')  'rdradar: WARNING ZLATLIM not satisfied'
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

        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)') 'rdradar: Model Area Dimensions  (FG) : imn, imx ',imn, imx,' idim ',idim
        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)') 'rdradar:                             : jmn, jmx ',jmn, jmx,' jdim ',jdim

        if ( fdim < 80 ) then
        fdim=96
        else if ( fdim < 100 ) then
        fdim=120
        else
        write(*,*) 'rdradar: fdim ? infile=',infile(1:7),' proc=',myproc 
        call abort
        endif

        if ( fdim .gt. mxfldalgxdim ) then
        write(*,*) 'rdradar: fdim > mxfldalgxdim proc=',myproc
        call abort 
        endif

        yl_obs0_coord%lat=lat0*zd2r
        yl_obs0_coord%lon=lon0*zd2r
        yl_obs_coord=angle_domain(yl_obs0_coord,RPI,"-+","R")

        IF ( abs(yl_obs_coord%lat - z_origin_lat_in_rad) > zlatlim ) THEN
        write(nout(myproc),*)  'rdradar: WARNING ZLATLIM not satisfied for lat0,lon0'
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

        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)')  'rdradar: Model Area Dimensions : imn, imx = ',imn, imx,' idim= ',idim
        write(nout(myproc),'(A,I4.4,X,I4.4,A,I4.4)')  'rdradar:                       : jmn, jmx = ',jmn, jmx,' jdim= ',jdim
        write(nout(myproc),'(A,2(I4.4,X),A,2(F8.2,X))') 'rdradar:                         ic,  jc  = ',ic,jc,' xic, yjc=',xic,yjc
        write(nout(myproc),'(A,I4.4,I4.4)' )          'rdradar:                         centre   =',ic-imn+1,jc-jmn+1  
!
!! Do not proceed further if data does not meet requirements
!
!!!!!!        if ( any(radaractive(1:nppis) == 0 ) ) return 

        call InitializeRadarVolume(idim,jdim,nppis)

!! Super-obbing ( for simulated obs this super-obing is meaningless )
!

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
	       write (*,*) 'rdradar: ii or jj out of range infile=',infile(1:7),' proc=',myproc
	       call abort 
	       endif
 
	       dist=(ii -xtrlon(icol,jrow,ippi))**2 + (jj - xtrlat(icol,jrow,ippi))**2

	       w=0.

! GP more than one model cell away from radar disk will not be populated
	       if ( dist >= 1.0_jprb ) cycle 

	       ldiskmask(ii-imn+1,jj-jmn+1,ippi)=.TRUE.
	       w=sqrt(1.0_jprb-dist)

! for simulated obs, THREF is required 
	       if ( dbzrad(icol,jrow,ippi) /= missing .or. wmoblock == 1 ) then
! work in Z, not in dBZ
! work (ii-imn+1,jj-jmn+1,2)=work (ii-imn+1,jj-jmn+1,2) + w * dbzrad(icol,jrow,ippi)
! work (ii-imn+1,jj-jmn+1,1)=work (ii-imn+1,jj-jmn+1,1) + w * mindbz

	       work (ii-imn+1,jj-jmn+1,2)=work (ii-imn+1,jj-jmn+1,2) + w * 10.0_JPRB ** (dbzrad(icol,jrow,ippi)/10.0_JPRB)
	       work (ii-imn+1,jj-jmn+1,1)=work (ii-imn+1,jj-jmn+1,1) + w * 10.0_JPRB ** (mindbz/10.0_JPRB)
	       work2(ii-imn+1,jj-jmn+1,2)=work2(ii-imn+1,jj-jmn+1,2) + w
	       endif

	       if ( dowrad(icol,jrow,ippi) /= missing ) then
	       work (ii-imn+1,jj-jmn+1,3)=work (ii-imn+1,jj-jmn+1,3) + w * dowrad(icol,jrow,ippi)
	       work2(ii-imn+1,jj-jmn+1,3)=work2(ii-imn+1,jj-jmn+1,3) + w
	       endif

	       enddo
	       enddo

	       where ( work2(:,:,2) > 0. ) OBSREFSCAN(:,:,ippi)=work(:,:,2)/work2(:,:,2)
	       where ( work2(:,:,2) > 0. ) THREF(:,:,ippi)=work(:,:,1)/work2(:,:,2)
	       where ( work2(:,:,3) > 0. ) OBSDOWSCAN(:,:,ippi)=work(:,:,3)/work2(:,:,3)
!
!! Smooth Obs ? . Define some parameters for a low-pass filter to be applied later, eventually. 
!
	       jj=jc-jmn+1

	       do ix=imn,ic
	       ii=ix-imn+1
	       if ( ldiskmask(ii,jj,ippi) ) exit
	       enddo
	       leftm=ii-1

	       do ix=imx,ic,-1
	       ii=ix-imn+1
	       if ( ldiskmask(ii,jj,ippi) ) exit
	       enddo
	       rightm=idim-ii

	       ii=ic-imn+1

	       do jy=jmn,jc
	       jj=jy-jmn+1
	       if ( ldiskmask(ii,jj,ippi) ) exit
	       enddo
	       bottm=jj-1

	       do jy=jmx,jc,-1
	       jj=jy-jmn+1
	       if ( ldiskmask(ii,jj,ippi) ) exit
	       enddo
	       upm=jdim-jj

	       write(nout(myproc),'(A,4(I4.4,X),A,I4.4)') &
 	      'rdradar: (leftm, rightm) (bottm, upm) : ',leftm,rightm,bottm,upm,' FilterMaxLength ',min0(leftm,rightm,bottm,upm)

! Simulated Obs
! WARNING: No check on domains ( from which simulated obs are obtained, on which model experiment is run ) is done

           IF ( wmoblock == 1 ) THEN

           OBSREFSCAN(:,:,ippi)=missing
           OBSDOWSCAN(:,:,ippi)=missing

           where ( dbzrad(1:idim,1:jdim,ippi) /= missing ) OBSREFSCAN(1:idim,1:jdim,ippi)=10.0_JPRB ** (dbzrad(1:idim,1:jdim,ippi)/10.0_JPRB)
           where ( dowrad(1:idim,1:jdim,ippi) /= missing ) OBSDOWSCAN(1:idim,1:jdim,ippi)=dowrad(1:idim,1:jdim,ippi)

           ENDIF

! change of sign for doppler winds
       lradarmask=.FALSE.
       where ( OBSDOWSCAN(:,:,ippi) /= missing ) 
       OBSDOWSCAN(:,:,ippi)=-OBSDOWSCAN(:,:,ippi)
       lradarmask=.TRUE.
       end where
!
!! DATA Stats Print-Out
!
       ndis=count(ldiskmask(:,:,ippi))
       ntot=count(OBSREFSCAN(:,:,ippi) /= missing)
       ncsk=count(OBSREFSCAN(:,:,ippi) <= THREF(:,:,ippi) .AND. ldiskmask(:,:,ippi))
       ndow=count(lradarmask)

       write(nout(myproc),*) 'rdradar: Number GP covered by radar with scan=',ippi,' is ',ndis
       write(nout(myproc),*) 'rdradar: Number GP with REF data         scan=',ippi,' is ',ntot
       if ( ndis /= ntot ) write(nout(myproc),*) 'rdradar: WARNING: GP with REF data /= GP covered by radar ',ntot,ndis,' ¿missing REF data?'
       write(nout(myproc),*) 'rdradar: Number CSK GP (i.e. REF <= THREF) scan=',ippi,' is ',ncsk,' %CSK = ',100.0_JPRB*ncsk/ndis
       write(nout(myproc),*) 'rdradar: Number RAIN GP (i.e. REF > THREF) scan=',ippi,' is ',ndis-ncsk,' %RAIN =',100.0_JPRB*(ndis-ncsk)/ndis
       write(nout(myproc),*) 'rdradar: Number GP with DOW data         scan=',ippi,' is ',ndow,' %DOW =',100.0_JPRB*ndow/ndis
       if ( ndis-ncsk /= ndow ) &
       & write(nout(myproc),*) 'rdradar: WARNING: GP with RAIN /= GP with DOW ',ndis-ncsk,ndow,' ¿missing and/or QC DOW data?'

!! Fill-in reflectivity calibration. Important to correct for bias with model equivalents
!
       call CalRef(OBSREFSCAN(1:idim,1:jdim,ippi),ldiskmask(1:idim,1:jdim,ippi),idim*jdim,'OBSREFSCAN',ippi,.TRUE.)
       call CalRef(THREF(1:idim,1:jdim,ippi),ldiskmask(1:idim,1:jdim,ippi),idim*jdim,'THREF',ippi,.TRUE.)
       call CalRef(OBSDOWSCAN(1:idim,1:jdim,ippi),lradarmask(1:idim,1:jdim),idim*jdim,'OBSDOWSCAN',ippi,.TRUE.)

! ON SCANS
       enddo

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!
!! Model Equivalents
!
       call InitializeModelFields(idim,jdim,lhydro)

! calculations needed for ObOp

       do i=1,idim
       do j=1,jdim

       ii=imn+i-1
       jj=jmn+j-1
!
! compute LAT/LON
!
       if ( ii < zx1 .or. ii > zx2 .or. jj  < zy1 .or. jj >  zy2 ) then
       write(*,*) 'rdradar: LAT/LONGP out of domain? (2) infile=',infile(1:7),' proc=',myproc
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
       write(*,*) 'rdradar: radarele for ',l,' missing ? infile=',infile(1:7),' proc=',myproc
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

      END SUBROUTINE rdradar
