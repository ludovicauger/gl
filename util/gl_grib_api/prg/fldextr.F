      PROGRAM fldextr
c
c     Extract data from different data sources 
c     for verification
c    
c     Modified from HIRVDA code
c
c     Ulf Andrae, SMHI, 2005 - 2014
c
c     Added the possibility of reading several files
c     fort.10 fort.11 fort.12 etc are handled if they exist
c     However they must have the same geometry. The multi-level
c     data must be in fort.10
c
c     Recommended use for Hirlam:
c     fort.10    model level data (history file)
c     fort.11    md-file from postprocessing 
c
c
      use glkind, only: jpim,jprb
      use konstants,        only : pi,gravit,tlapse,refpres,
     x                             ini_constants
      use typez,            only : geometry,grib_api_key
      use rotations,        only : rotate_winds,do_prepare_rotation,
     x                             rotate_a_field,rp_lat,rp_lon,
     x                             clear_rotation
      use grib_api_list,    only : glist,lgribprint,clear_grib_api_head
      use namelist_control, only : printlev,polster_projlat,
     x                             input_format,
     x                             rmisval
#ifdef ALADIN
      use spectral,         only : clear_spectral
#endif

      implicit none

      real(kind=jprb),    parameter :: err_ind = -99._jprb
      integer(kind=jpim), parameter :: version_flag = 4
      integer(kind=jpim), parameter :: maxsvar      = 20
      integer(kind=jpim), parameter :: n_dim_s      = 20000
      integer(kind=jpim), parameter :: n_dim_t      = 2000

      logical :: useful_sv(maxsvar)

      real(kind=jprb), allocatable :: wvar(:)

      character(len=6)   :: desc(maxsvar)
      integer(kind=jpim) :: acct(maxsvar)
      character(len=40 ) :: cformat

      real(kind=jprb), allocatable ::
     x      fis(:,:),
     x       ps(:,:),
     x       ts(:,:),
     x     ts_t(:,:),
     x      t2m(:,:),
     x     td2m(:,:),
     x      q2m(:,:),
     x     u10m(:,:),
     x     v10m(:,:),
     x   accprt(:,:),
     x     pmsl(:,:),
     x   ntotal(:,:),
     x      vis(:,:),
     x     rh2m(:,:),
     x       qs(:,:),
     x       sn(:,:),
     $     tmin(:,:),
     $     tmax(:,:),
     $     gust(:,:),
     $     gus6(:,:),
     $     wmax(:,:),

     x        t(:,:,:),
     x       td(:,:,:),
     x        q(:,:,:),
     x       rh(:,:,:),
     x        u(:,:,:),
     x        v(:,:,:),
     x       ph(:,:,:),
     x       pf(:,:,:)
c
      real(kind=jprb), allocatable :: afull(:),bfull(:),
     x                     ahalf(:),bhalf(:)
c
      integer(kind=jpim) :: lunarc, lunin=9, lun,gid
      logical lhave_rh,lfile, lmaxmin
c
      integer(kind=jpim) n_s,n_s_inside,n_v_useful
      integer(kind=jpim)     stnr_s(n_dim_s)
      real(kind=jprb)         lat_s(n_dim_s),
     x             lon_s(n_dim_s),
     x          height_s(n_dim_s)
      logical   inside_s(n_dim_s)
c
      integer(kind=jpim) n_t,n_t_inside
      character*20 nam_t(n_dim_t)
      integer(kind=jpim)     stnr_t(n_dim_t)
      real(kind=jprb)         lat_t(n_dim_t),
     x             lon_t(n_dim_t)
      logical   inside_t(n_dim_t)
c
      real(kind=jprb), target :: allvar(maxsvar,n_dim_s)

      real(kind=jprb), pointer ::
     x         nn_s(:),
     x         dd_s(:),
     x         ff_s(:),
     x         tt_s(:),
     x         rh_s(:),
     x         qq_s(:),
     x         pp_s(:),
     x         fi_s(:),
     x         td_s(:),
     x         rr_s(:),
     x         tx_s(:),
     x         tm_s(:),
     x         gu_s(:),
     x         g6_s(:),
     x         wx_s(:),
     x         vis_s(:)
c
c
      integer(kind=jpim), parameter :: nlev_t_max = 15

c
      real(kind=jprb), ALLOCATABLE ::
     x     fip(:,:,:),
     x     ttp(:,:,:),
     x     tdp(:,:,:),
     x     qqp(:,:,:),
     x     rhp(:,:,:),
     x     uup(:,:,:),
     x     vvp(:,:,:),
     x     fi_t(:,:),
     x     tt_t(:,:),
     x     td_t(:,:),
     x     rh_t(:,:),
     x     qq_t(:,:),
     x     uu_t(:,:),
     x     vv_t(:,:),
     x     dd_t(:,:),
     x     ff_t(:,:),
     x  u_reg_t(:,:),
     x  v_reg_t(:,:),
     x    fis_t(:)
c
      real(kind=jprb)     pmsl_s(n_dim_s),
     x          t2m_s(n_dim_s),
     x         td2m_s(n_dim_s),
     x          q2m_s(n_dim_s),
     x         rh2m_s(n_dim_s),
     x         u10m_s(n_dim_s),
     x         v10m_s(n_dim_s),
     x       ntotal_s(n_dim_s),
     x       accprt_s(n_dim_s),
     x     u10m_reg_s(n_dim_s),
     x     v10m_reg_s(n_dim_s),
     x    prec_up_max(n_dim_s),
     x    prec_up_min(n_dim_s),
     x    w10m_up_max(n_dim_s),
     x    w10m_up_min(n_dim_s),
     x     t2m_up_max(n_dim_s),
     x     t2m_up_min(n_dim_s)
c

      integer(kind=jpim) j,jlev,k,kk,nlev_first,nfile
c
      character*100 filnam
      character*7 filex
c
      real(kind=jprb) zdd

      LOGICAL, ALLOCATABLE :: mask(:,:)
      LOGICAL :: found_any_plev = .FALSE.
      LOGICAL :: found_any_mlev = .FALSE.
      LOGICAL :: first_file     = .TRUE.
      LOGICAL :: do_temp        = .TRUE.

      TYPE(geometry)     :: modgeo,syngeo,temgeo
      TYPE(grib_api_key) :: key

#ifdef ALADIN
      LOGICAL :: found_lsm      = .FALSE.
      CHARACTER(LEN=7)   :: cunit   = 'fort.10'
#endif

c-------------------------------------------------------------------------------
c
c     Namelist
c

      LOGICAL            :: lmrgp   = .false.
      LOGICAL            :: laladin = .false.
      LOGICAL            :: lnamex  = .false.
      LOGICAL            :: lhcorr  = .false.
      CHARACTER(LEN=50)  :: exp   = 'EXP'
      CHARACTER(LEN=10)  :: cdate = 'YYYYMMDDHH'
      CHARACTER(LEN=20)  :: fldname = 'fldextr.dat'
      CHARACTER(LEN=3)   :: cff     = ''
      real(kind=jprb)               :: pres_t(nlev_t_max)
      real(kind=jprb)               :: land_limit
      INTEGER(KIND=jpim)            :: nlev_t
      INTEGER(KIND=jpim)            :: toplev
      INTEGER(KIND=jpim)            :: model
      INTEGER(KIND=jpim)            :: scan_radius
      INTEGER(KIND=jpim)            :: search_radius

      ! model choices
      !-1,0 = HIRLAM 
      ! 1 = ALADIN/ALARO
      ! 3 = AROME 
      ! 5 = IFS
      ! 6 = LAPS
      INTEGER(KIND=jpim)            :: iexclude
c
      namelist/namfld/laladin,exp,nlev_t,pres_t,
     c                model,iexclude,land_limit,lmrgp,
     c                scan_radius,polster_projlat,lhcorr,
     c                search_radius,input_format,toplev

c-------------------------------------------------------------------------------
#ifdef ALADIN
c     Make sure Dr Hook does not call MPI init
      call c_drhook_not_mpi()
#endif

      call ini_constants
c
c     Define default output pressure levels
c
      lhave_rh=.false.

      nlev_t = 5
      toplev = 1
      pres_t = 0._jprb
      pres_t(1) = 850._jprb
      pres_t(2) = 700._jprb
      pres_t(3) = 500._jprb
      pres_t(4) = 300._jprb
      pres_t(5) = 200._jprb

      land_limit = 0.01_jprb

      model     = 0
      iexclude  = 10
c
      printlev = 0
      polster_projlat = 60._jprb
c
      scan_radius   = 5
      search_radius = 0
      lmaxmin       = .false.
      input_format  = 'FA'

      rmisval = err_ind
c
      inquire(file=fldname,exist=lnamex)
c
      if (lnamex) then
         open(3,file=fldname)
         read(3,namfld)
         write(6,namfld)
         close(3)
      endif

      if ( search_radius .gt. 0 ) then
         lmaxmin = .true.
         do_temp = .false.
      end if

      IF ( laladin ) model = 1

      SELECT CASE(model)

      CASE(-1,0)
         WRITE(6,*)'You are running any HIRLAM'
      CASE(1)
         WRITE(6,*)'You are running ALADIN/ALARO'
      CASE(3)
         WRITE(6,*)'You are running AROME'
      CASE(5)
         WRITE(6,*)'You are running IFS'
      CASE(6)
         WRITE(6,*)'You are running LAPS'
      CASE DEFAULT
        WRITE(6,*)'No such model implemented'
        CALL abort
      END SELECT 
c
c
c     Input data is always GRIB unless we run HARMONIE
      IF ( model /= 1 .AND. model /= 3 ) input_format ='GRIB'
c
c
c-------------------------------------------------------------------------------
c
c     Initialization of saturation pressure tables
c
      call tabdef
c
c-------------------------------------------------------------------------------
c
c     Open allocate and read model state file
c     One or more
c

      nfile = 0
      FILE_LOOP : DO 
      gid = -1 

      nfile = nfile + 1
      lunin = lunin + 1
      lunarc = lunin
      write(filex,'(a5,i2.2)')'fort.',lunarc
      write(6,*)' Trying next file: filex,lunarc ',filex,lunarc
      inquire(file=filex,exist=lfile)
      if(.not.lfile) then
         if(lunarc == 10) then
            write(6,*)' NO FILE SPECIFIED: ABORT '
            call abort
         end if

         write(6,*)' No more files, continue'
         EXIT FILE_LOOP

      end if

      SELECT CASE(model) 
      CASE(-1,0,5)

         ! HIRLAM/ECMWF

         lgribprint = .FALSE.
         call gropen(gid,filex)

         if(first_file) then
            modgeo = glist(gid)%geo
            key = glist(gid)%key(2)
         end if


#ifdef ALADIN
      CASE(1,3)

         ! ALADIN/ALARO/AROME

         WRITE(cunit(6:7),'(I2.2)')lunarc
         lgribprint = .FALSE.
         CALL aopen(gid,cunit)
         modgeo = glist(gid)%geo

         IF ( first_file ) THEN
           key = glist(gid)%key(1)
           nlev_first = modgeo%nlev
         ENDIF

         IF (TRIM(input_format) =='FA') THEN
            !
            ! Use only the inner part of the model
            ! and to match with the surfex file.
            !
            modgeo%nlon = modgeo%nlon - modgeo%nlon_e 
            modgeo%nlat = modgeo%nlat - modgeo%nlat_e 
         ENDIF
         modgeo%nlev = nlev_first

#endif

      CASE(6)

         ! LAPS

         lunarc = 10
         lgribprint = .FALSE.
         call gropen(lunarc,'fort.10')

         modgeo = glist(gid)%geo
         key    = glist(gid)%key(2)

      END SELECT

      CALL print_geo(modgeo)

      IF (first_file) THEN

         ALLOCATE(
     x     ahalf(modgeo%nlev+1),
     x     bhalf(modgeo%nlev+1),
     x     afull(modgeo%nlev  ),
     x     bfull(modgeo%nlev  )
     x   )
 
         ahalf = glist(gid)%ahalf
         bhalf = glist(gid)%bhalf
         afull = glist(gid)%afull
         bfull = glist(gid)%bfull

        IF ( toplev < 0 ) THEN
c
c        Check that geopotential has a monotonic increase
c
         do jlev=1,nlev_t-1
          if ( pres_t(jlev) < pres_t(jlev+1) ) then
           write(6,*)'Please give pressure as a monotonic list'
           write(6,*)pres_t(1:nlev_t)
           call abort
          endif
         end do
        
         DO jlev=modgeo%nlev,1,-1
          zdd = ahalf(jlev) + bhalf(jlev) * refpres
          IF ( 100._JPRB*pres_t(nlev_t) > zdd ) THEN
            toplev = jlev - 1
            EXIT
          ENDIF
         ENDDO

         WRITE(6,*)'TOPLEV is',toplev
         
        ENDIF

         ALLOCATE(
     x     mask(modgeo%nlon,modgeo%nlat),
     x      fis(modgeo%nlon,modgeo%nlat),
     x       ps(modgeo%nlon,modgeo%nlat),
     x        t(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),
     x       td(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),
     x        q(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),
     x       rh(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),
     x        u(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),
     x        v(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),
     x      fip(modgeo%nlon,modgeo%nlat,nlev_t),
     x      ttp(modgeo%nlon,modgeo%nlat,nlev_t),
     x      tdp(modgeo%nlon,modgeo%nlat,nlev_t),
     x      rhp(modgeo%nlon,modgeo%nlat,nlev_t),
     x      uup(modgeo%nlon,modgeo%nlat,nlev_t),
     x      vvp(modgeo%nlon,modgeo%nlat,nlev_t),
     x      qqp(modgeo%nlon,modgeo%nlat,nlev_t),
     x       ts(modgeo%nlon,modgeo%nlat),
     x     ts_t(modgeo%nlon,modgeo%nlat),
     x      t2m(modgeo%nlon,modgeo%nlat),
     x     td2m(modgeo%nlon,modgeo%nlat),
     x      q2m(modgeo%nlon,modgeo%nlat),
     x     u10m(modgeo%nlon,modgeo%nlat),
     x     v10m(modgeo%nlon,modgeo%nlat),
     x   accprt(modgeo%nlon,modgeo%nlat),
     x     pmsl(modgeo%nlon,modgeo%nlat),
     x   ntotal(modgeo%nlon,modgeo%nlat),
     x      vis(modgeo%nlon,modgeo%nlat),
     x     rh2m(modgeo%nlon,modgeo%nlat),
     x       qs(modgeo%nlon,modgeo%nlat),
     x       sn(modgeo%nlon,modgeo%nlat),
     $     tmin(modgeo%nlon,modgeo%nlat),
     $     tmax(modgeo%nlon,modgeo%nlat),
     $     gust(modgeo%nlon,modgeo%nlat),
     $     gus6(modgeo%nlon,modgeo%nlat),
     $     wmax(modgeo%nlon,modgeo%nlat))


      !
      ! Init some fields
      !

        ps = err_ind
      pmsl = err_ind
       q2m = err_ind
      rh2m = err_ind
       t2m = err_ind
      td2m = err_ind
       fis = err_ind
       vis = err_ind
        rh = err_ind
         q = err_ind
         t = err_ind
         u = err_ind
         v = err_ind
        ts = err_ind 
      ts_t = err_ind 
      u10m = err_ind
      v10m = err_ind
      accprt = err_ind
      ntotal = err_ind
      tmin = err_ind
      tmax = err_ind
      gust = err_ind
      gus6 = err_ind
      wmax = err_ind

      mask = .TRUE.

      end if    ! End of first_file
      !
      ! Read model fields
      !

      SELECT CASE(model)

#ifdef ALADIN
      CASE(1,3)

         call getfa(modgeo%nlev,modgeo%nlon,modgeo%nlat,
     x            fis,ps,t,q,u,v,ts,
     x            t2m,rh2m,u10m,v10m,gus6,accprt,
     x            vis,tmin,tmax,pmsl,
     x            ntotal,mask,land_limit,
     x            fip,ttp,qqp,rhp,uup,vvp,
     x            pres_t(1:nlev_t),nlev_t,
     x            key,
     x            afull,bfull,ahalf,bhalf,
     x            err_ind,found_lsm,
     x            gid,(model==3),
     x            found_any_plev,found_any_mlev,nfile)

         ts_t = ts
         first_file=.FALSE.

#endif
      CASE(-1,0)
         CALL getgrb_any(gid,modgeo%nlev,modgeo%nlon,modgeo%nlat, 
     x                   toplev,
     x                   fis,ps,pmsl,
     x                   ts,ts_t,t2m,q2m,rh2m,
     x                   u10m,v10m,           
     x                   accprt,ntotal,vis,
     $                   tmin,
     $                   tmax,
     $                   gust,
     $                   gus6,wmax,
     x                   mask,land_limit,
     x                   t,q,u,v,           
     x                   fip,ttp,qqp,rhp,uup,vvp,  
     x                   pres_t(1:nlev_t),nlev_t,   
     x                   err_ind,
     x                   found_any_plev,found_any_mlev)

       IF(first_file ) then

         IF ( found_any_plev ) THEN
          IF(ALL( ABS( rh2m - err_ind) < 1.e-6_jprb) ) THEN
             write(6,*)'p-file does not have rh2m!!!'
          endif
          IF(ALL( ABS( rhp - err_ind) < 1.e-6_jprb) ) THEN
             write(6,*)'p-file does not have rhp!!!'
          endif
          IF(ALL( ABS( t2m - err_ind) < 1.e-6_jprb) ) THEN
             write(6,*)'p-file does not have t2m!!!'
          endif
          call q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,td2m,t2m,q2m,rh2m,
     x      afull,bfull,
     x      modgeo%nlon,modgeo%nlat,nlev_t,1,found_any_plev)
        ELSE
          call q2td2rh(pres_t,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,
     x      afull,bfull,
     x      modgeo%nlon,modgeo%nlat,modgeo%nlev,toplev,
     x      found_any_plev)
        ENDIF

        lhave_rh=.true.

       ENDIF

       first_file=.false.

#ifdef FIXME
      CASE(6)

         CALL getgrblaps(lunarc,modgeo%nlon,modgeo%nlat, 
     x                   fis,ps,pmsl,
     x                   ts,ts_t,t2m,q2m,rh2m,
     x                   u10m,v10m,           
     x                   accprt,ntotal,vis,
     x                   tmin,
     x                   tmax,
     x                   gust,
     x                   gus6,wmax,
     x                   mask,land_limit,
     x                   fip,ttp,qqp,rhp,uup,vvp,  
     x                   pres_t(1:nlev_t),nlev_t,   
     x                   err_ind,
     x                   found_any_plev,found_any_mlev)

         write(6,*) 'found_any_plev,found_any_mlev ',
     x         found_any_plev,found_any_mlev,first_file


         call q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,td2m,t2m,q2m,rh2m,
     x                afull,bfull,modgeo%nlon,modgeo%nlat,
     x                nlev_t,toplev,found_any_plev)

         lhave_rh=.true.
#endif

      CASE(5)
 
         call getgrbec(gid,modgeo%nlev,toplev,
     x            modgeo%nlon,modgeo%nlat,
     x            fis,ps,t,q,u,v,ts,
     x            t2m,td2m,rh2m,u10m,v10m,accprt,tmin,tmax,
     x            gust,gus6,sn,pmsl,ntotal,mask,land_limit,
     x            fip,ttp,qqp,rhp,uup,vvp,  
     x            pres_t(1:nlev_t),nlev_t,err_ind,
     x            found_any_plev,found_any_mlev)

         first_file = .FALSE.
      
      END SELECT

      CALL clear_grib_api_head(glist(gid))

      END DO FILE_LOOP

      IF ( ALL(ABS(fis-err_ind) < 1.e-6_jprb) ) THEN
        WRITE(6,*)'Orography missing, abort'   
        CALL abort
      ENDIF
      IF ( ALL(ABS(ps-err_ind) < 1.e-6_jprb) .AND. .NOT. lmaxmin) THEN
        WRITE(6,*)'Surface pressure missing, abort'   
        CALL abort
      ENDIF

c
#ifdef ALADIN
      IF ( input_format == 'FA' ) CALL clear_spectral
#endif
c
c-------------------------------------------------------------------------------
c
      SELECT CASE(model)
c Recalculate q-related variables for HARMONIE
      CASE(1,3)
       IF ( found_any_plev ) THEN
          IF ( ANY(ABS(ttp-err_ind) < 1.e-6) ) THEN
            WRITE(6,*)'Missing p-level data in input, adjust namelist'     
            CALL abort
          ENDIF
          call q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,td2m,t2m,q2m,rh2m,
     x      afull,bfull,
     x      modgeo%nlon,modgeo%nlat,nlev_t,toplev,found_any_plev)
       ELSE
          call q2td2rh(pres_t,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,
     x      afull,bfull,
     x      modgeo%nlon,modgeo%nlat,modgeo%nlev,toplev,found_any_plev)
       ENDIF

       lhave_rh=.true.

      CASE(5)
c Special ECMWF treatment

       IF (ANY(ABS(ts-err_ind)>1.e-6_JPRB)) ts_t = ts

       IF (ALL(ABS(accprt-err_ind)>1.e-6_JPRB))
     x accprt(:,:) = accprt(:,:)*1000._jprb

       IF ( found_any_plev ) THEN
          IF(ALL( ABS( rhp - err_ind) < 1.e-6_jprb) ) THEN
             WRITE(6,*)'p-file does not have rhp!!!'
          ENDIF
          call q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,td2m,t2m,q2m,rh2m,
     x      afull,bfull,
     x      modgeo%nlon,modgeo%nlat,nlev_t,1,found_any_plev)
       ELSE
          call q2td2rh(pres_t,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,
     x      afull,bfull,
     x      modgeo%nlon,modgeo%nlat,modgeo%nlev,toplev,
     x      found_any_plev)
       ENDIF

       lhave_rh=.true.

      END SELECT
c
c-------------------------------------------------------------------------------
c
c read SYNOP station list (synop.list)
c
      lun = 20
c
      call rdsynoplist(lun,n_dim_s,n_s,
     x                 stnr_s,lat_s,lon_s,height_s)

      syngeo%gridtype   = 'regular_ll'
      syngeo%nlon       = n_s
      syngeo%nlat       = 1
      syngeo%arakawa    = 'A'

c
c-------------------------------------------------------------------------------
c
c read TEMP station list (temp.list)
c
      lun = 20
c
      call rdtemplist(lun,n_dim_t,n_t,
     x            nam_t,stnr_t,lat_t,lon_t)

      temgeo%gridtype   = 'regular_ll'
      temgeo%nlon       = n_t
      temgeo%nlat       = 1
      temgeo%arakawa    = 'A'

c
c-------------------------------------------------------------------------------
c
c default (missing) values in output data arrays
c

c
c     Set output array to missing value indicator
c

      allvar(:,:) = err_ind

      j=1
      fi_s => allvar(j,:) 
      desc(j) = 'FI'
      acct(j) = 0

      j=j+1
      nn_s => allvar(j,:) 
      desc(j) = 'NN'
      acct(j) = 0

      j=j+1
      dd_s => allvar(j,:)
      desc(j) = 'DD'
      acct(j) = 0

      j=j+1
      ff_s => allvar(j,:)
      desc(j) = 'FF'
      acct(j) = 0

      j=j+1
      tt_s => allvar(j,:) 
      desc(j) = 'TT'
      acct(j) = 0

      j=j+1
      rh_s => allvar(j,:) 
      desc(j) = 'RH'
      acct(j) = 0

      j=j+1
      pp_s => allvar(j,:)
      desc(j) = 'PS'
      acct(j) = 0

      j=j+1
      rr_s => allvar(j,:)
      desc(j) = 'PE'
      acct(j) = key%endstep

      j=j+1
      qq_s => allvar(j,:) 
      desc(j) = 'QQ'
      acct(j) = 0

      j=j+1
      vis_s => allvar(j,:)
      desc(j) = 'VI'
      acct(j) = 0

      j=j+1
      td_s => allvar(j,:)
      desc(j) = 'TD'
      acct(j) = 0

      j=j+1
      tx_s => allvar(j,:)
      desc(j) = 'TX'
      acct(j) = 0

      j=j+1
      tm_s => allvar(j,:)
      desc(j) = 'TN'
      acct(j) = 0

      j=j+1
      gu_s => allvar(j,:)
      desc(j) = 'GG'
      acct(j) = 0

      j=j+1
      g6_s => allvar(j,:)
      desc(j) = 'GX'
      acct(j) = 0

      j=j+1
      wx_s =>  allvar(j,:)
      desc(j) = 'WX'
      acct(j) = 0


      t2m_up_max = err_ind
      t2m_up_min = err_ind
      w10m_up_max = err_ind
      w10m_up_min = err_ind
      prec_up_max = err_ind
      prec_up_min = err_ind
 
      pmsl_s   = err_ind
      ntotal_s = err_ind
      q2m_s    = err_ind
      td2m_s   = err_ind
      t2m_s    = err_ind
      rh2m_s   = err_ind
      u10m_s   = err_ind
      v10m_s   = err_ind

c

c
      ALLOCATE(fis_t(n_dim_t),
     x         fi_t(n_dim_t,nlev_t),
     x         tt_t(n_dim_t,nlev_t),
     x         td_t(n_dim_t,nlev_t),
     x         qq_t(n_dim_t,nlev_t),
     x         rh_t(n_dim_t,nlev_t),
     x         dd_t(n_dim_t,nlev_t),
     x         ff_t(n_dim_t,nlev_t),
     x         uu_t(n_dim_t,nlev_t),
     x         vv_t(n_dim_t,nlev_t),
     x      u_reg_t(n_dim_t,nlev_t),
     x      v_reg_t(n_dim_t,nlev_t))

      fi_t = err_ind 
      fis_t = err_ind 
      tt_t = err_ind 
      td_t = err_ind 
      qq_t = err_ind 
      rh_t = err_ind 
      uu_t = err_ind 
      vv_t = err_ind 
      dd_t = err_ind 
      ff_t = err_ind 
c
c-------------------------------------------------------------------------------
C     
C     Rotations

      IF (modgeo%arakawa /= temgeo%arakawa) THEN

         do jlev=toplev,modgeo%nlev
            CALL restag(u(:,:,jlev),
     x           modgeo%nlon,modgeo%nlat,
     x           modgeo%arakawa,
     x           temgeo%arakawa,'u')
            
            CALL restag(v(:,:,jlev),
     x           modgeo%nlon,modgeo%nlat,
     x           modgeo%arakawa,
     x           temgeo%arakawa,'v')
         end do

      ENDIF
c-------------------------------------------------------------------------------
c Calculate mean sea level pressure and 2 meter relative humidity
c
      IF ( ALL( ABS( pmsl - err_ind) < 1.e-6_jprb) .AND.
     +     ALL( ABS( ps   - err_ind) > 1.e-6_jprb) ) THEN

         call pmslcom(ps,fis,t2m,pmsl,
     +        modgeo%nlon,modgeo%nlat)

         ALLOCATE(ph(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev+1))
         ALLOCATE(pf(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev))

         ph(:,:,modgeo%nlev+1) = ps
         DO j=modgeo%nlev,toplev,-1
           ph(:,:,j) = ahalf(j) + bhalf(j) * ps
           pf(:,:,j) = afull(j) + bfull(j) * ps
         ENDDO

         call mslphor(modgeo%nlon,modgeo%nlat,modgeo%nlev,
     +                toplev,
     +                fis,pf,ph,t,q,pmsl)

         DEALLOCATE(pf,ph)

      ENDIF

      IF ( ALL( ABS( q2m - err_ind) < 1.e-6_jprb) .AND.
     +     ALL( ABS( ps  - err_ind) > 1.e-6_jprb)      )then 
        call rh2m_to_q2m(t2m,q2m,ps,rh2m,
     +                 modgeo%nlon,modgeo%nlat)
      endif

      IF ( ALL( ABS( rh2m - err_ind) < 1.e-6_jprb) )then
        call relhum2m(ts,t2m,q2m,ps,rh2m,
     x                modgeo%nlon,modgeo%nlat)
      endif

c 
c-------------------------------------------------------------------------------
c
c horizontal interpolation for SYNOP stations
c
      t2m_up_max  = err_ind
      t2m_up_min  = err_ind
      w10m_up_max = err_ind
      w10m_up_min = err_ind
      prec_up_max = err_ind
      prec_up_min = err_ind

      call horint_s(modgeo%nlon,modgeo%nlat,
     x              pmsl,ntotal,vis,q2m,td2m,
     x              t2m,rh2m,u10m,v10m,accprt,
     x              fis,mask,
     $                   tmin,
     $                   tmax,
     $                   gust,
     $                   gus6,wmax,
     x              n_dim_s,n_s,
     x              lat_s,lon_s,
     x              inside_s,
     x              pmsl_s,ntotal_s,vis_s,q2m_s,td2m_s,
     x              t2m_s,rh2m_s,u10m_s,v10m_s,
     x              accprt_s,fi_s,
     $              TX_s,TM_s,GU_s,G6_s,wx_s,
     x              t2m_up_max, t2m_up_min,
     x              w10m_up_max, w10m_up_min,
     x              prec_up_max, prec_up_min,
     x              modgeo,syngeo,iexclude,
     x              n_s,height_s(1:n_s),lmrgp,
     x              scan_radius,search_radius,err_ind)

      DEALLOCATE(t2m,td2m,rh2m,q2m,u10m,v10m,accprt)

c adiabatic height correction of station values
c T2M_corr=T2M+[(STATION_HEIGHT-MODEL_HEIGHT)*ADIABATIC_LAPSE_RATE]
c ex: STATION_HEIGHT = 400 masl; MODEL_HEIGHT = 500 masl T2M = 10
c     T2M_corr=10+(400-500)*(-0.0065)=10+0.6=10.6
      IF ( lhcorr ) THEN
        DO j=1,n_s
          IF( inside_s(j) ) THEN
            IF ( ntotal_s(j) .ge. 0._jprb ) THEN
              t2m_s(j)=t2m_s(j)+
     x        ((height_s(j)-(fi_s(j)/gravit))*(-tlapse))
              t2m_up_max(j)=t2m_up_max(j)+
     x        ((height_s(j)-(fi_s(j)/gravit))*(-tlapse))
              t2m_up_min(j)=t2m_up_min(j)+
     x        ((height_s(j)-(fi_s(j)/gravit))*(-tlapse))
            ENDIF
          ENDIF
        ENDDO
      ENDIF

      do_temp = .true.
      IF ( search_radius > 0 ) THEN
         do_temp = .false.
      ENDIF

      IF ( do_temp .AND. 
     x     (found_any_plev .OR. found_any_mlev )) then
c
c-------------------------------------------------------------------------------
c
c modify first level for geopotential calculation
c
      ahalf(1) = ahalf(2)/4._jprb
      bhalf(1) = 0._jprb
c
c-------------------------------------------------------------------------------
c
c vertical interpolation to pressure levels
c
      IF ( found_any_plev ) THEN
     
c        c
c        c Calculate q from rh if needed 
c        c

         DO j=1,nlev_t
           
            IF ( ANY( ABS( qqp(:,:,j) - err_ind) < 1.e-6_jprb)  .AND.
     x           ALL( ABS( rhp(:,:,j) - err_ind) > 1.e-6_jprb)  ) THEN
              CALL rhtoq(ttp(:,:,j),qqp(:,:,j),pres_t(j),
     x                   rhp(:,:,j),modgeo%nlon,modgeo%nlat)
            ENDIF
         ENDDO
      
      ELSEIF ( found_any_mlev ) THEN

        call precal(modgeo%nlon,modgeo%nlat,
     x              modgeo%nlev,toplev,
     x              nlev_t,
     x              fis,ps,ts_t,t,td,
     x              q,u,v,rh,
     x              lhave_rh,
     x              afull,bfull,ahalf,bhalf,
     x              pres_t(1:nlev_t),
     x              fip,ttp,tdp,rhp,uup,vvp,qqp)

      ELSE

        write(6,*)
     x  'No model or pressure levels found, TEMP not considered'
        do_temp = .FALSE.

      ENDIF
c
      DEALLOCATE(ps,ts,ts_t,t,q,u,v,td,
     x           afull,bfull,ahalf,bhalf)
c-------------------------------------------------------------------------------
c
c Horizontal interpolation for TEMP stations
c
c     Do not use the land sea mask for upper air fields
c
      mask = .TRUE.
      call horint_t(modgeo%nlon,modgeo%nlat,nlev_t,
     x              fip,ttp,tdp,rhp,uup,vvp,qqp,
     x              fis,mask,
     x              n_dim_t,n_t,
     x              lat_t,lon_t,
     x              inside_t,
     x              fi_t,tt_t,rh_t,uu_t,vv_t,qq_t,
     x              fis_t,td_t,
     x              modgeo,temgeo,iexclude,
     x              err_ind)

      DEALLOCATE(fip,ttp,tdp,rhp,uup,vvp,qqp)

      ENDIF ! do_temp

c
c-------------------------------------------------------------------------------
c
c rotate SYNOP 10 meter winds and convert to direction and speed
c
         do_prepare_rotation = .TRUE.
         rotate_a_field      = .FALSE.

         ALLOCATE(rp_lat(1:n_s),rp_lon(1:n_s))
         rp_lat = lat_s(1:n_s)
         rp_lon = lon_s(1:n_s)

         CALL rotate_winds(modgeo,syngeo,
     x        u10m_s(1:n_s),    v10m_s(1:n_s),
     x        u10m_reg_s(1:n_s),v10m_reg_s(1:n_s))

         CALL clear_rotation
c
c
      do j=1,n_s
c
         if( inside_s(j) ) then
c
            IF ( ntotal_s(j) .ge. 0._jprb ) 
     +      nn_s(j) = float(nint(ntotal_s(j)*8._jprb))

            tt_s(j) = t2m_s(j)
            td_s(j) = td2m_s(j)
            pp_s(j) = pmsl_s(j)*0.01_jprb
            qq_s(j) = q2m_s(j)
            rr_s(j) = accprt_s(j)
            if (rh2m_s(j) .gt. 10) then
               rh_s(j)=err_ind
            else
               rh_s(j) = rh2m_s(j)*100._jprb
            endif
            ff_s(j) = sqrt( u10m_reg_s(j)**2 +
     x                      v10m_reg_s(j)**2   )
            zdd     = atan2(u10m_reg_s(j),v10m_reg_s(j))
            dd_s(j) = zdd*180._jprb/pi + 180._jprb
            fi_s(j) = fi_s(j) / gravit 
c
         end if
c
      end do
c
c-------------------------------------------------------------------------------
      IF ( do_temp ) then
c
c rotate TEMP winds and convert to direction and speed
c
      do_prepare_rotation = .TRUE.
      rotate_a_field      = .false.

      ALLOCATE(rp_lat(1:n_t),rp_lon(1:n_t))

      rp_lat = lat_t(1:n_t)
      rp_lon = lon_t(1:n_t)

      do jlev=1,nlev_t
         CALL rotate_winds(modgeo,temgeo,
     x        uu_t(1:n_t,jlev),vv_t(1:n_t,jlev),
     x        u_reg_t(1:n_t,jlev),v_reg_t(1:n_t,jlev))
      end do

      CALL clear_rotation
c
      do j=1,n_t
c
         if( inside_t(j) ) then
c
            do jlev=1,nlev_t

               if (  ABS(fi_t(j,jlev) - err_ind ) < 1.e-6_jprb  .OR.
     x             ((ABS(fi_t(j,jlev) - err_ind ) > 1.e-6_jprb) .AND.
     x              fi_t(j,jlev) < fis_t(j)) ) THEN

                   !
                   ! Do not use pressure levels below
                   ! model topography
                   !

                   fi_t(j,jlev) = err_ind
                   tt_t(j,jlev) = err_ind
                   rh_t(j,jlev) = err_ind
                   dd_t(j,jlev) = err_ind
                   ff_t(j,jlev) = err_ind
                   qq_t(j,jlev) = err_ind
                   td_t(j,jlev) = err_ind

               else
c
                  if ( ABS(fi_t(j,jlev) - err_ind ) > 1.e-6_jprb )
     x            fi_t(j,jlev)   =  fi_t(j,jlev)/gravit

                  if ( ABS(rh_t(j,jlev) - err_ind ) > 1.e-6_jprb )
     x            rh_t(j,jlev)   =  rh_t(j,jlev)*100._jprb
               
                  if (  ABS(uu_t(j,jlev) - err_ind ) > 1.e-6_jprb 
     x            .and. ABS(vv_t(j,jlev) - err_ind ) > 1.e-6_jprb ) then

                  ff_t(j,jlev)   = sqrt( u_reg_t(j,jlev)**2 +
     x                                   v_reg_t(j,jlev)**2     )
                  zdd       = atan2(u_reg_t(j,jlev),v_reg_t(j,jlev))
                  dd_t(j,jlev) = zdd*180._jprb/pi + 180._jprb

                  endif

               endif
c
            end do
c
         end if
c
         fis_t(j) = fis_t(j) / gravit
c
      end do

      endif ! do_temp
c
c-------------------------------------------------------------------------------
c
c output of extracted data
c
      write(cdate,'(i8,i2.2)')
     x               key%date,
     x               key%time/100
      if ( key%endstep > 99 ) then
       write(cff,'(i3.3)')key%endstep
      else
       write(cff,'(i2.2,1x)')key%endstep
      endif

      filnam = ' '
      if (lmaxmin ) then
         filnam = 'vups'
      else
         filnam = 'vfld'//TRIM(exp)//TRIM(cdate)//TRIM(cff)
      end if

      WRITE(6,*)'OUTPUT TO:',TRIM(filnam)

c
c     Check missing value indicator
c
      useful_sv = .false.
      do j=1,maxsvar
        useful_sv(j) =(ANY(ABS(allvar(j,:)-err_ind)>1.e-6_jprb))
      end do
      n_v_useful = count(useful_sv)
      ALLOCATE(wvar(n_v_useful))
c
      n_s_inside = 0
      do j=1,n_s
        if (inside_s(j)) n_s_inside = n_s_inside + 1
      enddo
     
      n_t_inside = 0
      do j=1,n_t
        if (inside_t(j)) n_t_inside = n_t_inside + 1
      enddo
c
      open(16,file=filnam,form='formatted',status='unknown')
c
      if (lmaxmin ) then

         write(16,200)n_s_inside,version_flag
         do j=1,n_s
            if ( .not. inside_s(j)) cycle
            write(16,201) stnr_s(j),lat_s(j),lon_s(j),fi_s(j),
     x         tt_s(j),t2m_up_min(j), t2m_up_max(j),
     x         ff_s(j),w10m_up_min(j), w10m_up_max(j),
     x         rr_s(j),prec_up_min(j), prec_up_max(j)
         end do

      else

         cformat='(1x,i9.5,2f9.3,f8.1,XXen13.4e2)'
         write(cformat(21:22),'(I2.2)')n_v_useful

         write(16,998)n_s_inside,n_t_inside,version_flag
         write(16,*)n_v_useful
         do j=1,maxsvar
           if ( useful_sv(j) ) write(16,*)desc(j),acct(j)
         enddo

         do j=1,n_s

           if ( .not. inside_s(j)) cycle

           kk = 1
           do k=1,maxsvar
             if ( useful_sv(k) ) then
               wvar(kk) = allvar(k,j)
               kk = kk + 1
             endif
           enddo

           write(16,cformat)stnr_s(j),
     x       lat_s(j),lon_s(j),
     x       wvar

         end do
c
         write(16,*)nlev_t
         write(16,*)8
         write(16,*)'PP',0
         write(16,*)'FI',0
         write(16,*)'TT',0
         write(16,*)'RH',0
         write(16,*)'DD',0
         write(16,*)'FF',0
         write(16,*)'QQ',0
         write(16,*)'TD',0

         do j=1,n_t

         if ( .not. inside_t(j)) cycle

         write(16,1000)stnr_t(j),lat_t(j),lon_t(j),fis_t(j)
            do jlev=1,nlev_t
               write(16,1001)pres_t(jlev),fi_t(j,jlev),
     x                    tt_t(j,jlev),rh_t(j,jlev),
     x                    dd_t(j,jlev),ff_t(j,jlev),
     x                    qq_t(j,jlev),td_t(j,jlev)
            end do
         end do

      endif
c
      close(16)
c

  200 format(2i4)
  201 format(1x,i9.5,2F9.3,F8.1,9f6.1)
  998 format(1x,3i6)
 1000 format(1x,i9.5,2F9.3,F9.1)
 1001 format
     $     (1x,f5.0,f7.0,f6.1,f6.1,f5.0,f5.0,en13.3e2,f6.1,5f8.1)
c
      end
