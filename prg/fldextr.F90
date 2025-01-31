      PROGRAM fldextr
!
!     Extract data from different data sources
!     for verification
!
!     Modified from HIRVDA code
!
!     Ulf Andrae, SMHI, 2005 - 2017
!
!     Added the possibility of reading several files
!     fort.10 fort.11 fort.12 etc are handled if they exist
!     However they must have the same geometry. The multi-level
!     data must be in fort.10
!
!     Recommended use for Hirlam:
!     fort.10    model level data (history file)
!     fort.11    md-file from postprocessing
!
!
      USE glkind,           ONLY : jpim,jprb
      USE konstants,        ONLY : pi,gravit,tlapse,refpres,            &
     &                             ini_constants
      USE typez,            ONLY : geometry,grib_api_key
      USE rotations,        ONLY : rotate_winds,do_prepare_rotation,    &
     &                             rotate_a_field,rp_lat,rp_lon,        &
     &                             clear_rotation
      USE grib_api_list,    ONLY : glist,lgribprint,clear_grib_api_head
      USE namelist_control, ONLY : printlev,polster_projlat,            &
     &                             input_format,                        &
     &                             rmisval,lignore_shortname
#ifdef ALADIN
      USE glspectral,       ONLY : clear_spectral
      USE hacks,            ONLY : c_drhook_not_mpi
#endif

      IMPLICIT NONE

      REAL(KIND=jprb),    PARAMETER :: err_ind = -99._jprb
      INTEGER(KIND=jpim), PARAMETER :: version_flag = 5
      INTEGER(KIND=jpim), PARAMETER :: maxsvar      = 50
      INTEGER(KIND=jpim), PARAMETER :: n_dim_s      = 20000
      INTEGER(KIND=jpim), PARAMETER :: n_dim_t      = 2000
      INTEGER(KIND=jpim), PARAMETER :: maxpatch     = 2
      INTEGER(KIND=jpim), PARAMETER :: maxfiles     = 5

      logical :: useful_sv(maxsvar)

      REAL(KIND=jprb), allocatable :: wvar(:)

      CHARACTER(len=6)   :: desc(maxsvar)
      INTEGER(KIND=jpim) :: acct(maxsvar)
      CHARACTER(len=40 ) :: cformat

      REAL(KIND=jprb), allocatable ::                                   &
     &      fis(:,:),                                                   &
     &       ps(:,:),                                                   &
     &       ts(:,:),                                                   &
     &     ts_t(:,:),                                                   &
     &      t2m(:,:,:),                                                 &
     &     td2m(:,:,:),                                                 &
     &      q2m(:,:,:),                                                 &
     &     u10m(:,:,:),                                                 &
     &     v10m(:,:,:),                                                 &
     &     rh2m(:,:,:),                                                 &
     &     tmin(:,:,:),                                                 &
     &     tmax(:,:,:),                                                 &
     &      dsn(:,:,:),                                                 &
     &    patch(:,:,:),                                                 &
     &   accprt(:,:),                                                   &
     &     pmsl(:,:),                                                   &
     &   ntotal(:,:),                                                   &
     &       lc(:,:),                                                   &
     &       cb(:,:),                                                   &
     &      n75(:,:),                                                   &
     &      vis(:,:),                                                   &
     &      wsn(:,:),                                                   &
     &       qs(:,:),                                                   &
     &       sn(:,:),                                                   &
     &     gust(:,:),                                                   &
     &     gus1(:,:),                                                   &
     &     wmax(:,:),                                                   &
     &     grad(:,:),                                                   &
     &     dni(:,:),                                                    &
     &     lwavr(:,:),                                                  &
     &     swavr(:,:),                                                  &
     &     nswrs(:,:),                                                  &
     &     nlwrs(:,:),                                                  &
     &     csnsw(:,:),                                                  &
     &     csnlw(:,:),                                                  &
     &        t(:,:,:),                                                 &
     &       td(:,:,:),                                                 &
     &        q(:,:,:),                                                 &
     &       rh(:,:,:),                                                 &
     &        u(:,:,:),                                                 &
     &        v(:,:,:),                                                 &
     &       ph(:,:,:),                                                 &
     &       pf(:,:,:)
!
      REAL(KIND=jprb), allocatable :: afull(:),bfull(:),                &
     &                     ahalf(:),bhalf(:)
!
      INTEGER(KIND=jpim) :: lunarc, lunin=9, lun,gid
      logical lhave_rh,lfile, lmaxmin
!
      INTEGER(KIND=jpim) n_s,n_s_inside,n_v_useful,i
      INTEGER(KIND=jpim)     stnr_s(n_dim_s)
      REAL(KIND=jprb)         lat_s(n_dim_s),                           &
     &             lon_s(n_dim_s),                                      &
     &          height_s(n_dim_s)
      logical   inside_s(n_dim_s)
!
      INTEGER(KIND=jpim) n_t,n_t_inside
      CHARACTER(len=20) nam_t(n_dim_t)
      INTEGER(KIND=jpim)     stnr_t(n_dim_t)
      REAL(KIND=jprb)         lat_t(n_dim_t),                           &
     &             lon_t(n_dim_t)
      logical   inside_t(n_dim_t)
!
      REAL(KIND=jprb), target :: allvar(maxsvar,n_dim_s)

      REAL(KIND=jprb), pointer ::                                       &
     &         nn_s(:),                                                 &
     &         dd_s(:),ddp1_s(:),ddp2_s(:),                             &
     &         ff_s(:),ffp1_s(:),ffp2_s(:),                             &
     &         tt_s(:),ttp1_s(:),ttp2_s(:),                             &
     &         rh_s(:),rhp1_s(:),rhp2_s(:),                             &
     &         qq_s(:),qqp1_s(:),qqp2_s(:),                             &
     &         td_s(:),tdp1_s(:),tdp2_s(:),                             &
     &         tm_s(:),tmp1_s(:),tmp2_s(:),                             &
     &         tx_s(:),txp1_s(:),txp2_s(:),                             &
     &         dsn_s(:),dsnp1_s(:),dsnp2_s(:),                          &
     &                  pa1_s(:), pa2_s(:),                             &
     &         pp_s(:),                                                 &
     &         ps_s(:),                                                 &
     &         fi_s(:),                                                 &
     &         rr_s(:),                                                 &
     &         gu_s(:),                                                 &
     &         g6_s(:),                                                 &
     &         wx_s(:),                                                 &
     &         cb_s(:),                                                 &
     &         lc_s(:),                                                 &
     &         n75_s(:),                                                &
     &         vis_s(:),                                                &
     &         wsn_s(:),                                                &
     &         grad_s(:),                                               &
     &         dni_s(:),                                                &
     &         lwavr_s(:),                                              &
     &         swavr_s(:),                                              &
     &         nswrs_s(:),                                              &
     &         nlwrs_s(:),                                              &
     &         csnsw_s(:),                                              &
     &         csnlw_s(:)
!
!
      INTEGER(KIND=jpim), PARAMETER :: nlev_t_max = 15

!
      REAL(KIND=jprb), ALLOCATABLE ::                                   &
     &     fip(:,:,:),                                                  &
     &     ttp(:,:,:),                                                  &
     &     tdp(:,:,:),                                                  &
     &     qqp(:,:,:),                                                  &
     &     rhp(:,:,:),                                                  &
     &     uup(:,:,:),                                                  &
     &     vvp(:,:,:),                                                  &
     &     fi_t(:,:),                                                   &
     &     tt_t(:,:),                                                   &
     &     td_t(:,:),                                                   &
     &     rh_t(:,:),                                                   &
     &     qq_t(:,:),                                                   &
     &     uu_t(:,:),                                                   &
     &     vv_t(:,:),                                                   &
     &     dd_t(:,:),                                                   &
     &     ff_t(:,:),                                                   &
     &  u_reg_t(:,:),                                                   &
     &  v_reg_t(:,:),                                                   &
     &    fis_t(:)
!
      REAL(KIND=jprb)     pmsl_s(n_dim_s),                              &
                           pss_s(n_dim_s),                              &
     &        patch_s(n_dim_s,1:maxpatch),                              &
     &          t2m_s(n_dim_s,0:maxpatch),                              &
     &         td2m_s(n_dim_s,0:maxpatch),                              &
     &          q2m_s(n_dim_s,0:maxpatch),                              &
     &         rh2m_s(n_dim_s,0:maxpatch),                              &
     &         u10m_s(n_dim_s,0:maxpatch),                              &
     &         v10m_s(n_dim_s,0:maxpatch),                              &
     &          tmp_s(n_dim_s,0:maxpatch),                              &
     &          txp_s(n_dim_s,0:maxpatch),                              &
     &         dsnp_s(n_dim_s,0:maxpatch),                              &
     &       ntotal_s(n_dim_s),                                         &
     &       accprt_s(n_dim_s),                                         &
     &     u10m_reg_s(n_dim_s,0:maxpatch),                              &
     &     v10m_reg_s(n_dim_s,0:maxpatch),                              &
     &    prec_up_max(n_dim_s),                                         &
     &    prec_up_min(n_dim_s),                                         &
     &    w10m_up_max(n_dim_s),                                         &
     &    w10m_up_min(n_dim_s),                                         &
     &     t2m_up_max(n_dim_s),                                         &
     &     t2m_up_min(n_dim_s)
!

      INTEGER(KIND=jpim) :: j,jlev,k,kk,nlev_first,nfile,npatch, &
                            scale_time,screen_lvl_file
!
      CHARACTER(len=100) :: filnam
      CHARACTER(len=7) :: filex
!
      REAL(KIND=jprb) zdd

      LOGICAL, ALLOCATABLE :: mask(:,:)
      LOGICAL :: found_any_plev = .FALSE.
      LOGICAL :: found_any_mlev = .FALSE.
      LOGICAL :: first_file     = .TRUE.
      LOGICAL :: do_temp        = .TRUE.
      LOGICAL :: recalc_rh2m    = .TRUE.
      LOGICAL :: found_patch    = .FALSE.
      LOGICAL :: ligs(maxfiles) = .TRUE.

      TYPE(geometry)     :: modgeo,syngeo,temgeo
      TYPE(grib_api_key) :: key

#ifdef ALADIN
      LOGICAL :: found_lsm      = .FALSE.
      CHARACTER(LEN=7)   :: cunit   = 'fort.10'
#endif

!-------------------------------------------------------------------------------
!
!     Namelist
!

      LOGICAL            :: lmrgp   = .FALSE.
      LOGICAL            :: laladin = .FALSE.
      LOGICAL            :: lnamex  = .FALSE.
      LOGICAL            :: lhcorr  = .FALSE.
      LOGICAL            :: is_analysis = .FALSE.
      LOGICAL            :: use_ua = .FALSE.
      LOGICAL            :: lprintrad = .FALSE.   ! Print radiation parameters
      CHARACTER(LEN=50)  :: exp   = 'EXP'
      CHARACTER(LEN=20)  :: cdate = ''
      CHARACTER(LEN=20)  :: fldname = 'fldextr.dat'
      CHARACTER(LEN=20)  :: file_format(maxfiles) = '#'
      CHARACTER(LEN=20)  :: cff = ''
      CHARACTER(LEN=1)   :: prefer_time_resolution = 's'
      REAL(KIND=jprb)               :: pres_t(nlev_t_max)
      REAL(KIND=jprb)               :: land_limit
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
!
      namelist/namfld/laladin,exp,nlev_t,pres_t,                        &
     &                model,iexclude,land_limit,lmrgp,                  &
     &                scan_radius,polster_projlat,lhcorr,               &
     &                search_radius,file_format,toplev,                 &
     &                is_analysis,screen_lvl_file,ligs,use_ua,          &
     &                lprintrad,prefer_time_resolution

!-------------------------------------------------------------------------------
#ifdef ALADIN
!     Make sure Dr Hook does not call MPI init
      CALL c_drhook_not_mpi()
#endif

      CALL ini_constants
!
!     Define default output pressure levels
!
      lhave_rh=.FALSE.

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
!
      printlev = 0
      polster_projlat = 60._jprb
!
      scan_radius   = 5
      search_radius = 0
      lmaxmin       = .FALSE.
      file_format   = 'FA'

      rmisval = err_ind
      is_analysis = .FALSE.
      use_ua = .FALSE.

      screen_lvl_file = -1
      prefer_time_resolution = 's'
!
      inquire(file=fldname,exist=lnamex)
!
      IF (lnamex) then
         open(3,file=fldname)
         read(3,namfld)
         WRITE(6,namfld)
         close(3)
      ENDIF

      IF ( .NOT. ANY( prefer_time_resolution == (/'h','m','s'/) )) THEN
       WRITE(6,*)'Erroneous value of prefer_time_resolution:', &
       prefer_time_resolution
       CALL abort
      ENDIF

      IF ( search_radius > 0 ) then
         lmaxmin = .TRUE.
         do_temp = .FALSE.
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
!
!
!     Input data is always GRIB unless we run HARMONIE
      IF ( model /= 1 .AND. model /= 3 ) input_format ='GRIB'
!
!
!-------------------------------------------------------------------------------
!
!     Initialization of saturation pressure tables
!
      CALL tabdef
!
!-------------------------------------------------------------------------------
!
!     Open allocate and read model state file
!     One or more
!

      nfile = 0
      FILE_LOOP : DO
      gid = -1

      nfile = nfile + 1
      lunin = lunin + 1
      lunarc = lunin
      WRITE(filex,'(a5,i2.2)')'fort.',lunarc
      WRITE(6,*)' Trying next file: filex,lunarc ',filex,lunarc
      inquire(file=filex,exist=lfile)
      if(.NOT.lfile) then
         if(lunarc == 10) then
            WRITE(6,*)' NO FILE SPECIFIED: abort '
            CALL abort
         end if

         WRITE(6,*)' No more files, continue'
         EXIT FILE_LOOP

      end if
      lignore_shortname = ligs(nfile)
      input_format      = file_format(nfile)
      WRITE(6,*)'FORMAT:',input_format,lignore_shortname

      SELECT CASE(model)
      CASE(-1,0,5)

         ! HIRLAM/ECMWF

         lgribprint = .FALSE.
         CALL gropen(gid,filex)

         if(first_file) then
            modgeo = glist(gid)%geo
            key = glist(gid)%key(2)
         end if


#ifdef ALADIN
      CASE(1,3)

         ! ALADIN/ALARO/AROME

         WRITE(cunit(6:7),'(I2.2)')lunarc
         IF ( input_format /= 'NC' ) THEN
           lgribprint = .FALSE.
           CALL aopen(gid,cunit)
           modgeo = glist(gid)%geo
           IF ( first_file ) THEN
             key = glist(gid)%key(1)
             nlev_first = modgeo%nlev
           ENDIF
#ifdef USE_NETCDF

         ELSE
           CALL allocate_grib_api_head(gid)
           CALL read_props_netcdf(cunit,glist(gid)%geo,key)
           IF ( first_file ) THEN
             use_ua=.FALSE.
             do_temp=.FALSE.
             modgeo = glist(gid)%geo
             nlev_first = modgeo%nlev
           ENDIF
           recalc_rh2m = .FALSE.
#endif           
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
         CALL gropen(lunarc,'fort.10')

         modgeo = glist(gid)%geo
         key    = glist(gid)%key(2)

      END SELECT

      CALL print_geo(modgeo)

      IF (first_file) THEN

       IF (glist(gid)%geo%nlev > 0) THEN
         ALLOCATE(                                                      &
     &     ahalf(modgeo%nlev+1),                                        &
     &     bhalf(modgeo%nlev+1),                                        &
     &     afull(modgeo%nlev  ),                                        &
     &     bfull(modgeo%nlev  )                                         &
     &   )

         ahalf = glist(gid)%ahalf
         bhalf = glist(gid)%bhalf
         afull = glist(gid)%afull
         bfull = glist(gid)%bfull
       ENDIF

        IF ( toplev < 0 ) THEN
!
!        Check that geopotential has a monotonic increase
!
         DO jlev=1,nlev_t-1
          IF ( pres_t(jlev) < pres_t(jlev+1) ) then
           WRITE(6,*)'Please give pressure as a monotonic list'
           WRITE(6,*)pres_t(1:nlev_t)
           CALL abort
          ENDIF
         ENDDO

         DO jlev=modgeo%nlev,1,-1
          zdd = ahalf(jlev) + bhalf(jlev) * refpres
          IF ( 100._JPRB*pres_t(nlev_t) > zdd ) THEN
            toplev = jlev - 1
            EXIT
          ENDIF
         ENDDO

         WRITE(6,*)'TOPLEV is',toplev

        ENDIF

         ALLOCATE(                                                      &
     &     mask(modgeo%nlon,modgeo%nlat),                               &
     &      fis(modgeo%nlon,modgeo%nlat),                               &
     &       ps(modgeo%nlon,modgeo%nlat),                               &
     &        t(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),            &
     &       td(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),            &
     &        q(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),            &
     &       rh(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),            &
     &        u(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),            &
     &        v(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev),            &
     &      fip(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &      ttp(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &      tdp(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &      rhp(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &      uup(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &      vvp(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &      qqp(modgeo%nlon,modgeo%nlat,nlev_t),                        &
     &       ts(modgeo%nlon,modgeo%nlat),                               &
     &     ts_t(modgeo%nlon,modgeo%nlat),                               &
     &    patch(modgeo%nlon,modgeo%nlat,1:maxpatch),                    &
     &      t2m(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &     td2m(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &      q2m(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &     u10m(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &     v10m(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &     rh2m(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &     tmin(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &     tmax(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &      dsn(modgeo%nlon,modgeo%nlat,0:maxpatch),                    &
     &   accprt(modgeo%nlon,modgeo%nlat),                               &
     &     pmsl(modgeo%nlon,modgeo%nlat),                               &
     &   ntotal(modgeo%nlon,modgeo%nlat),                               &
     &      vis(modgeo%nlon,modgeo%nlat),                               &
     &      wsn(modgeo%nlon,modgeo%nlat),                               &
     &      n75(modgeo%nlon,modgeo%nlat),                               &
     &       cb(modgeo%nlon,modgeo%nlat),                               &
     &       lc(modgeo%nlon,modgeo%nlat),                               &
     &       qs(modgeo%nlon,modgeo%nlat),                               &
     &       sn(modgeo%nlon,modgeo%nlat),                               &
     &     gust(modgeo%nlon,modgeo%nlat),                               &
     &     gus1(modgeo%nlon,modgeo%nlat),                               &
     &     wmax(modgeo%nlon,modgeo%nlat),                               &
     &     grad(modgeo%nlon,modgeo%nlat),                               &
     &     dni(modgeo%nlon,modgeo%nlat),                                &
     &     lwavr(modgeo%nlon,modgeo%nlat),                              &
     &     swavr(modgeo%nlon,modgeo%nlat),                              &
     &     nswrs(modgeo%nlon,modgeo%nlat),                              &
     &     nlwrs(modgeo%nlon,modgeo%nlat),                              &
     &     csnsw(modgeo%nlon,modgeo%nlat),                              &
     &     csnlw(modgeo%nlon,modgeo%nlat)) 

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
        dsn = err_ind
        wsn = err_ind
        n75 = err_ind
      patch = err_ind
         cb = err_ind
         lc = err_ind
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
       gus1 = err_ind
       wmax = err_ind
       grad = err_ind
       dni  = err_ind
      lwavr = err_ind
      swavr = err_ind
      nswrs = err_ind
      nlwrs = err_ind
      csnsw = err_ind
      csnlw = err_ind

      mask = .TRUE.

      ENDIF    ! End of first_file
      !
      ! Read model fields
      !

      SELECT CASE(model)

#ifdef ALADIN
      CASE(1,3)

       IF ( input_format /= 'NC' ) THEN
         key%shortname = '#'
         key%faname    = '#'
         key%pid       = -1 
         CALL getfa(modgeo%nlev,modgeo%nlon,modgeo%nlat,maxpatch,       &
     &            fis,ps,t,q,u,v,ts,                                    &
     &            t2m,rh2m,u10m,v10m,gus1,accprt,                       &
     &            vis,dsn,wsn,tmin,tmax,pmsl,                           &
     &            grad,dni,lwavr,swavr,                                 &
     &            nswrs,nlwrs,csnsw,csnlw,                              &
     &            ntotal,mask,land_limit,                               &
     &            lc,cb,n75,patch,                                      &
     &            fip,ttp,qqp,rhp,uup,vvp,                              &
     &            pres_t(1:nlev_t),nlev_t,                              &
     &            key,                                                  &
     &            afull,bfull,                                          &
     &            err_ind,found_lsm,                                    &
     &            gid,(model==3),is_analysis,                           &
     &            found_any_plev,found_any_mlev,                        &
     &            found_patch,nfile,screen_lvl_file,                    &
     &            lprintrad)

         ts_t = ts
#ifdef USE_NETCDF
       ELSE
         CALL getnc(modgeo,fis,t2m(:,:,0),rh2m(:,:,0),dsn(:,:,0),mask)
#endif
       ENDIF  
       first_file=.FALSE.

#endif
      CASE(-1,0)
         CALL getgrb_any(gid,modgeo%nlev,modgeo%nlon,modgeo%nlat,       &
     &                   toplev,                                        &
     &                   fis,ps,pmsl,                                   &
     &                   ts,ts_t,t2m,q2m,rh2m,                          &
     &                   u10m,v10m,                                     &
     &                   accprt,ntotal,vis,                             &
     &                   tmin,                                          &
     &                   tmax,                                          &
     &                   gust,                                          &
     &                   gus1,wmax,                                     &
     &                   mask,land_limit,                               &
     &                   grad,dni,lwavr,swavr,                          &
     &                   nswrs,nlwrs,csnsw,csnlw,                       &
     &                   t,q,u,v,                                       &
     &                   fip,ttp,qqp,rhp,uup,vvp,                       &
     &                   pres_t(1:nlev_t),nlev_t,                       &
     &                   err_ind,                                       &
     &                   found_any_plev,found_any_mlev,                 &
     &                   lprintrad)

       IF(first_file ) then

        IF ( found_any_plev ) THEN
          IF(ALL( ABS( rh2m - err_ind) < 1.e-6_jprb) ) THEN
             WRITE(6,*)'p-file does not have rh2m!!!'
          ENDIF
          IF(ALL( ABS( rhp - err_ind) < 1.e-6_jprb) ) THEN
             WRITE(6,*)'p-file does not have rhp!!!'
          ENDIF
          IF(ALL( ABS( t2m - err_ind) < 1.e-6_jprb) ) THEN
             WRITE(6,*)'p-file does not have t2m!!!'
          ENDIF
          CALL q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,td2m,t2m,q2m,rh2m,     &
     &      afull,bfull,                                                &
     &      modgeo%nlon,modgeo%nlat,nlev_t,1,found_any_plev,.TRUE.,     &
     &      recalc_rh2m)
        ELSE
          CALL q2td2rh(pres_t,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,           &
     &      afull,bfull,                                                &
     &      modgeo%nlon,modgeo%nlat,modgeo%nlev,toplev,                 &
     &      found_any_plev,.TRUE.,recalc_rh2m)
        ENDIF

        lhave_rh=.TRUE.

       ENDIF

       first_file=.FALSE.

      CASE(5)

         CALL getgrbec(gid,modgeo%nlev,toplev,                          &
     &            modgeo%nlon,modgeo%nlat,                              &
     &            fis,ps,t,q,u,v,ts,                                    &
     &            t2m,td2m,rh2m,u10m,v10m,accprt,tmin,tmax,             &
     &            gust,gus1,sn,pmsl,ntotal,mask,land_limit,             &
     &            lc,cb,vis,                                            &
     &            fip,ttp,qqp,rhp,uup,vvp,                              &
     &            pres_t(1:nlev_t),nlev_t,err_ind,                      &
     &            found_any_plev,found_any_mlev)

         first_file = .FALSE.

      END SELECT

      CALL clear_grib_api_head(glist(gid))

      END DO FILE_LOOP

      IF ( found_patch ) THEN
        npatch = 2
      ELSE
        npatch = 0
      ENDIF
      WRITE(6,*)'We are running with npatch:',npatch

      IF ( ALL(ABS(fis-err_ind) < 1.e-6_jprb) ) THEN
        WRITE(6,*)'Orography missing, abort'
        CALL abort
      ENDIF

!
#ifdef ALADIN
      IF ( input_format == 'FA' ) CALL clear_spectral
#endif

!     Set correct timestamp information, used further down
      IF ( input_format(1:4) == 'GRIB' ) THEN
       SELECT CASE (key%stepunits)
        CASE('m')
         scale_time = 1
        CASE('15m')
         scale_time = 15
        CASE('h')
         scale_time = 60
        CASE DEFAULT
         WRITE(6,*)'Unknown stepUnits:',TRIM(key%stepUnits)
         CALL abort
       END SELECT
       key%endstep = key%endstep*scale_time*60
      ENDIF
!
!-------------------------------------------------------------------------------
!
      SELECT CASE(model)
! Recalculate q-related variables for HARMONIE
      CASE(1,3)
       IF ( found_any_plev .AND. use_ua ) THEN
          IF ( ANY(ABS(ttp-err_ind) < 1.e-6) ) THEN
            WRITE(6,*)'Missing p-level data in input, adjust namelist'
            CALL abort
          ENDIF
          DO i=0,maxpatch
           IF (ANY(ABS(t2m(:,:,i)-err_ind)>1.e-6_JPRB)) &
           CALL q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,                      &
     &      td2m(:,:,i),t2m(:,:,i),q2m(:,:,i),rh2m(:,:,i),              &
     &      afull,bfull,                                                &
     &      modgeo%nlon,modgeo%nlat,nlev_t,toplev,found_any_plev,  &
            ((i==0).AND.use_ua),recalc_rh2m)
          ENDDO
          lhave_rh=.TRUE.
       ELSEIF ( use_ua ) THEN
          DO i=0,maxpatch
           IF (ANY(ABS(t2m(:,:,i)-err_ind)>1.e-6_JPRB)) &
           CALL q2td2rh(pres_t,ps,t,q,rh,td,                            &
     &      td2m(:,:,i),t2m(:,:,i),q2m(:,:,i),rh2m(:,:,i),              &
     &      afull,bfull,                                                &
     &      modgeo%nlon,modgeo%nlat,modgeo%nlev,toplev,found_any_plev,  &
            ((i==0).AND.use_ua),recalc_rh2m)
          ENDDO
          lhave_rh=.TRUE.
       ENDIF


      CASE(5)
! Special ECMWF treatment

       IF (ANY(ABS(ts-err_ind)>1.e-6_JPRB)) ts_t = ts

       IF (ALL(ABS(accprt-err_ind)>1.e-6_JPRB))                         &
     & accprt(:,:) = accprt(:,:)*1000._jprb

       IF ( found_any_plev ) THEN
          IF(ALL( ABS( rhp - err_ind) < 1.e-6_jprb) ) THEN
             WRITE(6,*)'p-file does not have rhp!!!'
          ENDIF
          CALL q2td2rh(pres_t,ps,ttp,qqp,rhp,tdp,td2m,t2m,q2m,rh2m,     &
     &      afull,bfull,                                                &
     &      modgeo%nlon,modgeo%nlat,nlev_t,1,found_any_plev,.TRUE.,.TRUE.)
       ELSE
          CALL q2td2rh(pres_t,ps,t,q,rh,td,td2m,t2m,q2m,rh2m,           &
     &      afull,bfull,                                                &
     &      modgeo%nlon,modgeo%nlat,modgeo%nlev,toplev,                 &
     &      found_any_plev,.TRUE.,.TRUE.)
       ENDIF

       lhave_rh=.TRUE.

      END SELECT
!
!-------------------------------------------------------------------------------
!
! read SYNOP station list (synop.list)
!
      lun = 20
!
      CALL rdsynoplist(lun,n_dim_s,n_s,                                 &
     &                 stnr_s,lat_s,lon_s,height_s)

      syngeo%gridtype   = 'regular_ll'
      syngeo%nlon       = n_s
      syngeo%nlat       = 1
      syngeo%arakawa    = 'A'

!
!-------------------------------------------------------------------------------
!
! read TEMP station list (temp.list)
!
      lun = 20
!
      CALL rdtemplist(lun,n_dim_t,n_t,                                  &
     &            nam_t,stnr_t,lat_t,lon_t)

      temgeo%gridtype   = 'regular_ll'
      temgeo%nlon       = n_t
      temgeo%nlat       = 1
      temgeo%arakawa    = 'A'

!
!-------------------------------------------------------------------------------
!
! default (missing) values in output data arrays
!

!
!     Set output array to missing value indicator
!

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
      ps_s => allvar(j,:)
      desc(j) = 'PSS'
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
      n75_s => allvar(j,:)
      desc(j) = 'N75'
      acct(j) = 0

      j=j+1
      cb_s => allvar(j,:)
      desc(j) = 'CH'
      acct(j) = 0

      j=j+1
      lc_s => allvar(j,:)
      desc(j) = 'LC'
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

      j=j+1
      ttp1_s => allvar(j,:)
      desc(j) = 'TTP1'
      acct(j) = 0

      j=j+1
      ttp2_s => allvar(j,:)
      desc(j) = 'TTP2'
      acct(j) = 0

      j=j+1
      ddp1_s => allvar(j,:)
      desc(j) = 'DDP1'
      acct(j) = 0

      j=j+1
      ddp2_s => allvar(j,:)
      desc(j) = 'DDP2'
      acct(j) = 0

      j=j+1
      ffp1_s => allvar(j,:)
      desc(j) = 'FFP1'
      acct(j) = 0

      j=j+1
      ffp2_s => allvar(j,:)
      desc(j) = 'FFP2'
      acct(j) = 0

      j=j+1
      rhp1_s => allvar(j,:)
      desc(j) = 'RHP1'
      acct(j) = 0

      j=j+1
      rhp2_s => allvar(j,:)
      desc(j) = 'RHP2'
      acct(j) = 0

      j=j+1
      qqp1_s => allvar(j,:)
      desc(j) = 'QQP1'
      acct(j) = 0

      j=j+1
      qqp2_s => allvar(j,:)
      desc(j) = 'QQP2'
      acct(j) = 0

      j=j+1
      tdp1_s => allvar(j,:)
      desc(j) = 'TDP1'
      acct(j) = 0

      j=j+1
      tdp2_s => allvar(j,:)
      desc(j) = 'TDP2'
      acct(j) = 0

      j=j+1
      txp1_s => allvar(j,:)
      desc(j) = 'TXP1'
      acct(j) = 0

      j=j+1
      txp2_s => allvar(j,:)
      desc(j) = 'TXP2'
      acct(j) = 0

      j=j+1
      tmp1_s => allvar(j,:)
      desc(j) = 'TNP1'
      acct(j) = 0

      j=j+1
      tmp2_s => allvar(j,:)
      desc(j) = 'TNP2'
      acct(j) = 0

      j=j+1
      pa1_s => allvar(j,:)
      desc(j) = 'PA1'
      acct(j) = 0

      j=j+1
      pa2_s => allvar(j,:)
      desc(j) = 'PA2'
      acct(j) = 0

      j=j+1
      dsn_s => allvar(j,:)
      desc(j) = 'DSN'
      acct(j) = 0

      j=j+1
      dsnp1_s => allvar(j,:)
      desc(j) = 'DSNP1'
      acct(j) = 0

      j=j+1
      dsnp2_s => allvar(j,:)
      desc(j) = 'DSNP2'
      acct(j) = 0

      j=j+1
      wsn_s => allvar(j,:)
      desc(j) = 'WSN'
      acct(j) = 0

      j=j+1
      grad_s => allvar(j,:)
      desc(j) = 'GRAD'
      acct(j) = key%endstep

      j=j+1
      dni_s => allvar(j,:)
      desc(j) = 'DNI'
      acct(j) = key%endstep

      j=j+1
      lwavr_s => allvar(j,:)
      desc(j) = 'LW'
      acct(j) = key%endstep

      j=j+1
      swavr_s => allvar(j,:)
      desc(j) = 'SWDIR'
      acct(j) = key%endstep

      j=j+1
      nswrs_s => allvar(j,:)
      desc(j) = 'NSW'
      acct(j) = key%endstep
      
      j=j+1
      nlwrs_s => allvar(j,:)
      desc(j) = 'NLW'
      acct(j) = key%endstep

      j=j+1
      csnsw_s => allvar(j,:)
      desc(j) = 'CSNSW'
      acct(j) = key%endstep

      j=j+1
      csnlw_s => allvar(j,:)
      desc(j) = 'CSNLW'
      acct(j) = key%endstep

      IF ( j /=  maxsvar ) THEN
        WRITE(6,*)'Number of parameters in allvar is not equal to maxsvar (j,maxsvar)',&
        & j,maxsvar
        CALL abort
      ENDIF

      if (lmaxmin ) then
        t2m_up_max = err_ind
        t2m_up_min = err_ind
        w10m_up_max = err_ind
        w10m_up_min = err_ind
        prec_up_max = err_ind
        prec_up_min = err_ind
      endif

      pmsl_s   = err_ind
      pss_s    = err_ind
      ntotal_s = err_ind
      q2m_s    = err_ind
      td2m_s   = err_ind
      t2m_s    = err_ind
      rh2m_s   = err_ind
      u10m_s   = err_ind
      v10m_s   = err_ind
      dsnp_s   = err_ind
      patch_s  = err_ind 
      grad_s   = err_ind 
      dni_s    = err_ind 
      lwavr_s  = err_ind 
      swavr_s  = err_ind 
      nswrs_s  = err_ind 
      nlwrs_s  = err_ind 
      csnsw_s  = err_ind 
      csnlw_s  = err_ind 

!
      ALLOCATE(fis_t(n_dim_t),                                          &
     &         fi_t(n_dim_t,nlev_t),                                    &
     &         tt_t(n_dim_t,nlev_t),                                    &
     &         td_t(n_dim_t,nlev_t),                                    &
     &         qq_t(n_dim_t,nlev_t),                                    &
     &         rh_t(n_dim_t,nlev_t),                                    &
     &         dd_t(n_dim_t,nlev_t),                                    &
     &         ff_t(n_dim_t,nlev_t),                                    &
     &         uu_t(n_dim_t,nlev_t),                                    &
     &         vv_t(n_dim_t,nlev_t),                                    &
     &      u_reg_t(n_dim_t,nlev_t),                                    &
     &      v_reg_t(n_dim_t,nlev_t))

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
!
!-------------------------------------------------------------------------------
!
!     Destaggering 

      IF (modgeo%arakawa /= temgeo%arakawa) THEN

         DO jlev=toplev,modgeo%nlev
            CALL restag(u(:,:,jlev),                                    &
     &           modgeo%nlon,modgeo%nlat,                               &
     &           modgeo%arakawa,                                        &
     &           temgeo%arakawa,'u')

            CALL restag(v(:,:,jlev),                                    &
     &           modgeo%nlon,modgeo%nlat,                               &
     &           modgeo%arakawa,                                        &
     &           temgeo%arakawa,'v')
         ENDDO

      ENDIF
!-------------------------------------------------------------------------------
! Calculate mean sea level pressure and 2 meter relative humidity
!
      IF ( ALL( ABS( pmsl - err_ind) < 1.e-6_jprb) .AND.                &
     &     ALL( ABS( ps   - err_ind) > 1.e-6_jprb) .AND. use_ua ) THEN

         CALL pmslcom(ps,fis,t2m(:,:,0),pmsl,                           &
     &        modgeo%nlon,modgeo%nlat)

         ALLOCATE(ph(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev+1))
         ALLOCATE(pf(modgeo%nlon,modgeo%nlat,toplev:modgeo%nlev))

         ph(:,:,modgeo%nlev+1) = ps
         DO j=modgeo%nlev,toplev,-1
           ph(:,:,j) = ahalf(j) + bhalf(j) * ps
           pf(:,:,j) = afull(j) + bfull(j) * ps
         ENDDO

         CALL mslphor(modgeo%nlon,modgeo%nlat,modgeo%nlev,              &
     &                toplev,                                           &
     &                fis,pf,ph,t,q,pmsl)

         DEALLOCATE(pf,ph)

      ENDIF

      DO i=0,npatch
       IF ( ALL( ABS(  q2m(:,:,i) - err_ind) < 1.e-6_jprb) .AND.         &
            ALL( ABS( rh2m(:,:,i) - err_ind) > 1.e-6_jprb) .AND.         &
     &      ALL( ABS(   ps(:,:)   - err_ind) > 1.e-6_jprb)      )then
        CALL rh2m_to_q2m(t2m(:,:,i),q2m(:,:,i),                        &
     &                   ps,rh2m(:,:,i),                               &
     &                   modgeo%nlon,modgeo%nlat)
       ENDIF
      ENDDO

      IF ( ALL( ABS( rh2m(:,:,0) - err_ind) < 1.e-6_jprb) )then
        CALL relhum2m(ts,t2m(:,:,0),q2m(:,:,0),ps,rh2m(:,:,0),         &
     &                modgeo%nlon,modgeo%nlat)
      ENDIF

!
!-------------------------------------------------------------------------------
!
! horizontal interpolation for SYNOP stations
!
      if ( search_radius > 0 ) then
       t2m_up_max  = err_ind
       t2m_up_min  = err_ind
       w10m_up_max = err_ind
       w10m_up_min = err_ind
       prec_up_max = err_ind
       prec_up_min = err_ind
      endif

      CALL horint_s(modgeo%nlon,modgeo%nlat,npatch,maxpatch,            &
     &              ps,pmsl,ntotal,vis,dsn,wsn,q2m,td2m,                &
     &              cb,lc,n75,patch,                                    &
     &              grad,dni,lwavr,swavr,                               &
     &              nswrs,nlwrs,csnsw,csnlw,                            &
     &              t2m,rh2m,u10m,v10m,accprt,                          &
     &              fis,mask,                                           &
     &              tmin,tmax,                                          &
     &              gust,gus1,wmax,                                     &
     &              n_dim_s,n_s,                                        &
     &              lat_s,lon_s,                                        &
     &              inside_s,                                           &
     &              pmsl_s,pss_s,ntotal_s,vis_s,dsnp_s,wsn_s,q2m_s,     &
     &              cb_s,lc_s,n75_s,patch_s,                            &
     &              grad_s,dni_s,lwavr_s,swavr_s,                       &
     &              nswrs_s,nlwrs_s,csnsw_s,csnlw_s,                    &
     &              td2m_s,t2m_s,rh2m_s,u10m_s,v10m_s,                  &
     &              accprt_s,fi_s,                                      &
     &              txp_s,tmp_s,gu_s,g6_s,wx_s,                         &
     &              t2m_up_max, t2m_up_min,                             &
     &              w10m_up_max, w10m_up_min,                           &
     &              prec_up_max, prec_up_min,                           &
     &              modgeo,syngeo,iexclude,                             &
     &              height_s(1:n_s),lmrgp,                              &
     &              scan_radius,search_radius,err_ind,lprintrad)

      DEALLOCATE(t2m,td2m,rh2m,q2m,u10m,v10m,accprt,tmin,tmax,dsn,wsn)

! adiabatic height correction of station values
! T2M_corr=T2M+[(STATION_HEIGHT-MODEL_HEIGHT)*ADIABATIC_LAPSE_RATE]
! ex: STATION_HEIGHT = 400 masl; MODEL_HEIGHT = 500 masl T2M = 10
!     T2M_corr=10+(400-500)*(-0.0065)=10+0.6=10.6
      IF ( lhcorr ) THEN
        DO i=0,npatch
         DO j=1,n_s
          IF( inside_s(j) .AND. ntotal_s(j) .ge. 0._jprb ) THEN
              t2m_s(j,i)=t2m_s(j,i)+                                        &
     &        ((height_s(j)-(fi_s(j)/gravit))*(-tlapse))
          ENDIF
         ENDDO
        ENDDO
        if (lmaxmin ) then
         DO j=1,n_s
          IF( inside_s(j) .AND. ntotal_s(j) .ge. 0._jprb ) THEN
              t2m_up_max(j)=t2m_up_max(j)+                              &
     &        ((height_s(j)-(fi_s(j)/gravit))*(-tlapse))
              t2m_up_min(j)=t2m_up_min(j)+                              &
     &        ((height_s(j)-(fi_s(j)/gravit))*(-tlapse))
          ENDIF
         ENDDO
        ENDIF
      ENDIF

      do_temp = .TRUE.
      IF ( search_radius > 0 ) THEN
         do_temp = .FALSE.
      ENDIF

      IF ( do_temp .AND. use_ua .AND.                                   &
     &     (found_any_plev .OR. found_any_mlev )) then
!
!-------------------------------------------------------------------------------
!
! modify first level for geopotential calculation
!
      ahalf(1) = ahalf(2)/4._jprb
      bhalf(1) = 0._jprb
!
!-------------------------------------------------------------------------------
!
! vertical interpolation to pressure levels
!
      IF ( found_any_plev ) THEN

!        c
!        c Calculate q from rh if needed
!        c

         DO j=1,nlev_t

            IF ( ANY( ABS( qqp(:,:,j) - err_ind) < 1.e-6_jprb)  .AND.   &
     &           ALL( ABS( rhp(:,:,j) - err_ind) > 1.e-6_jprb)  ) THEN
              CALL rhtoq(ttp(:,:,j),qqp(:,:,j),pres_t(j),               &
     &                   rhp(:,:,j),modgeo%nlon,modgeo%nlat)
            ENDIF
         ENDDO

      ELSEIF ( found_any_mlev ) THEN

        CALL precal(modgeo%nlon,modgeo%nlat,                            &
     &              modgeo%nlev,toplev,                                 &
     &              nlev_t,                                             &
     &              fis,ps,ts_t,t,td,                                   &
     &              q,u,v,rh,                                           &
     &              lhave_rh,                                           &
     &              afull,bfull,ahalf,bhalf,                            &
     &              pres_t(1:nlev_t),                                   &
     &              fip,ttp,tdp,rhp,uup,vvp,qqp)

      ELSE

        WRITE(6,*)                                                      &
     &  'No model or pressure levels found, TEMP not considered'
        do_temp = .FALSE.

      ENDIF
!
      DEALLOCATE(ps,ts,ts_t,t,q,u,v,td,                                 &
     &           afull,bfull,ahalf,bhalf)
!-------------------------------------------------------------------------------
!
! Horizontal interpolation for TEMP stations
!
      CALL horint_t(modgeo%nlon,modgeo%nlat,nlev_t,                     &
     &              fip,ttp,tdp,rhp,uup,vvp,qqp,                        &
     &              fis,                                                &
     &              n_dim_t,n_t,                                        &
     &              lat_t,lon_t,                                        &
     &              inside_t,                                           &
     &              fi_t,tt_t,rh_t,uu_t,vv_t,qq_t,                      &
     &              fis_t,td_t,                                         &
     &              modgeo,temgeo,iexclude)

      DEALLOCATE(fip,ttp,tdp,rhp,uup,vvp,qqp)

      ENDIF ! do_temp

!
!-------------------------------------------------------------------------------
!
! Rotate SYNOP 10 meter winds and convert to direction and speed
!
         do_prepare_rotation = .TRUE.
         rotate_a_field      = .FALSE.

         ALLOCATE(rp_lat(1:n_s),rp_lon(1:n_s))
         rp_lat = lat_s(1:n_s)
         rp_lon = lon_s(1:n_s)

         DO i=0,npatch
         CALL rotate_winds(modgeo,syngeo,                               &
     &        u10m_s(1:n_s,i),    v10m_s(1:n_s,i),                      &
     &        u10m_reg_s(1:n_s,i),v10m_reg_s(1:n_s,i))
         ENDDO
         CALL clear_rotation

!
!
       DO j=1,n_s
!
         if( inside_s(j) ) then
!
            tt_s(j) = t2m_s(j,0)
            IF ( td2m_s(j,0) > 0._jprb .AND. &
                  q2m_s(j,0) > 0._jprb ) THEN
             td_s(j) = td2m_s(j,0)
             qq_s(j) = q2m_s(j,0)
            ENDIF
            IF (rh2m_s(j,0) .gt. 10) then
               rh_s(j)=err_ind
            ELSE
               rh_s(j) = rh2m_s(j,0)*100._jprb
            ENDIF
            IF ( u10m_reg_s(j,0) > err_ind .AND. &
     &           v10m_reg_s(j,0) > err_ind ) THEN
             ff_s(j) = sqrt( u10m_reg_s(j,0)**2 +                          &
     &                       v10m_reg_s(j,0)**2   )
             zdd     = atan2(u10m_reg_s(j,0),v10m_reg_s(j,0))
             dd_s(j) = zdd*180._jprb/pi + 180._jprb
            ENDIF

            tm_s(j) = tmp_s(j,0)
            tx_s(j) = txp_s(j,0)
            dsn_s(j) = dsnp_s(j,0)

           IF ( ASSOCIATED(tdp1_s) ) THEN
            IF ( ABS(t2m_s(j,1)-err_ind)>1.e-6_jprb ) THEN
             ttp1_s(j) = t2m_s(j,1)
             tdp1_s(j) = td2m_s(j,1)
             qqp1_s(j) = q2m_s(j,1)
             IF (rh2m_s(j,1) .gt. 10) then
               rhp1_s(j)=err_ind
             ELSE
               rhp1_s(j) = rh2m_s(j,1)*100._jprb
             ENDIF

             IF ( u10m_reg_s(j,1) > err_ind .AND.                       &
     &            v10m_reg_s(j,1) > err_ind ) THEN
               ffp1_s(j) = sqrt( u10m_reg_s(j,1)**2 +                   &
        &                        v10m_reg_s(j,1)**2   )
               zdd     = atan2(u10m_reg_s(j,1),v10m_reg_s(j,1))
               ddp1_s(j) = zdd*180._jprb/pi + 180._jprb
             ENDIF
             tmp1_s(j) = tmp_s(j,1)
             txp1_s(j) = txp_s(j,1)
             dsnp1_s(j) = dsnp_s(j,1)
            ENDIF

            IF ( ABS(t2m_s(j,2)-err_ind)>1.e-6_jprb ) THEN
             ttp2_s(j) = t2m_s(j,2)
             tdp2_s(j) = td2m_s(j,2)
             qqp2_s(j) = q2m_s(j,2)
             IF (rh2m_s(j,2) .gt. 10) then
               rhp2_s(j)=err_ind
             ELSE
               rhp2_s(j) = rh2m_s(j,2)*100._jprb
             ENDIF
             IF ( u10m_reg_s(j,2) > err_ind .AND.                       &
     &            v10m_reg_s(j,2) > err_ind ) THEN
               ffp2_s(j) = sqrt( u10m_reg_s(j,2)**2 +                   &
        &                        v10m_reg_s(j,2)**2   )
               zdd     = atan2(u10m_reg_s(j,2),v10m_reg_s(j,2))
               ddp2_s(j) = zdd*180._jprb/pi + 180._jprb
             ENDIF
             tmp2_s(j) = tmp_s(j,2)
             txp2_s(j) = txp_s(j,2)
             dsnp2_s(j) = dsnp_s(j,2)
            ENDIF
           ENDIF

           IF ( patch_s(j,1) >= 0._jprb .OR. patch_s(j,2) >=0._jprb ) THEN
            pa1_s(j) = patch_s(j,1)
            pa2_s(j) = patch_s(j,2)
            IF ( pa2_s(j) == err_ind ) pa1_s(j) = 1.0_jprb
            IF ( pa1_s(j) == err_ind ) pa2_s(j) = 1.0_jprb
           ENDIF
!
         end if
!
       ENDDO

      DO j=1,n_s
!
         if( inside_s(j) ) then
!
            IF ( n75_s(j) .ge. 0._jprb )                                &
     &      n75_s(j) = float(nint(n75_s(j)*8._jprb))

            IF ( lc_s(j) .ge. 0._jprb )                                 &
     &      lc_s(j) = float(nint(lc_s(j)*8._jprb))

            IF ( ntotal_s(j) .ge. 0._jprb )                             &
     &      nn_s(j) = float(nint(ntotal_s(j)*8._jprb))

            IF ( pmsl_s(j) .ge. 0._jprb )                               &
            pp_s(j) = pmsl_s(j)*0.01_jprb

            IF ( pss_s(j) .ge. 0._jprb )                                &
            ps_s(j) =  pss_s(j)*0.01_jprb
            IF ( .NOT. is_analysis ) &
            rr_s(j) = accprt_s(j)
            fi_s(j) = fi_s(j) / gravit
!
         end if
!
      ENDDO
!
!-------------------------------------------------------------------------------
      IF ( do_temp ) then
!
! Rotate TEMP winds and convert to direction and speed
!
      do_prepare_rotation = .TRUE.
      rotate_a_field      = .FALSE.

      ALLOCATE(rp_lat(1:n_t),rp_lon(1:n_t))

      rp_lat = lat_t(1:n_t)
      rp_lon = lon_t(1:n_t)

      DO jlev=1,nlev_t
         CALL rotate_winds(modgeo,temgeo,                               &
     &        uu_t(1:n_t,jlev),vv_t(1:n_t,jlev),                        &
     &        u_reg_t(1:n_t,jlev),v_reg_t(1:n_t,jlev))
      ENDDO

      CALL clear_rotation
!
      DO j=1,n_t
!
         if( inside_t(j) ) then
!
            DO jlev=1,nlev_t

               IF (  ABS(fi_t(j,jlev) - err_ind ) < 1.e-6_jprb  .OR.    &
     &             ((ABS(fi_t(j,jlev) - err_ind ) > 1.e-6_jprb) .AND.   &
     &              fi_t(j,jlev) < fis_t(j)) ) THEN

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

               ELSE
!
                  IF ( ABS(fi_t(j,jlev) - err_ind ) > 1.e-6_jprb )      &
     &            fi_t(j,jlev)   =  fi_t(j,jlev)/gravit

                  IF ( ABS(rh_t(j,jlev) - err_ind ) > 1.e-6_jprb )      &
     &            rh_t(j,jlev)   =  rh_t(j,jlev)*100._jprb

                  IF (  ABS(uu_t(j,jlev) - err_ind ) > 1.e-6_jprb       &
     &            .AND. ABS(vv_t(j,jlev) - err_ind ) > 1.e-6_jprb ) THEN

                  ff_t(j,jlev)   = sqrt( u_reg_t(j,jlev)**2 +           &
     &                                   v_reg_t(j,jlev)**2     )
                  zdd       = atan2(u_reg_t(j,jlev),v_reg_t(j,jlev))
                  dd_t(j,jlev) = zdd*180._jprb/pi + 180._jprb

                  ENDIF

               ENDIF
!
            ENDDO
!
         end if
!
         fis_t(j) = fis_t(j) / gravit
!
      ENDDO

      ENDIF ! do_temp
!
!-------------------------------------------------------------------------------
!
! output of extracted data
!

      IF (prefer_time_resolution /= 's' ) THEN
        WRITE(6,*)'Seconds is only supported'
        CALL ABORT
      ELSE
        WRITE(cdate,'(I8,I2.2,2(A1,I2.2))') &
        key%date,key%time/10000,':',MOD(key%time,10000)/100, &
        ':',MOD(key%time,100)
        WRITE(cff,'(a1,i3.3,a1,2(i2.2,a1))') &
        '+',key%endstep/3600,'h',MOD(key%endstep,3600)/60,'m', &
        MOD(key%endstep,60)
      ENDIF

      filnam = ' '
      IF (lmaxmin ) THEN
         filnam = 'vups'
      ELSEIF ( is_analysis .and. key%endstep == 0 ) THEN
         filnam = 'vfld'//TRIM(exp)//TRIM(cdate)
      ELSE
         filnam = 'vfld'//TRIM(exp)//TRIM(cdate)//TRIM(cff)
      ENDIF

      WRITE(6,*)'OUTPUT TO:',TRIM(filnam)

!
!     Check missing value indicator
!
      useful_sv = .FALSE.
      DO j=1,maxsvar
        useful_sv(j) =(ANY(ABS(allvar(j,1:n_s)-err_ind)>1.e-6_jprb))
      ENDDO
      n_v_useful = count(useful_sv)
      ALLOCATE(wvar(n_v_useful))
!
      n_s_inside = 0
      DO j=1,n_s
        IF (inside_s(j)) n_s_inside = n_s_inside + 1
      ENDDO


      n_t_inside = 0
      IF ( use_ua ) THEN
       DO j=1,n_t
        IF (inside_t(j)) n_t_inside = n_t_inside + 1
       ENDDO
      ELSE
       inside_t(:) = .FALSE.
      ENDIF
!
      open(16,file=filnam,form='formatted',status='unknown')
!
      IF (lmaxmin ) then

         WRITE(16,200)n_s_inside,version_flag
         DO j=1,n_s
            IF ( .NOT. inside_s(j)) cycle
            WRITE(16,201) stnr_s(j),lat_s(j),lon_s(j),fi_s(j),          &
     &         tt_s(j),t2m_up_min(j), t2m_up_max(j),                    &
     &         ff_s(j),w10m_up_min(j), w10m_up_max(j),                  &
     &         rr_s(j),prec_up_min(j), prec_up_max(j)
         ENDDO

      ELSE

         cformat='(1x,i9.5,2f11.5,f8.1,XXen14.4e2)'
         WRITE(cformat(22:23),'(I2.2)')n_v_useful

         WRITE(16,998)n_s_inside,n_t_inside,version_flag
         WRITE(16,*)n_v_useful
         DO j=1,maxsvar
           IF ( useful_sv(j) ) WRITE(16,*)desc(j),acct(j)
         ENDDO

         DO j=1,n_s

           IF ( .NOT. inside_s(j)) cycle

           kk = 1
           DO k=1,maxsvar
             IF ( useful_sv(k) ) then
               wvar(kk) = allvar(k,j)
               kk = kk + 1
             ENDIF
           ENDDO

           WRITE(16,cformat)stnr_s(j),                                  &
     &       lat_s(j),lon_s(j),                                         &
     &       wvar

         ENDDO
!
         WRITE(16,*)nlev_t
         WRITE(16,*)8
         WRITE(16,*)'PP',0
         WRITE(16,*)'FI',0
         WRITE(16,*)'TT',0
         WRITE(16,*)'RH',0
         WRITE(16,*)'DD',0
         WRITE(16,*)'FF',0
         WRITE(16,*)'QQ',0
         WRITE(16,*)'TD',0

         DO j=1,n_t

         IF ( .NOT. inside_t(j)) cycle

         WRITE(16,1000)stnr_t(j),lat_t(j),lon_t(j),fis_t(j)
            DO jlev=1,nlev_t
               WRITE(16,1001)pres_t(jlev),fi_t(j,jlev),                 &
     &                    tt_t(j,jlev),rh_t(j,jlev),                    &
     &                    dd_t(j,jlev),ff_t(j,jlev),                    &
     &                    qq_t(j,jlev),td_t(j,jlev)
            ENDDO
         ENDDO

      ENDIF
!
      close(16)
!

  200 FORMAT(2i4)
  201 FORMAT(1x,i9.5,2F11.5,F8.1,9f6.1)
  998 FORMAT(1x,3i6)
 1000 FORMAT(1x,i9.5,2F11.5,F9.1)
 1001 FORMAT                                                            &
     &     (1x,f5.0,f7.0,f6.1,f6.1,f5.0,f5.0,en13.3e2,f6.1,5f8.1)
!
      END PROGRAM
