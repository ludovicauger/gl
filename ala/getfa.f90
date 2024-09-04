 SUBROUTINE GETFA(nlev,nx,ny,mp, &
                  fis,PS,T,Q,u,v,ts, &
     &            t2m,rh2m,u10m,v10m,gus6,accprt, &
     &            vis,dsn,wsn,tmin,tmax,mslp, &
     &            grad,dni,lwavr, &
     &            swavr,nswrs,nlwrs, &
     &            csnsw,csnlw, &
     &            ntotal,mask,land_limit, &
     &            lc,cb,n75,patch, &
     &            fip,tp,qp,rhp,up,vp, &
     &            pres_t,nlev_t, &
     &            key, &
     &            afull,bfull, &
     &            err_ind,found_lsm, &
     &            fid,larome,is_analysis, &
     &            found_any_plev,found_any_mlev, &
     &            found_patch,nfile,screen_lvl_file, &
     &            lprintrad)


!
!     Read HARMONIE data for verification. Input format can be either 
!     GRIB or FA controlled by the namelist variable input_format.
!     To make sure this works the GRIB parameters has to be used
!

      USE glkind,           ONLY : jpim,jprb
      USE typez,            ONLY : grib_api_key, geometry, trans
      USE grib_api_list,    ONLY : glist, soft_check_key, soft_check_key_name, &
                                   init_grib_api_key, print_grib_api_key
      USE glspectral,       ONLY : do_spectral, setup_spectral
      USE namelist_control, ONLY : input_format,rmisval,lignore_shortname
      USE fa_and_grib,      ONLY : fill_grib_info
      USE konstants,        ONLY : zz,pfull,lprep_helpers,clear_helpers
      USE grib_api, ONLY : grib_new_from_samples,grib_set,grib_release

      IMPLICIT NONE
!
!-------------------------------------------------------------------
      CHARACTER(LEN=12), PARAMETER :: &
      patch_name(8) = (/'T2M_P   ', &
                      & 'HU2M_P  ', &
                      & 'ZON10M_P', &
                      & 'MER10M_P', &
                      & 'T2MMIN_P', &
                      & 'T2MMAX_P', &
                      & 'DSN_T_P ', &
                      & 'PATCH   '/)
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim) nlev,nx,ny,mp,nfile,nlev_t,i,j,k, &
     &                   screen_lvl_file
      LOGICAL larome,found_any_plev,found_any_mlev,found_patch, &
              is_analysis
      REAL(KIND=jprb) :: &
     &  accprt(nx,ny),     accprc(nx,ny), &
     &    gus6(nx,ny), &
     &     vis(nx,ny), &
     &     cb(nx,ny), &
     &    n75(nx,ny), &
     &  pf(nx,ny)
     REAL(KIND=jprb), TARGET :: &
     &      ts(nx,ny), ntotal(nx,ny),&
     &     fis(nx,ny),         PS(nx,ny), &
     &     wsn(nx,ny), &
     &     grad(nx,ny),dni(nx,ny),lwavr(nx,ny),&
     &     swavr(nx,ny),nswrs(nx,ny),nlwrs(nx,ny),&
     &     csnsw(nx,ny),csnlw(nx,ny),&
     &  patch(nx,ny,mp), &
     &    mslp(nx,ny), &
     &     lc(nx,ny), &
     &     tcc(nx,ny,NLEV), &
     &       T(nx,ny,NLEV),     Q(nx,ny,NLEV), &
     &       u(nx,ny,NLEV),     v(nx,ny,NLEV), &
     &     t2m(nx,ny,0:mp),        rh2m(nx,ny,0:mp), &
     &    u10m(nx,ny,0:mp),        v10m(nx,ny,0:mp), &
     &    tmin(nx,ny,0:mp),        tmax(nx,ny,0:mp), &
     &    dsn(nx,ny,0:mp), &
     & fip(nx,ny,nlev_t), &
     & tp(nx,ny,nlev_t), &
     & qp(nx,ny,nlev_t), &
     & rhp(nx,ny,nlev_t), &
     & up(nx,ny,nlev_t), &
     & vp(nx,ny,nlev_t)

     REAL(KIND=jprb), SAVE, ALLOCATABLE :: hydro(:,:,:), frland(:,:)

     REAL(KIND=jprb)   , INTENT(IN) :: pres_t(nlev_t)

     REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)
     REAL(KIND=jprb), ALLOCATABLE :: fldwrk1(:,:)
     REAL(KIND=jprb), ALLOCATABLE :: winds(:,:,:)
     REAL(KIND=jprb), POINTER :: fpoint(:,:) => NULL()
     REAL(KIND=jprb), POINTER :: ppoint(:,:) => NULL()

      REAL(KIND=jprb)    afull(NLEV),bfull(NLEV), &
     &        land_limit, &
     &        err_ind
      INTEGER(KIND=jpim) fid,gid,ipar, &
     &                   ilev,ierr

      LOGICAL :: mask(nx,ny),found_lsm, &
                 rotate_winds_patch,readme

      INTEGER, SAVE :: ivisibility,icb,in75
      LOGICAL, SAVE :: rotate_winds

      TYPE(grib_api_key ), TARGET :: key,windkey(2),orgkey,lsmkey
      TYPE(grib_api_key ), POINTER :: rkey => NULL()
      TYPE(geometry), POINTER :: geo => NULL()
      TYPE(geometry) :: subgeo

      CHARACTER(LEN=12) :: &
      chydro(5) = (/'LIQUID_WATER','SOLID_WATER ','RAIN        ','SNOW        ','GRAUPEL     '/)
      CHARACTER(LEN=6) :: plev = ''
      CHARACTER(LEN=3) :: cpatch

      LOGICAL :: lprintrad

!
!-------------------------------------------------------------------
!

      IF ( nfile == 1 ) rotate_winds=.TRUE.

      tcc = err_ind

      key%tri = 0
      orgkey = key
      geo => glist(fid)%geo

      ! support geometry
      subgeo = geo
      subgeo%nlon = nx
      subgeo%nlat = ny

      ! Clone a GRIB1 message from a suitable example
      CALL grib_new_from_samples(gid,'GRIB1')
      CALL grib_set(gid,'centre',geo%center)

      ! Prepare the spectral reading
      IF ( input_format == 'FA' .AND. &
    &      do_spectral          .AND. &
    &      geo%nlon_e > 0       .AND. &
           geo%nlat_e > 0 )           &
    &    CALL setup_spectral(geo)

!
!-----------------------------------------------------------------------
!
!*  READ MODEL LEVEL DATA AND SURFACE DATA
    ALLOCATE(fldwrk(geo%nlon,geo%nlat))
    ALLOCATE(fldwrk1(geo%nlon,geo%nlat))
!
!   Remember that nx = nlon - nlon_e
!   Remember that ny = nlat - nlat_e
!
!*  Read fis,ps,mslp
!
    DO ipar=1,3

     SELECT CASE(ipar)
      CASE(1)
       lsmkey = key
       lsmkey%faname = 'SPECSURFGEOPOTEN'
       lsmkey%endstep = -1
       lsmkey%tri = -1
       lsmkey%pdtn = -1
       rkey => lsmkey
       fpoint => fis
       key%tri     = -1
       key%pdtn    = -1
       key%endstep = -1
      CASE(2)
       key%faname = 'SURFPRESSION'
       rkey => key
       fpoint => ps
      CASE(3)
       key%faname = 'MSLPRESSURE'
       rkey => key
       fpoint => mslp
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb)) THEN
      IF ( input_format == 'FA' ) THEN 
        CALL soft_check_key_name(rkey,glist(fid)%key,glist(fid)%nkey)
      ELSE
        CALL fill_grib_info(gid,rkey)
        CALL soft_check_key(rkey,glist(fid)%key,glist(fid)%nkey)
      ENDIF
      IF ( rkey%pos == -1 ) THEN
        WRITE(6,*)'Not found:',rkey%faname
        fpoint = err_ind
      ELSE
        CALL aread(fid,geo%nlon,geo%nlat,rkey,fldwrk)
        CALL print_grib_api_key('Found:',rkey,.FALSE.)
        fpoint = fldwrk(1:nx,1:ny)
        IF ( ipar == 2 ) THEN
          IF (MAXVAL(fpoint) < 100._jprb ) fpoint = EXP(fpoint)
        ENDIF
      ENDIF
     ENDIF

    ENDDO

    IF ( .NOT. found_any_mlev .AND. .NOT. found_any_plev ) THEN

     key%levtype = 'Pressure'
     DO ilev=1,nlev_t

        key%level = NINT(pres_t(ilev))
        plev = 'P'
        SELECT CASE(key%level)
         CASE(:999)
           WRITE(plev(2:6),'(I3.3,I2.2)')key%level,0
         CASE(1000:)
           WRITE(plev(2:6),'(I3.3,I2.2)')key%level-1000,0
         CASE DEFAULT
           CALL ABORT
        END SELECT

       DO ipar=1,6

       SELECT CASE(ipar)
        CASE(1)
         key%faname    = plev//'TEMPERATURE'
         fpoint => tp(:,:,ilev)
        CASE(2)
         key%faname    = plev//'HUMI_RELAT'
         fpoint => rhp(:,:,ilev)
        CASE(3)
         key%faname    = plev//'HUMI.SPECI'
         fpoint => qp(:,:,ilev)
        CASE(4)
         key%faname    = plev//'WIND.U.PHY'
         fpoint => up(:,:,ilev)
        CASE(5)
         key%faname    = plev//'WIND.V.PHY'
         fpoint => vp(:,:,ilev)
        CASE(6)
         key%faname    = plev//'GEOPOTENTI'
         fpoint => fip(:,:,ilev)
       END SELECT

       CALL fill_grib_info(gid,key)
       CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
       IF ( key%pos == -1 ) THEN
          fpoint = err_ind
       ELSE
          CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
          CALL print_grib_api_key('Found:',key)
          fpoint = fldwrk(1:nx,1:ny)
       ENDIF
       found_any_plev = ( found_any_plev .OR. ( key%pos /= -1 ) )

      ENDDO
     ENDDO

    ENDIF

    IF ( .NOT. found_any_plev .and. .NOT. found_any_mlev) THEN

     ! Read model level fields

     IF ( ANY ( ABS (t(:,:,1) - err_ind) < 1.e-6_jprb)) THEN

      key%levtype = 'hybrid'

      LEV_LOOP : DO ilev=1,nlev

        key%level = ilev
        WRITE(plev(1:4),'(A1,I3.3)')'S',ilev
        DO ipar=1,5

         key%loptional = .FALSE.
         SELECT CASE(ipar)
          CASE(1)
           key%faname    = plev(1:4)//'TEMPERATURE'
           fpoint => t(:,:,ilev)
          CASE(2)
           key%faname    = plev(1:4)//'HUMI.SPECIFI'
           fpoint => q(:,:,ilev)
          CASE(3)
           key%faname    = plev(1:4)//'WIND.U.PHYS'
           fpoint => u(:,:,ilev)
          CASE(4)
           key%faname    = plev(1:4)//'WIND.V.PHYS'
           fpoint => v(:,:,ilev)
          CASE(5)
           key%faname    = plev(1:4)//'CLOUD_FRACTI'
           key%loptional = .TRUE.
           fpoint => tcc(:,:,ilev)
         END SELECT

         CALL fill_grib_info(gid,key)
         CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)

         IF ( key%pos == -1 .AND. .NOT. key%loptional ) THEN

          WRITE(6,*)'No model level data found in getfa'
          found_any_mlev = .FALSE.
          EXIT LEV_LOOP

         ELSEIF ( key%pos /= -1 )THEN

          CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
          CALL print_grib_api_key('Found:',key)
          fpoint = fldwrk(1:nx,1:ny)
          found_any_mlev = .TRUE.

         ENDIF

       ENDDO
      ENDDO LEV_LOOP
     ENDIF

     ! CANARI in CY46 produces crap
     IF ( ANY ( t(:,:,:) < 100.0_jprb) .OR. &
          ANY ( t(:,:,:) > 400.0_jprb) ) THEN
          t(:,:,:) = err_ind
     ENDIF

    ENDIF

    !
    ! Read lowest model level data for visibility calculations
    !

    IF ( nfile == 1 ) THEN
      ivisibility = -1
      icb  = -1
      in75 = -1
      ALLOCATE(hydro(nx,ny,5))
      hydro = err_ind
    ENDIF

    IF ( ivisibility < 0 ) THEN

     IF ( ANY ( ABS (t(:,:,nlev) - err_ind) < 1.e-6_jprb)) THEN

      ! Try to read lowest model level temperature
      key%faname    = 'SNNNTEMPERATURE'
      WRITE(key%faname(2:4),'(I3.3)')nlev
      CALL fill_grib_info(gid,key)
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)

      IF ( key%pos /= -1 ) THEN
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        t(:,:,nlev) = fldwrk(1:nx,1:ny)

        ! CANARI in CY46 produces crap
        IF ( ANY ( t(:,:,nlev) < 100.0_jprb) .OR. &
             ANY ( t(:,:,nlev) > 400.0_jprb) ) THEN
             t(:,:,nlev) = err_ind
        ENDIF

        CALL print_grib_api_key('Found:',key)
      ELSE
        t(:,:,nlev) = err_ind
        WRITE(6,*)'Not found:',key%faname
      ENDIF

     ENDIF

     DO ipar=1,5
     
      IF ( ANY ( ABS (hydro(:,:,ipar) - err_ind) < 1.e-6_jprb)) THEN
       key%faname    = 'SNNN'//TRIM(chydro(ipar))
       WRITE(key%faname(2:4),'(I3.3)')nlev
       CALL fill_grib_info(gid,key)
       CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
       IF ( key%pos /= -1 ) THEN
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        hydro(:,:,ipar) = fldwrk(1:nx,1:ny)
        CALL print_grib_api_key('Found:',key)
       ELSE
        hydro(:,:,ipar) = err_ind
        WRITE(6,*)'Not found:',key%faname
       ENDIF
      ENDIF

     ENDDO
    ENDIF

    IF ( ALLOCATED ( hydro ) .AND. ivisibility /= 1 ) THEN
      IF (ALL(hydro(:,:,1:4)-err_ind>1.e-6) .AND. &
     &    ALL(ps(:,:)       -err_ind>1.e-6) .AND. &
     &    ALL(t(:,:,nlev)   -err_ind>1.e-6)) THEN
         ivisibility = 0
      ELSE
         WRITE(6,*)'Not enough information to calculate visibility'
      ENDIF
    ENDIF

    IF ( icb /= 1 .AND. in75 /= 1 ) THEN
     IF (ALL( ps(:,:)  -err_ind>1.e-6) .AND. &
      &  ALL(tcc(:,:,:)-err_ind>1.e-6) .AND. &
      &  ALL(  t(:,:,:)-err_ind>1.e-6) .AND. &
         .NOT. is_analysis ) THEN
        icb = 0
        in75 = 0
     ELSE
      WRITE(6,*)'Not enough information to calculate cloud base and clouds below 7500m'
     ENDIF
    ENDIF

    IF ( .NOT. is_analysis .OR. ( is_analysis .AND. nfile >= screen_lvl_file ) ) THEN
    !
    ! Screen level parameters
    !

    DO ipar=1,22

     readme = .TRUE.
     SELECT CASE(ipar)
      CASE(1)
       key%faname = 'CLSTEMPERATURE'
       fpoint => t2m(:,:,0)
      CASE(2)
       key%faname = 'CLSHUMI.RELATIVE'
       fpoint => rh2m(:,:,0)
      CASE(3)
       key%faname = 'CLSVENT.ZONAL'
       fpoint => u10m(:,:,0)
      CASE(4)
       key%faname = 'CLSVENT.MERIDIEN'
       fpoint => v10m(:,:,0)
      CASE(5:20)
       j=MOD((ipar-5),2)+1
       k=INT((ipar-5)/2)+1
       SELECT CASE(TRIM(patch_name(k)))
        CASE('T2M_P')
         fpoint => t2m(:,:,j)
        CASE('HU2M_P')
         fpoint => rh2m(:,:,j)
        CASE('ZON10M_P')
         fpoint => u10m(:,:,j)
        CASE('MER10M_P')
         fpoint => v10m(:,:,j)
        CASE('T2MMIN_P')
         fpoint => tmin(:,:,j)
         key%tri = 2
         readme = (.NOT. is_analysis )
        CASE('T2MMAX_P')
         fpoint => tmax(:,:,j)
         key%tri = 2
         readme = (.NOT. is_analysis )
        CASE('DSN_T_P')
         fpoint => dsn(:,:,j)
        CASE('PATCH')
         fpoint => patch(:,:,j)
         key%tri     = -1
         key%endstep = -1
         key%date    = -1
         key%time    = -1
       END SELECT
       key%tri     = -1
       key%endstep = -1
       key%date    = -1
       key%time    = -1
       key%faname = 'X000'//TRIM(patch_name(k))
       WRITE(key%faname(2:4),'(I3.3)')j
      CASE(21)
       key%faname = 'SFX.DSN_T_ISBA'
       fpoint => dsn(:,:,0)
      CASE(22)
       key%faname = 'SFX.WSN_T_ISBA'
       fpoint => wsn(:,:)

     END SELECT

     IF ( ALL ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb) .AND. readme ) THEN
      IF ( input_format == 'FA' ) THEN 
       CALL soft_check_key_name(key,glist(fid)%key,glist(fid)%nkey)
      ELSE
       CALL fill_grib_info(gid,key)
       CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      ENDIF

      IF ( key%pos == -1 ) THEN
         WRITE(6,*)'Not found:',TRIM(key%faname),' or similar'
         fpoint = err_ind
      ELSE
         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
         fpoint = fldwrk(1:nx,1:ny)
         found_patch = found_patch .OR. ( ipar > 4 )
      ENDIF
     ENDIF

     ! Fix to handle MAX/MIN values from surfex
     WHERE( ABS( fpoint-rmisval ) < 1.e-6_jprb ) &
     fpoint = err_ind
     WHERE( ABS( fpoint+rmisval ) < 1.e-6_jprb ) &
     fpoint = err_ind

     IF ( ipar < 3 .AND. ivisibility /= 1 ) THEN
      IF ( ALL( ABS(fpoint-err_ind)>1.e-6 ).AND. &
       & ivisibility == 0 ) THEN
         ivisibility = 0
      ELSE
         ivisibility = -1
      ENDIF
     ENDIF

    ENDDO
    ENDIF
!
    AROME_CHECK : IF ( larome ) THEN

!*              5.8.1 accumulated rainfall
!
     IF ( ANY ( ABS (accprt(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = 'SURFACCPLUIE'
      key%tri = 4
      CALL fill_grib_info(gid,key)
      SELECT CASE(TRIM(input_format))
       CASE('FA')
        CALL soft_check_key_name(key,glist(fid)%key,glist(fid)%nkey)
       CASE('GRIB','GRIB1')
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
       CASE('GRIB2')
        key%pdtn = 11
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        IF ( key%pos == -1 ) THEN
          key%pdtn = 8
          CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        ENDIF
      END SELECT 
      IF ( key%pos == -1 ) THEN
          WRITE(6,*)'Not found:',key%faname
          accprt = err_ind
      ELSE
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        CALL print_grib_api_key('Found:',key)
        accprt = fldwrk(1:nx,1:ny)
!
!*             5.8.2 accumulated snow
!
        key%faname = 'SURFACCNEIGE'
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey,.TRUE.)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        CALL print_grib_api_key('Found:',key)
        accprt = accprt + fldwrk(1:nx,1:ny)
   
!
!*             5.8.3 accumulated graupel
!
        key%faname = 'SURFACCGRAUPEL'
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey,.TRUE.)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        CALL print_grib_api_key('Found:',key)
        accprt = accprt + fldwrk(1:nx,1:ny)
   
      ENDIF
     ENDIF

    ELSE
!
!*             5.8.1 large scale precipitation
!
      IF ( ANY ( ABS (accprt(:,:) - err_ind) < 1.e-6_jprb)) THEN

        key%faname = 'SURFPREC.EAU.GEC'
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF ( key%pos == -1 ) THEN
          accprt = err_ind
        ELSE
          accprt = fldwrk(1:nx,1:ny)
!
!*             5.8.2  large scale snow
!
          key%faname = 'SURFPREC.NEI.GEC'
          CALL fill_grib_info(gid,key)
          CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
          CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
          IF ( key%pos == -1 ) THEN
            accprt = err_ind
          ELSE
            accprt = accprt + fldwrk(1:nx,1:ny)
! 
!*             5.9.1  convective precipitation
!
            key%faname = 'SURFPREC.EAU.CON'
            CALL fill_grib_info(gid,key)
            CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
            CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)

            IF ( key%pos == -1 ) THEN
              accprc = err_ind
            ELSE
              accprt = accprt + fldwrk(1:nx,1:ny)
!
!*             5.9.2 Convective snow
!
              key%faname = 'SURFPREC.NEI.CON'
              CALL fill_grib_info(gid,key)
              CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
              CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
              IF ( key%pos == -1 ) THEN
                accprc = err_ind
              ELSE
                accprt = accprt + fldwrk(1:nx,1:ny)
              ENDIF
            ENDIF
          ENDIF
        ENDIF
      ENDIF

    ENDIF AROME_CHECK
!
!
!*             5.x LSM
!
    IF ( .NOT. found_lsm ) THEN
     lsmkey = key
     lsmkey%faname = 'SURFIND.TERREMER'
     IF ( input_format == 'FA' ) THEN 
       CALL soft_check_key_name(lsmkey,glist(fid)%key,glist(fid)%nkey)
     ELSE
      lsmkey%tri     = -1
      lsmkey%pdtn    = -1
      lsmkey%endstep = -1
      CALL fill_grib_info(gid,lsmkey)
      CALL soft_check_key(lsmkey,glist(fid)%key,glist(fid)%nkey)
     ENDIF
     IF (lsmkey%pos /= -1 ) THEN
       CALL aread(fid,geo%nlon,geo%nlat,lsmkey,fldwrk)
       ALLOCATE(frland(nx,ny))
       CALL print_grib_api_key('Found:',lsmkey)
       frland = fldwrk(1:nx,1:ny)
       mask = ( frland >= land_limit )
       found_lsm = .TRUE.
     ELSE
       WRITE(6,*)'Not found:',lsmkey%faname
     ENDIF
    ENDIF

    IF ( ivisibility /= 1 ) THEN
      IF ( found_lsm .AND. &
     &     ivisibility == 0 ) THEN
           ivisibility = 0
      ELSE
           ivisibility = -1
      ENDIF
    ENDIF

    ! Some surface fields

    DO ipar=1,5

     readme = (.NOT. is_analysis )
     SELECT CASE(ipar)
      CASE(1)
       key%faname = 'SURFTEMPERATURE'
       key%tri = -1
       fpoint => ts
       readme = .TRUE.
      CASE(2)
       key%faname = 'SURFNEBUL.TOTALE'
       fpoint => ntotal
      CASE(3)
       key%faname='CLSMINI.TEMPERAT'
       fpoint => tmin(:,:,0)
       key%pdtn = -1
       key%tri  = -1
      CASE(4)
       key%faname='CLSMAXI.TEMPERAT'
       fpoint => tmax(:,:,0)
       key%pdtn = -1
       key%tri  = -1
      CASE(5)
       key%faname='SURFNEBUL.BASSE'
       fpoint => lc
       key%tri = 0
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb) .AND. readme ) THEN
      CALL fill_grib_info(gid,key)
      key%pdtn = -1
!      key%tri  = -1 
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      IF ( key%pos == -1 ) THEN
         WRITE(6,*)'Not found:',key%faname
         fpoint = err_ind
      ELSE
         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
         fpoint = fldwrk(1:nx,1:ny)
      ENDIF
     ENDIF

    ENDDO

    ! Some radiation fields

    if ( lprintrad ) then
    DO ipar=1,8

     readme = (.NOT. is_analysis )
     SELECT CASE(ipar)
      CASE(1)
       key%faname = 'SURFRAYT SOLA DE'
       fpoint => grad(:,:)
       key%tri = 4
      CASE(2)
       key%faname = 'SURFDIR NORM IRR'
       fpoint => dni(:,:)
       key%tri = 4
      CASE(3)
       key%faname = 'SURFRAYT THER DE'
       fpoint => lwavr(:,:)
       key%tri = 4
      CASE(4)
       key%faname = 'SURFRAYT DIR SUR'
       fpoint => swavr(:,:)
       key%tri = 4
      CASE(5)
       key%faname = 'SURFFLU.RAY.SOLA'
       fpoint => nswrs(:,:)
       key%tri = 4
      CASE(6)
       key%faname = 'SURFFLU.RAY.THER'
       fpoint => nlwrs(:,:)
       key%tri = 4
      CASE(7)
       key%faname = 'S065RAYT SOL CL'
       fpoint => csnsw(:,:)
       key%tri = 4
       key%levtype='heightAboveGround'
      CASE(8)
       key%faname = 'S065RAYT THER CL'
       fpoint => csnlw(:,:)
       key%tri = 4
       key%levtype='heightAboveGround'
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb) .AND. readme ) THEN
      CALL fill_grib_info(gid,key)
!      key%tri  = -1 
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      IF ( key%pos == -1 ) THEN
         WRITE(6,*)'Not found:',key%faname
         fpoint = err_ind
      ELSE
         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
         fpoint = fldwrk(1:nx,1:ny)
      ENDIF
     ENDIF

    ENDDO
    endif
!
!*             5.11  Max wind gust
!
      IF ( ANY ( ABS (gus6(:,:) - err_ind) < 1.e-6_jprb) .AND. .NOT. is_analysis ) THEN

        key%faname = 'CLSU.RAF.MOD.XFU'
        CALL fill_grib_info(gid,key)
        key%tri = -1
        key%pdtn = -1
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        IF ( key%pos == -1 ) THEN
           gus6 = err_ind
        ELSE
          CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
          key%faname = 'CLSV.RAF.MOD.XFU'
          CALL fill_grib_info(gid,key)
          key%tri = -1
          key%pdtn = -1
          CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
          IF ( key%pos == -1 ) THEN
             gus6 = err_ind
          ELSE
             CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk1)
             gus6(:,:) = sqrt(fldwrk(1:nx,1:ny)**2+fldwrk1(1:nx,1:ny)**2)
          ENDIF
        ENDIF

      ENDIF


!
! Close the file
!
      CALL aclose(fid,input_format,'READ',ierr)
          
!
!-----------------------------------------------------------------------
!
!*   Calculate visibility if possible
!
!
      IF ( ivisibility == 0 .AND. &
     &     ANY ( ABS (vis(:,:) - err_ind) < 1.e-6_jprb)) THEN

        WRITE(6,*)'Calculate visibility'

        pf = afull(nlev) + bfull(nlev)*ps
        IF ( ALL ( ABS (hydro(:,:,5) - err_ind) < 1.e-6_jprb)) THEN
         WRITE(6,*)'GRAUPEL missing, set to zero for visibility'
         hydro(:,:,5) = 0.0_JPRB
        ENDIF

        CALL visibility(subgeo, &
     &       hydro(:,:,1), &
     &       hydro(:,:,2), &
     &       hydro(:,:,3), &
     &       hydro(:,:,4), &
     &       hydro(:,:,5), &
     &       t(:,:,nlev),t2m(:,:,0),&
     &       rh2m(:,:,0),frland,pf,vis)

        DEALLOCATE(hydro,frland)
        ivisibility = 1

      ENDIF


     rotate_winds_patch=rotate_winds
     ALLOCATE(winds(nx,ny,2))
     DO i=1,mp
   
      IF ( ANY ( ABS (u10m(:,:,i) - err_ind) > 1.e-6_jprb) .AND. &
           ANY ( ABS (v10m(:,:,i) - err_ind) > 1.e-6_jprb) .AND. &
           rotate_winds ) THEN

       !
       ! rotate surfex winds to model coordinates
       !
       CALL init_grib_api_key(2,windkey)
       WRITE(cpatch,'(I3.3)')i
       windkey(1)%faname = 'X'//cpatch//'U10M_P'
       windkey(2)%faname = 'X'//cpatch//'V10M_P'
       winds(:,:,1) = u10m(:,:,i)
       winds(:,:,2) = v10m(:,:,i)
       CALL rotate_surfex_winds(2,0,2,geo, &
            windkey,winds)
       rotate_winds_patch=.FALSE.
      ENDIF       

     ENDDO
     DEALLOCATE(winds)
     rotate_winds=rotate_winds_patch

!
!*   Calculate cloud base if possible
!
     IF ( icb == 0 .AND. in75 == 0 .AND. .NOT. ALLOCATED(zz) ) THEN

        ALLOCATE(pfull(subgeo%nlon,subgeo%nlat,subgeo%nlev))
        DO i=1,subgeo%nlev
         pfull(:,:,i) = afull(i) + bfull(i) * ps(:,:)
        ENDDO

        ALLOCATE(zz(subgeo%nlon,subgeo%nlat,subgeo%nlev))

        i = subgeo%nlev

        CALL thicky(subgeo%nlon,subgeo%nlat, &
         ps,t(:,:,i),   &
         pfull(:,:,i),t(:,:,i), &
         zz(:,:,i))

        DO i = subgeo%nlev-1,1,-1

         CALL thicky(subgeo%nlon,subgeo%nlat, &
            pfull(:,:,i+1),t(:,:,i+1),    &
            pfull(:,:,i),t(:,:,i),zz(:,:,i))

         zz(:,:,i) = zz(:,:,i) + zz(:,:,i+1) 
          
        ENDDO

        lprep_helpers = .FALSE.

     ENDIF

     IF ( icb == 0 .AND. &
     &     ANY ( ABS ( cb(:,:) - err_ind) < 1.e-6_jprb)) THEN

        WRITE(6,*)'Calculate cloud base'
        CALL cloud_base_top(subgeo,tcc,'cb',3,cb)
        icb = 1

      ENDIF
      IF ( in75 == 0 .AND. &
     &     ANY ( ABS ( n75(:,:) - err_ind) < 1.e-6_jprb)) THEN

        WRITE(6,*)'Calculate clouds below 7500m'
        CALL cloud_base_top(subgeo,tcc,'tcc',75,n75)
        in75 = 1

     ENDIF

!
!-----------------------------------------------------------------------
!
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)
      IF ( icb == 0 .AND. in75 == 0 .AND. ALLOCATED(zz) ) THEN
         DEALLOCATE(zz,pfull)
      ENDIF

      rkey   => NULL()
      fpoint => NULL()
      ppoint => NULL()
      geo    => NULL()
      CALL grib_release(gid)
      CALL clear_helpers

      key = orgkey

 RETURN
 END SUBROUTINE GETFA
