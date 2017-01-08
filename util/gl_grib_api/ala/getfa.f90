 SUBROUTINE GETFA(NLEV,NX,NY,fis,PS,T,Q,u,v,ts, &
     &                 t2m,rh2m,u10m,v10m,gus6,accprt, &
     &                 vis,tmin,tmax,mslp, &
     &                 ntotal,mask,land_limit, &
     &                 fip,tp,qp,rhp,up,vp, &
     &                 pres_t,nlev_t, &
     &                 key, &
     &                 afull,bfull,ahalf,bhalf, &
     &                 err_ind,found_lsm, &
     &                 fid,larome, &
     &                 found_any_plev,found_any_mlev,nfile)


!
!     Read HARMONIE data for verification. Input format can be either 
!     GRIB or FA controlled by the namelist variable input_format.
!     To make sure this works the GRIB parameters has to be used
!

      USE glkind, ONLY: jpim,jprb
      USE typez, ONLY : grib_api_key, geometry, trans
      USE grib_api_list
      USE spectral
      USE namelist_control, ONLY: input_format
      USE fa_and_grib,      ONLY : fill_grib_info
      USE grib_api

      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim) NLEV,NX,NY,nfile,nlev_t
      LOGICAL LAROME,found_any_plev,found_any_mlev
      REAL(KIND=jprb) :: &
     &  accprt(nx,ny),     accprc(nx,ny), &
     &    gus6(nx,ny), &
     &     vis(nx,ny), &
     &  pf(nx,ny)
     REAL(KIND=jprb), TARGET :: &
     &      ts(nx,ny), ntotal(nx,ny),&
     &   tmin(nx,ny),     tmax(nx,ny), &
     &     fis(nx,ny),         PS(NX,NY), &
     &    mslp(nx,ny), &
     &       T(NX,NY,NLEV),     Q(NX,NY,NLEV), &
     &       u(NX,NY,NLEV),     v(NX,NY,NLEV), &
     &     t2m(nx,ny),        rh2m(nx,ny), &
     &    u10m(nx,ny),       v10m(nx,ny), &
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
     REAL(KIND=jprb), POINTER :: fpoint(:,:) => NULL()

      REAL(KIND=jprb)    afull(NLEV),bfull(NLEV), &
     &        ahalf(nlev+1),bhalf(nlev+1),land_limit, &
     &        err_ind
      INTEGER(KIND=jpim) fid,gid,ipar

      LOGICAL :: mask(nx,ny),found_lsm

      INTEGER, SAVE :: ivisibility

      TYPE(grib_api_key ) :: key,orgkey
      TYPE(geometry), POINTER :: geo => NULL()

      CHARACTER(LEN=12) :: &
      chydro(5) = (/'LIQUID_WATER','SOLID_WATER ','RAIN        ','SNOW        ','GRAUPEL     '/)
      CHARACTER(LEN=6) :: plev = ''

!
!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) ILEV,IERR
!
!-------------------------------------------------------------------
!
      key%tri = 0
      orgkey = key
      geo => glist(fid)%geo

      ! Clone a GRIB1 message from a suitable example
      CALL grib_new_from_samples(gid,'GRIB1')
      CALL grib_set(gid,'centre',geo%center)


!     Prepare the spectral reading
      IF ( input_format == 'FA' .AND.do_spectral .AND. &
    &      geo%nlon_e > 0 .AND. geo%nlat_e > 0 ) &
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
       key%faname = 'SPECSURFGEOPOTEN'
       fpoint => fis
      CASE(2)
        key%faname = 'SURFPRESSION'
       fpoint => ps
      CASE(3)
       key%faname = 'MSLPRESSURE'
       fpoint => mslp
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb)) THEN
      CALL fill_grib_info(gid,key)
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      IF ( key%pos == -1 ) THEN
         CALL print_grib_api_key('Not found:',key)
         fpoint = err_ind
      ELSE
         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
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

        key%level = pres_t(ilev)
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
        DO ipar=1,4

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
         END SELECT

         CALL fill_grib_info(gid,key)
         CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)

         IF ( key%pos == -1 ) THEN
          WRITE(6,*)'No model level data found in getfa'
          found_any_mlev = .FALSE.
          EXIT LEV_LOOP
         ENDIF

         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
         fpoint = fldwrk(1:nx,1:ny)
         found_any_mlev = .TRUE.

       ENDDO
      ENDDO LEV_LOOP
     ENDIF
    ENDIF

    !
    ! Read lowest model level data for visibility calculations
    !

    IF ( nfile == 1 ) THEN
      ivisibility = -1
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
        CALL print_grib_api_key('Found:',key)
      ELSE
        t(:,:,nlev) = err_ind
        CALL print_grib_api_key('Not found:',key)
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
        CALL print_grib_api_key('Not found:',key)
       ENDIF
      ENDIF

     ENDDO
    ENDIF

    IF ( ALLOCATED ( hydro ) ) THEN
      IF (ALL(hydro(:,:,1:4)-err_ind>1.e-6) .AND. &
     &    ALL(ps(:,:)       -err_ind>1.e-6)      .AND. &
     &    ALL(t(:,:,nlev)   -err_ind>1.e-6)) &
     &    ivisibility = 0
    ENDIF

    !
    ! Screen level parameters
    !

    DO ipar=1,4

     SELECT CASE(ipar)
      CASE(1)
       key%faname = 'CLSTEMPERATURE'
       fpoint => t2m
      CASE(2)
       key%faname = 'CLSHUMI.RELATIVE'
       fpoint => rh2m
      CASE(3)
       key%faname = 'CLSVENT.ZONAL'
       fpoint => u10m
      CASE(4)
       key%faname = 'CLSVENT.MERIDIEN'
       fpoint => v10m
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb)) THEN
      CALL fill_grib_info(gid,key)
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)

      IF ( key%pos == -1 ) THEN
         CALL print_grib_api_key('Not found:',key)
         fpoint = err_ind
      ELSE
         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
         fpoint = fldwrk(1:nx,1:ny)
      ENDIF
     ENDIF

     IF ( ipar < 3 ) THEN
      IF ( ALL( ABS(fpoint-err_ind)>1.e-6 ).AND. &
       & ivisibility == 0 ) THEN
         ivisibility = 0
      ELSE
         ivisibility = -1
      ENDIF
     ENDIF

    ENDDO
!
    AROME_CHECK : IF ( LAROME ) THEN

!*              5.8.1 accumulated rainfall
!
     IF ( ANY ( ABS (accprt(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = 'SURFACCPLUIE'
      key%tri = 4
      CALL fill_grib_info(gid,key)
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF ( key%pos == -1 ) THEN
        IF ( input_format == 'GRIB' ) THEN
           key%shortname = 'tp'
           CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
           CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        ENDIF
        IF ( key%pos == -1 ) THEN
          CALL print_grib_api_key('Not found:',key)
          accprt = err_ind
        ELSE
          CALL print_grib_api_key('Found:',key)
          accprt = fldwrk(1:nx,1:ny)
        ENDIF
      ELSE
        accprt = fldwrk(1:nx,1:ny)
!
!*             5.8.2 accumulated snow
!
        key%faname = 'SURFACCNEIGE'
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        accprt = accprt + fldwrk(1:nx,1:ny)
   
!
!*             5.8.3 accumulated graupel
!
        key%faname = 'SURFACCGRAUPEL'
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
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
     key%faname = 'SURFIND.TERREMER'
     key%tri = 0
     CALL fill_grib_info(gid,key)
     CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
     IF (key%pos /= -1 ) THEN
       CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
       ALLOCATE(frland(nx,ny))
       CALL print_grib_api_key('Found:',key)
       frland = fldwrk(1:nx,1:ny)
       mask = ( frland >= land_limit )
       found_lsm = .TRUE.
     ELSE
       CALL print_grib_api_key('Not found:',key)
     ENDIF
    ENDIF

    IF ( found_lsm .AND. &
     &     ivisibility == 0 ) THEN
           ivisibility = 0
    ELSE
           ivisibility = -1
    ENDIF

    ! Some surface fields

    DO ipar=1,4

     SELECT CASE(ipar)
      CASE(1)
       key%faname = 'SURFTEMPERATURE'
       fpoint => ts
      CASE(2)
       key%faname = 'SURFNEBUL.TOTALE'
       fpoint => ntotal
      CASE(3)
       key%faname='CLSMINI.TEMPERAT'
       fpoint => tmin
       key%tri = 2
      CASE(4)
       key%faname='CLSMAXI.TEMPERAT'
       fpoint => tmax
       key%tri = 2
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb)) THEN
      CALL fill_grib_info(gid,key)
      CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)

      IF ( key%pos == -1 ) THEN
         fpoint = err_ind
      ELSE
         CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
         CALL print_grib_api_key('Found:',key)
         fpoint = fldwrk(1:nx,1:ny)
      ENDIF
     ENDIF

    ENDDO

!
!*             5.11  Max wind gust
!
      IF ( ANY ( ABS (gus6(:,:) - err_ind) < 1.e-6_jprb)) THEN

        key%faname = 'CLSU.RAF.MOD.XFU'
        key%tri = 2
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        IF ( key%pos == -1 ) THEN
           gus6 = err_ind
        ELSE
          CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
          key%faname = 'CLSV.RAF.MOD.XFU'
          CALL fill_grib_info(gid,key)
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

        pf = afull(nlev) + bfull(nlev)*ps
        IF ( ALL ( ABS (hydro(:,:,5) - err_ind) < 1.e-6_jprb)) THEN
         WRITE(6,*)'GRAUPEL missing, set to zero for visibility'
         hydro(:,:,5) = 0.0_JPRB
        ENDIF

        CALL visibility(geo%gridtype,nx,ny,geo%west, &
     &       geo%south,geo%projlon,geo%projlat, &
     &       geo%projlat2,geo%polon,geo%polat, &
     &       geo%dlon,geo%dlat, &
     &       hydro(:,:,1), &
     &       hydro(:,:,2), &
     &       hydro(:,:,3), &
     &       hydro(:,:,4), &
     &       hydro(:,:,5), &
     &       t(:,:,nlev),t2m,rh2m,frland,pf,vis)

        DEALLOCATE(hydro,frland)
        ivisibility = 1

      ENDIF

!
!-----------------------------------------------------------------------
!
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)

      fpoint => NULL()
      geo    => NULL()
      CALL grib_release(gid)

      key = orgkey

 RETURN
 END
