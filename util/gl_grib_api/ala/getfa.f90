 SUBROUTINE GETFA(nlev,nx,ny,mp, &
                       fis,PS,T,Q,u,v,ts, &
     &                 t2m,rh2m,u10m,v10m,gus6,accprt, &
     &                 vis,tmin,tmax,mslp, &
     &                 ntotal,mask,land_limit, &
     &                 lc,cb,n75, &
     &                 fip,tp,qp,rhp,up,vp, &
     &                 pres_t,nlev_t, &
     &                 key, &
     &                 afull,bfull, &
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
      USE namelist_control, ONLY: input_format,rmisval
      USE fa_and_grib,      ONLY : fill_grib_info
      USE grib_api
      USE konstants, ONLY : zz,pfull,lprep_helpers,clear_helpers

      IMPLICIT NONE
!
!-------------------------------------------------------------------
      CHARACTER(LEN=16), PARAMETER :: &
      patch_name(6) = (/'X001T2M_P   ', &
                      & 'X001HU2M_P  ', &
                      & 'X001ZON10M_P', &
                      & 'X001MER10M_P', &
                      & 'X001T2MMIN_P', &
                      & 'X001T2MMAX_P'/)
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim) NLEV,NX,NY,mp,nfile,nlev_t,i,j,k
      LOGICAL LAROME,found_any_plev,found_any_mlev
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
     &    mslp(nx,ny), &
     &     lc(nx,ny), &
     &     tcc(nx,ny,NLEV), &
     &       T(nx,ny,NLEV),     Q(nx,ny,NLEV), &
     &       u(nx,ny,NLEV),     v(nx,ny,NLEV), &
     &     t2m(nx,ny,0:mp),        rh2m(nx,ny,0:mp), &
     &    u10m(nx,ny,0:mp),        v10m(nx,ny,0:mp), &
     &    tmin(nx,ny,0:mp),        tmax(nx,ny,0:mp), &
     & fip(nx,ny,nlev_t), &
     & tp(nx,ny,nlev_t), &
     & qp(nx,ny,nlev_t), &
     & rhp(nx,ny,nlev_t), &
     & up(nx,ny,nlev_t), &
     & vp(nx,ny,nlev_t)

     REAL(KIND=jprb), SAVE, ALLOCATABLE :: hydro(:,:,:), frland(:,:)

     REAL(KIND=jprb), SAVE, ALLOCATABLE, TARGET :: patches(:,:,:,:)

     REAL(KIND=jprb)   , INTENT(IN) :: pres_t(nlev_t)

     REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)
     REAL(KIND=jprb), ALLOCATABLE :: fldwrk1(:,:)
     REAL(KIND=jprb), POINTER :: fpoint(:,:) => NULL()
     REAL(KIND=jprb), POINTER :: ppoint(:,:) => NULL()

      REAL(KIND=jprb)    afull(NLEV),bfull(NLEV), &
     &        land_limit, &
     &        err_ind
      INTEGER(KIND=jpim) fid,gid,ipar,i1,i2

      LOGICAL :: mask(nx,ny),found_lsm

      INTEGER, SAVE :: ivisibility,icb,in75
      LOGICAL, SAVE :: rotate_winds

      TYPE(grib_api_key ) :: key,windkey(2),orgkey
      TYPE(geometry), POINTER :: geo => NULL()
      TYPE(geometry) :: cbgeo

      CHARACTER(LEN=12) :: &
      chydro(5) = (/'LIQUID_WATER','SOLID_WATER ','RAIN        ','SNOW        ','GRAUPEL     '/)
      CHARACTER(LEN=6) :: plev = ''
      CHARACTER(LEN=3) :: cpatch

!
!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) ILEV,IERR
!
!-------------------------------------------------------------------

      IF ( nfile == 1 ) THEN
        ALLOCATE(patches(nx,ny,6,mp))
        patches = err_ind
        rotate_winds=.TRUE.
      ENDIF
!

      tcc = err_ind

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
      IF ( input_format == 'FA' ) THEN 
        CALL soft_check_key_name(key,glist(fid)%key,glist(fid)%nkey)
      ELSE
        CALL fill_grib_info(gid,key)
        CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      ENDIF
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
     &    ALL(ps(:,:)       -err_ind>1.e-6) .AND. &
     &    ALL(t(:,:,nlev)   -err_ind>1.e-6)) &
     &    ivisibility = 0
    ENDIF
    IF (ALL( ps(:,:)  -err_ind>1.e-6) .AND. &
     &  ALL(tcc(:,:,:)-err_ind>1.e-6) .AND. &
     &  ALL(  t(:,:,:)-err_ind>1.e-6) .AND. &
        key%endstep /= 0 ) THEN
        icb = 0
        in75 = 0
    ENDIF

    !
    ! Screen level parameters
    !

    DO ipar=1,16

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
      CASE(5:16)
       j=MOD((ipar-5),2)+1
       k=INT((ipar-5)/2)+1
       key%faname = patch_name(k)
       WRITE(key%faname(2:4),'(I3.3)')j
       fpoint => patches(:,:,k,j)
       IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb)) THEN
        IF ( input_format == 'FA' ) THEN 
         CALL soft_check_key_name(key,glist(fid)%key,glist(fid)%nkey)
        ELSE
         CALL fill_grib_info(gid,key)
         CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
        ENDIF
        IF ( key%pos == -1 .AND. j == 1) THEN
         i1=INDEX(key%faname,'X001')
         i2=INDEX(key%faname,'_P')
         key%faname ='SFX.'//key%faname(i1+4:i2-1)//'_ISBA'
         WRITE(6,*)'Switch name to ',TRIM(key%faname)
        ENDIF
       ENDIF
     END SELECT

     IF ( ANY ( ABS (fpoint(:,:) - err_ind) < 1.e-6_jprb)) THEN

      IF ( input_format == 'FA' ) THEN 
       CALL soft_check_key_name(key,glist(fid)%key,glist(fid)%nkey)
      ELSE
       CALL fill_grib_info(gid,key)
       CALL soft_check_key(key,glist(fid)%key,glist(fid)%nkey)
      ENDIF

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

    DO ipar=1,5

     SELECT CASE(ipar)
      CASE(1)
       key%faname = 'SURFTEMPERATURE'
       fpoint => ts
      CASE(2)
       key%faname = 'SURFNEBUL.TOTALE'
       fpoint => ntotal
      CASE(3)
       key%faname='CLSMINI.TEMPERAT'
       fpoint => tmin(:,:,0)
       key%tri = 2
       key%tri = 2
      CASE(4)
       key%faname='CLSMAXI.TEMPERAT'
       fpoint => tmax(:,:,0)
       key%tri = 2
       key%tri = 2
      CASE(5)
       key%faname='SURFNEBUL.BASSE'
       fpoint => lc
       key%tri = 0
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
     &       t(:,:,nlev),t2m(:,:,0),&
     &       rh2m(:,:,0),frland,pf,vis)

        DEALLOCATE(hydro,frland)
        ivisibility = 1

      ENDIF


     DO i=1,mp
   
      IF ( ANY ( ABS (patches(:,:,3,i) - err_ind) > 1.e-6_jprb) .AND. &
         & ANY ( ABS (patches(:,:,4,i) - err_ind) > 1.e-6_jprb) .AND. &
           rotate_winds ) THEN

       !
       ! rotate surfex winds to model coordinates
       !
       CALL init_grib_api_key(2,windkey)
       WRITE(cpatch,'(I3.3)')i
       windkey(1)%faname = 'X'//cpatch//'U10M_P'
       windkey(2)%faname = 'X'//cpatch//'V10M_P'
       CALL rotate_surfex_winds(2,0,geo,windkey,patches(:,:,3:4,i))
       rotate_winds=.FALSE.

      ENDIF       

     ENDDO

!
!*   Calculate cloud base if possible
!
     IF ( icb == 0 .AND. in75 == 0 .AND. .NOT. ALLOCATED(zz) ) THEN

        cbgeo = geo
        cbgeo%nlon = nx
        cbgeo%nlat = ny
        ALLOCATE(pfull(cbgeo%nlon,cbgeo%nlat,cbgeo%nlev))
        DO i=1,cbgeo%nlev
         pfull(:,:,i) = afull(i) + bfull(i) * ps(:,:)
        ENDDO

        ALLOCATE(zz(cbgeo%nlon,cbgeo%nlat,cbgeo%nlev))

        i = cbgeo%nlev

        CALL thicky(cbgeo%nlon,cbgeo%nlat, &
         ps,t(:,:,i),   &
         pfull(:,:,i),t(:,:,i), &
         zz(:,:,i))

        DO i = cbgeo%nlev-1,1,-1

         CALL thicky(cbgeo%nlon,cbgeo%nlat, &
            pfull(:,:,i+1),t(:,:,i+1),    &
            pfull(:,:,i),t(:,:,i),zz(:,:,i))

         zz(:,:,i) = zz(:,:,i) + zz(:,:,i+1) 
          
        ENDDO

        lprep_helpers = .FALSE.

     ENDIF

     IF ( icb == 0 .AND. &
     &     ANY ( ABS ( cb(:,:) - err_ind) < 1.e-6_jprb)) THEN

        cbgeo = geo
        cbgeo%nlon = nx
        cbgeo%nlat = ny
        CALL cloud_base_top(cbgeo,tcc,'cb',3,cb)
        icb = 1

        WRITE(6,*)'Cloud base calculated', MINVAL(cb),MAXVAL(cb)


      ENDIF
      IF ( in75 == 0 .AND. &
     &     ANY ( ABS ( n75(:,:) - err_ind) < 1.e-6_jprb)) THEN

        cbgeo = geo
        cbgeo%nlon = nx
        cbgeo%nlat = ny
        CALL cloud_base_top(cbgeo,tcc,'tcc',0,n75)

        WRITE(6,*)'Automatic station cloud amount calculated', MINVAL(n75),MAXVAL(n75)

     ENDIF

!
!   Mix T2M and T2M patch 1 if available
!

     DO i=1,mp
      DO ipar=1,6
        SELECT CASE(ipar)
         CASE(1)
          fpoint => t2m(:,:,0)
          ppoint => t2m(:,:,i)
         CASE(2)
          fpoint => rh2m(:,:,0)
          ppoint => rh2m(:,:,i)
         CASE(3)
          fpoint => u10m(:,:,0)
          ppoint => u10m(:,:,i)
         CASE(4)
          fpoint => v10m(:,:,0)
          ppoint => v10m(:,:,i)
         CASE(5)
          fpoint => tmin(:,:,0)
          ppoint => tmin(:,:,i)
         CASE(6)
          fpoint => tmax(:,:,0)
          ppoint => tmax(:,:,i)
        END SELECT
        IF ( ANY ( ABS (patches(:,:,ipar,i) - err_ind) > 1.e-6_jprb) ) THEN
          ppoint = patches(:,:,ipar,i)
        ELSE
          CYCLE
        ENDIF
        IF ( ANY ( ABS ( fpoint(:,:)        - err_ind) > 1.e-6_jprb) ) THEN
         WHERE( ABS( patches(:,:,ipar,i)-rmisval ) > 1.e-6_jprb )
          ppoint = patches(:,:,ipar,i)
         ELSEWHERE
          ppoint = fpoint
         ENDWHERE
        ENDIF
      ENDDO
     ENDDO


!
!-----------------------------------------------------------------------
!
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)
      IF ( icb == 0 .AND. in75 == 0 .AND. ALLOCATED(zz) ) THEN
         DEALLOCATE(zz,pfull)
      ENDIF

      fpoint => NULL()
      ppoint => NULL()
      geo    => NULL()
      CALL grib_release(gid)
      CALL clear_helpers

      key = orgkey

 RETURN
 END
