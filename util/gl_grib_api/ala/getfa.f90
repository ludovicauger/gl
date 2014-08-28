 SUBROUTINE GETFA(NLEV,NX,NY,fis,PS,T,Q,u,v,ts, &
     &                 t2m,rh2m,u10m,v10m,gus6,accprt, &
     &                 vis,tmin,tmax, &
     &                 ntotal,frland,mask,land_limit, &
     &                 key, &
     &                 afull,bfull,ahalf,bhalf, &
     &                 err_ind,found_lsm, &
     &                 fid,larome)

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
      INTEGER(KIND=jpim), PARAMETER :: ntyp = 5

      INTEGER(KIND=jpim) NLEV,NX,NY
      LOGICAL LAROME
      REAL(KIND=jprb) fis(NX,NY),         PS(NX,NY), &
     &       T(NX,NY,NLEV),     Q(NX,NY,NLEV), &
     &       u(NX,NY,NLEV),     v(NX,NY,NLEV), &
     &      ts(nx,ny), &
     &     t2m(nx,ny),        rh2m(nx,ny), &
     &    u10m(nx,ny),       v10m(nx,ny), &
     &  accprt(nx,ny),     accprc(nx,ny), &
     &   tmin(nx,ny),     tmax(nx,ny), &
     &  ntotal(nx,ny),     gus6(nx,ny), &
     &  frland(nx,ny),     vis(nx,ny), &
     &  hydro(nx,ny,5), pf(nx,ny)

      REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)
      REAL(KIND=jprb), ALLOCATABLE :: fldwrk1(:,:)

      REAL(KIND=jprb)    afull(NLEV),bfull(NLEV), &
     &        ahalf(nlev+1),bhalf(nlev+1),land_limit, &
     &        err_ind
      INTEGER(KIND=jpim) fid,gid

      LOGICAL :: mask(nx,ny),found_lsm,lvisibility

      TYPE(grib_api_key ) :: key
      TYPE(geometry), POINTER :: geo => NULL()

      CHARACTER(LEN=12) :: &
      chydro(5) = (/'LIQUID_WATER','SOLID_WATER ','RAIN        ','SNOW        ','GRAUPEL     '/)

!
!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) ILEV,IERR
!
!-------------------------------------------------------------------
!

      lvisibility = .FALSE.
      geo => glist(fid)%geo

      ! Clone a GRIB1 message from a suitable example
      CALL grib_new_from_samples(gid,'GRIB1')
      CALL grib_set(gid,'centre',geo%center)


!     Prepare the spectral reading
      IF ( input_format == 'FA' .AND. do_spectral) &
    &     CALL setup_spectral(geo)

!
!-----------------------------------------------------------------------
!
!*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
      ALLOCATE(fldwrk(geo%nlon,geo%nlat))
      ALLOCATE(fldwrk1(geo%nlon,geo%nlat))
!
!     Remember that nx = nlon - nlon_e
!     Remember that ny = nlat - nlat_e
!
!*             5.1  READ fis
!
      IF ( ANY ( ABS (fis(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%faname    = 'SPECSURFGEOPOTEN'
        CALL fill_grib_info(gid,key)

        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF ( key%pos == -1 ) THEN
           CALL print_grib_api_key('Not found:',key)
          fis = err_ind
        ELSE
          fis = fldwrk(1:nx,1:ny)
          CALL print_grib_api_key('Found:',key)
        ENDIF
      ENDIF
!
!
!*             5.2  READ PS
!
      IF ( any ( abs (ps(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%faname    = 'SURFPRESSION'
        CALL fill_grib_info(fid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF ( key%pos == -1 ) THEN
           CALL print_grib_api_key('Not found:',key)
          ps = err_ind
        ELSE
          ps = fldwrk(1:nx,1:ny)
          CALL print_grib_api_key('Found:',key)
          IF (MAXVAL(ps) < 100._jprb ) ps = EXP(ps)
        ENDIF
      ENDIF
!
!
!*              5.3  READ MODEL LEVEL FIELDS
!
    IF ( ANY ( ABS (t(:,:,1) - err_ind) < 1.e-6_jprb)) THEN

      key%levtype = 'hybrid'

      DO ilev=1,nlev

        key%level = ilev
        !
        ! TEMPERATURE
        !

        key%faname    = 'SNNNTEMPERATURE'
       
        WRITE(key%faname(2:4),'(I3.3)')ilev
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF ( key%pos == -1 ) THEN
         WRITE(6,*)'No model level data found in getfa'
         CALL abort
        ENDIF

        t(:,:,ILEV) = fldwrk(1:nx,1:ny)
        CALL print_grib_api_key('Found:',key)

        !
        ! HUMIDITY
        !

        key%faname    = 'SNNNHUMI.SPECIFI'
        WRITE(key%faname(2:4),'(I3.3)')ilev
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        q(:,:,ILEV) = fldwrk(1:nx,1:ny)
        CALL print_grib_api_key('Found:',key)
        !
        ! U COMPONENT
        !

        key%faname    = 'SNNNWIND.U.PHYS'
        WRITE(key%faname(2:4),'(I3.3)')ilev
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        U(:,:,ILEV) = fldwrk(1:nx,1:ny)
        CALL print_grib_api_key('Found:',key)
        !
        ! V COMPONENT
        !

        key%faname    = 'SNNNWIND.V.PHYS'
        WRITE(key%faname(2:4),'(I3.3)')ilev
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        V(:,:,ILEV) = fldwrk(1:nx,1:ny)
        CALL print_grib_api_key('Found:',key)

      ENDDO
    ENDIF


    !
    !
    ! 5.3.5  LOWEST MODEL LEVEL HYDROMETEORS for visibility
    !

    DO ilev=1,5

      key%faname    = 'SNNN'//TRIM(chydro(ilev))
      WRITE(key%faname(2:4),'(I3.3)')nlev
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)

      IF ( key%pos /= -1 ) THEN
        hydro(:,:,ilev) = fldwrk(1:nx,1:ny)
        CALL print_grib_api_key('Found:',key)
      ELSE
        hydro(:,:,ilev) = err_ind
        CALL print_grib_api_key('Not found:',key)
      ENDIF

    ENDDO

    lvisibility = ( ALL(hydro(:,:,:)-err_ind>1.e-6))

    WRITE(6,*)'LVISIBILITY',lvisibility

    !
    !*             5.4  2 metre temperature
    !

    IF ( any ( abs (t2m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname  = 'CLSTEMPERATURE'
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF ( key%pos == -1 ) THEN
         CALL print_grib_api_key('Not found:',key)
         t2m = err_ind
      ELSE
         CALL print_grib_api_key('Found:',key)
         t2m = fldwrk(1:nx,1:ny)
      ENDIF
    ENDIF

    lvisibility = ( ALL( abs(t2m-err_ind)>1.e-6 ) &
                    .AND. lvisibility )

    WRITE(6,*)'LVISIBILITY',lvisibility

!
!*             5.5  2 metre relative humidity
!
    IF ( any ( abs (rh2m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = 'CLSHUMI.RELATIVE'
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF ( key%pos == -1 ) THEN
        CALL print_grib_api_key('Not found:',key)
        rh2m = err_ind
      ELSE
        CALL print_grib_api_key('Found:',key)
        rh2m = fldwrk(1:nx,1:ny)
      ENDIF
    ENDIF

!
!*             5.6  10 metre u wind component
!
    IF ( any ( abs (u10m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = 'CLSVENT.ZONAL'
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF ( key%pos == -1 ) THEN
        CALL print_grib_api_key('Not found:',key)
        U10M = err_ind
      ELSE
        CALL print_grib_api_key('Found:',key)
        U10M = fldwrk(1:nx,1:ny)
      ENDIF
    ENDIF
!
!*             5.7  10 metre v wind component
!
    IF ( any ( abs (v10m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname    = 'CLSVENT.MERIDIEN'
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF ( key%pos == -1 ) THEN
        CALL print_grib_api_key('Not found:',key)
        v10m = err_ind
      ELSE
        CALL print_grib_api_key('Found:',key)
        v10m = fldwrk(1:nx,1:ny)
      ENDIF
    ENDIF
!
    AROME_CHECK : IF ( LAROME ) THEN

!*              5.8.1 accumulated rainfall
!
      key%faname = 'SURFACCPLUIE'
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF ( key%pos == -1 ) THEN
        accprt = err_ind
        WRITE(6,*)'no value from 061'
      ELSE
        accprt = fldwrk(1:nx,1:ny)
!
!*             5.8.2 accumulated snow
!
        key%faname = 'SURFACCNEIGE'
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        accprt = accprt + fldwrk(1:nx,1:ny)
   
!
!*             5.8.3 accumulated graupel
!
        key%faname = 'SURFACCGRAUPEL'
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        accprt = accprt + fldwrk(1:nx,1:ny)
   
      ENDIF

    ELSE
!
!*             5.8.1 large scale precipitation
!
      IF ( any ( abs (accprt(:,:) - err_ind) < 1.e-6_jprb)) THEN

        key%faname = 'SURFPREC.EAU.GEC'
        CALL fill_grib_info(gid,key)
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
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF (key%pos /= -1 ) THEN
          frland = fldwrk(1:nx,1:ny)
          mask = ( frland >= land_limit )
          found_lsm = .TRUE.
        ENDIF
      ENDIF

!
!
!*             5.10  surface temperature
!
      IF ( any ( abs (ts(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = 'SURFTEMPERATURE'
      CALL fill_grib_info(gid,key)
      CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
      IF (key%pos == -1 ) THEN
         ts = err_ind
      ELSE
         ts = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF

!
!*              5.11  Cloud cover
!

      IF ( any ( abs (ntotal(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%faname = 'SURFNEBUL.TOTALE'
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF (key%pos == -1 ) THEN
          NTOTAL = err_ind
        ELSE
          NTOTAL = fldwrk(1:nx,1:ny)
        ENDIF
      ENDIF
!
!*             5.11  Max wind gust
!
      IF ( any ( abs (gus6(:,:) - err_ind) < 1.e-6_jprb)) THEN

        key%faname = 'CLSU.RAF.MOD.XFU'
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF ( key%pos == -1 ) THEN
           gus6 = err_ind
        ELSE
          key%faname = 'CLSV.RAF.MOD.XFU'
          CALL fill_grib_info(gid,key)
          CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk1)
          IF ( key%pos == -1 ) THEN
             gus6 = err_ind
          ELSE
             gus6(:,:) = sqrt(fldwrk(1:nx,1:ny)**2+fldwrk1(1:nx,1:ny)**2)
          ENDIF
        ENDIF

      ENDIF

!
!              5.12  Tmin
!
      IF ( any ( abs (tmin(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%faname='CLSMINI.TEMPERAT'
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF (key%pos == -1 ) THEN
          CALL print_grib_api_key('Not found',key)
          tmin = err_ind
        ELSE
          tmin = fldwrk(1:nx,1:ny)
        ENDIF
      ENDIF
!
!              5.13  Tmax
!
      IF ( any ( abs (tmax(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%faname='CLSMAXI.TEMPERAT'
        CALL fill_grib_info(gid,key)
        CALL aread(fid,geo%nlon,geo%nlat,key,fldwrk)
        IF (key%pos == -1 ) THEN
          CALL print_grib_api_key('Not found',key)
          tmax = err_ind
        ELSE
          tmax = fldwrk(1:nx,1:ny)
        ENDIF
      ENDIF

!
!-----------------------------------------------------------------------
!
!*      6.0 CLOSE THE FIELD DATA BASE FILE
!
      CALL aclose(fid,input_format,'READ',ierr)
          
!
!-----------------------------------------------------------------------
!
!*      7.0 EXTRACT DDR INFORMATION
!
!
      CALL get_cadre_vlev(fid)
      ahalf = glist(fid)%ahalf
      bhalf = glist(fid)%bhalf
!
      DO ilev=nlev,1,-1
         afull(ilev) = 0.5_jprb * SUM(ahalf(ilev:ilev+1))
         bfull(ilev) = 0.5_jprb * SUM(bhalf(ilev:ilev+1))
      ENDDO

      IF ( lvisibility ) THEN
        pf = afull(nlev) + bfull(nlev)*ps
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
      ENDIF

!
!-----------------------------------------------------------------------
!
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)

      geo => NULL()
      CALL grib_release(gid)

 RETURN
 END
