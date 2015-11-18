      SUBROUTINE GETFA(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,                    &
     &                 t2m,rh2m,u10m,v10m,gus6,accprl,accprc,           &
     &                 vis,tmin,tmax,                                   &
     &                 ntotal,frland,mask,land_limit,                   &
     &                 key,                                             &
     &                 AFULL,BFULL,AHALF,BHALF,                         &
     &                 err_ind,found_lsm,                               &
     &                 lunarc,larome)
!
!     Read HARMONIE data for verification. Input format can be either
!     GRIB or FA controlled by the namelist variable input_format.
!     To make sure this works the GRIB parameters has to be used
!

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE griblist
      USE spectral
      USE namelist_control, ONLY: input_format

      IMPLICIT NONE
!
!-------------------------------------------------------------------
!
!    0.1  INPUT AND OUTPUT PARAMETERS
!
      INTEGER(KIND=jpim) NLEV,NX,NY
      LOGICAL LAROME
      REAL(KIND=jprb) FIS(NX,NY),         PS(NX,NY),                    &
     &       T(NX,NY,NLEV),     Q(NX,NY,NLEV),                          &
     &       u(NX,NY,NLEV),     v(NX,NY,NLEV),                          &
     &      ts(nx,ny),                                                  &
     &     t2m(nx,ny),        rh2m(nx,ny),                              &
     &    u10m(nx,ny),       v10m(nx,ny),                               &
     &  accprl(nx,ny),     accprc(nx,ny),                               &
     &    tmin(nx,ny),     tmax(nx,ny),                                 &
     &  ntotal(nx,ny),     gus6(nx,ny),                                 &
     &  frland(nx,ny),     vis(nx,ny),                                  &
     &      cw(nx,ny),     ci(nx,ny),                                   &
     &    rain(nx,ny),                                                  &
     &    snow(nx,ny),                                                  &
     & graupel(nx,ny),pf(nx,ny)

      REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)
      REAL(KIND=jprb), ALLOCATABLE :: fldwrk1(:,:)

      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),                       &
     &        AHALF(nlev+1),BHALF(nlev+1),land_limit,                   &
     &        err_ind
      INTEGER(KIND=jpim) LUNARC

      LOGICAL :: mask(nx,ny),found_lsm,lvisibility

      TYPE(gribkey ) :: key
!
!-----------------------------------------------------------------------
!
!    0.3  LOCAL DECLARATIONS
!
      INTEGER(KIND=jpim) ILEV,IERR
!
!-------------------------------------------------------------------

      lvisibility = .FALSE.
!
!     Prepare the spectral reading
      IF ( input_format == 'FA' .AND.do_spectral)                       &
     &   CALL setup_spectral(glist%geo)
!
!-----------------------------------------------------------------------
!
!*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
      ALLOCATE(fldwrk(glist%geo%nlon,glist%geo%nlat))
      ALLOCATE(fldwrk1(glist%geo%nlon,glist%geo%nlat))
!
!     Remember that nx = nlon - nlon_e
!     Remember that ny = nlat - nlat_e
!
!*             5.1  READ FIS
!
      IF ( any ( abs (fis(:,:) - err_ind) < 1.e-6_jprb)) THEN
         key%name = 'SPECSURFGEOPOTEN'
         key%ttt = 105
         key%ppp = 006
         key%lll = 000
         CALL print_gribkey('Try',key)
         CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         IF ( key%pos == -1 ) THEN
           CALL print_gribkey('Not found',key)
           fis = err_ind
         ELSE
           fis = fldwrk(1:nx,1:ny)
         ENDIF
      ENDIF
!
!
!*             5.2  READ PS
!
      IF ( any ( abs (ps(:,:) - err_ind) < 1.e-6_jprb)) THEN
         key%name = '#'
         key%ttt = 105
         key%ppp = 001
         key%lll = 000
         CALL print_gribkey('Try',key)
         CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         IF ( key%pos == -1 ) THEN
            CALL print_gribkey('Not found',key)
            ps = err_ind
         ELSE
            ps = fldwrk(1:nx,1:ny)
            IF (MAXVAL(ps) < 100._jprb ) ps = EXP(ps)
         ENDIF
      ENDIF
!
!
!*              5.3  READ MODEL LEVEL FIELDS
!
      IF ( any ( abs (t(:,:,1) - err_ind) < 1.e-6_jprb)) THEN
      key%name = '#'
      KEY%ttt = 109
      DO 500 ILEV=1,NLEV
         KEY%LLL = ILEV
!
!
!*                5.3.3  TEMPERATURE
!
      key%name = '#'
      key%ppp = 011
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)

      IF ( key%pos == -1 ) THEN
         WRITE(6,*)'No model level data found in getfa'
         CALL ABORT
      ENDIF

      T(:,:,ILEV) = fldwrk(1:nx,1:ny)
!
!
!*                5.3.4  HUMIDITY
!
      key%name = '#'
      key%ppp = 051
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      Q(:,:,ILEV) = fldwrk(1:nx,1:ny)
!
!
!*                5.3.3  U COMPONENT
!
      key%name = '#'
      key%ppp = 033
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      U(:,:,ILEV) = fldwrk(1:nx,1:ny)
!
!
!*                5.3.4  V COMPONENT
!
      key%name = '#'
      key%ppp = 034
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      V(:,:,ILEV) = fldwrk(1:nx,1:ny)
!

  500 CONTINUE

      ENDIF

!
!
!*                5.3.5  LOWEST MODEL LEVEL HYDROMETEORS
!

      key%ttt = 109
      key%lll = nlev

      cw = err_ind
      key%name = '#'
      key%ppp = 076
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
      IF ( key%pos /= -1 ) cw(:,:) = fldwrk(1:nx,1:ny)

      ci = err_ind
      key%name = '#'
      key%ppp = 058
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
      IF ( key%pos /= -1 ) ci(:,:) = fldwrk(1:nx,1:ny)

      rain = err_ind
      key%name = '#'
      key%ppp = 181
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
      IF ( key%pos /= -1 ) rain(:,:) = fldwrk(1:nx,1:ny)

      snow = err_ind
      key%name = '#'
      key%ppp = 184
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
      IF ( key%pos /= -1 ) snow(:,:) = fldwrk(1:nx,1:ny)

      graupel = err_ind
      key%name = '#'
      key%ppp = 201
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
      IF ( key%pos /= -1 ) graupel(:,:) = fldwrk(1:nx,1:ny)

      lvisibility   = ( ALL(cw-err_ind>1.e-6)      .AND.                &
     &                  ALL(ci-err_ind>1.e-6)      .AND.                &
     &                  ALL(rain-err_ind>1.e-6)    .AND.                &
     &                  ALL(snow-err_ind>1.e-6)    .AND.                &
     &                  ALL(graupel-err_ind>1.e-6) )


!
!*             5.4  2 metre temperature
!
      IF ( any ( abs (t2m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%name = '#'
      key%ttt = 105
      key%ppp = 011
      key%lll = 002
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         CALL print_gribkey('Not found',key)
         T2M = err_ind
      ELSE
         T2M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF

      lvisibility = ( ALL( abs(t2m-err_ind)>1.e-6 )      .AND.          &
     &                lvisibility )

!
!
!*             5.5  2 metre relative humidity
!
      IF ( any ( abs (rh2m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%name = '#'
      key%ttt = 105
      key%ppp = 052
      key%lll = 002
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         CALL print_gribkey('Not found',key)
         RH2M = err_ind
      ELSE
         RH2M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF

      lvisibility = ( ALL( abs(rh2m-err_ind)>1.e-6 )      .AND.         &
     &                lvisibility )

!
!*             5.6  10 metre u wind component
!
      IF ( any ( abs (u10m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%name = '#'
      key%ttt = 105
      key%ppp = 033
      key%lll = 010
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         CALL print_gribkey('Not found',key)
         U10M = err_ind
      ELSE
         U10M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
!
!
!*             5.7  10 metre v wind component
!
      IF ( any ( abs (v10m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%name = '#'
      key%ttt = 105
      key%ppp = 034
      key%lll = 010
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         CALL print_gribkey('Not found',key)
         V10M = err_ind
      ELSE
         V10M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
!

      IF ( LAROME ) THEN

       IF ( any ( abs (accprl(:,:) - err_ind) < 1.e-6_jprb)) THEN

         accprc = 0.0_jprb
!
!*       5.8.1 accumulated rainfall, SURFACCPLUIE
!
         key%name = '#'
         key%ttt = 105
         key%ppp = 181
         key%lll = 000
         key%tri = 4
         CALL print_gribkey('Try',key)
         CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         IF ( key%pos == -1 ) THEN
            CALL print_gribkey('Not found',key)
            ACCPRL = err_ind
         ELSE
            ACCPRL = fldwrk(1:nx,1:ny)
!
!*             5.8.2 accumulated snow, SURFACCNEIGE
!
            key%name = '#'
            key%ttt = 105
            key%ppp = 184
            key%lll = 000
            key%tri = 4
            CALL print_gribkey('Try',key)
            CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
            IF ( key%pos == -1 ) THEN
               CALL print_gribkey('Not found',key)
            ELSE
               ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
            ENDIF

!
!*             5.8.3 accumulated graupel, SURFACCGRAUPEL
!
            key%name = '#'
            key%ttt = 105
            key%ppp = 201
            key%lll = 000
            key%tri = 4
            CALL print_gribkey('Try',key)
            CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
            IF ( key%pos == -1 ) THEN
               CALL print_gribkey('Not found',key)
            ELSE
              ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
            ENDIF

         ENDIF

       ENDIF

      ELSE
!
!*       5.8.1 large scale precipitation
!
         IF ( any ( abs (accprl(:,:) - err_ind) < 1.e-6_jprb)) THEN

!          SURFPREC.EAU.GEC
           key%name = '#'
           key%ttt = 105
           key%ppp = 182
           key%lll = 000
           key%tri = 4
           CALL print_gribkey('Try',key)
           CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)

           IF ( key%pos == -1 ) THEN
             CALL print_gribkey('Not found',key)
             ACCPRL = err_ind
           ELSE
             ACCPRL = fldwrk(1:nx,1:ny)
!
!*           5.8.2  large scale snow
!            SURFPREC.NEI.GEC
!
             key%name = '#'
             key%ttt = 105
             key%ppp = 079
             key%lll = 000
             key%tri = 004
             CALL print_gribkey('Try',key)
             CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
             IF ( key%pos == -1 ) THEN
                CALL print_gribkey('Not found',key)
                ACCPRL = err_ind
             ELSE
                ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
             ENDIF
           ENDIF
         ENDIF
!
!*       5.9.1  convective precipitation
!        SURFPREC.EAU.CON
!
         IF ( any ( abs (accprc(:,:) - err_ind) < 1.e-6_jprb)) THEN
           key%name = '#'
           key%ttt = 105
           key%ppp = 183
           key%lll = 000
           key%tri = 004
           CALL print_gribkey('Try',key)
           CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
           IF ( key%pos == -1 ) THEN
             CALL print_gribkey('Not found',key)
             ACCPRC = err_ind
           ELSE
             ACCPRC = fldwrk(1:nx,1:ny)
!
!*           5.9.2 Convective snow
!            SURFPREC.NEI.CON
!
             key%name = '#'
             key%ttt = 105
             key%ppp = 078
             key%lll = 000
             key%tri = 4
             CALL print_gribkey('Try',key)
             CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
             IF ( key%pos == -1 ) THEN
               CALL print_gribkey('Not found',key)
               ACCPRC = err_ind
             ELSE
               ACCPRC = ACCPRC + fldwrk(1:nx,1:ny)
             ENDIF
           ENDIF

         ENDIF

      ENDIF
!
!
!*             5.x LSM
!
      key%tri = 000

      IF ( .NOT. found_lsm ) THEN
         key%name = '#'
         key%ttt = 105
         key%ppp = 081
         key%lll = 000
         CALL print_gribkey('Try',key)
         CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         IF (key%pos /= -1 ) THEN
            frland = fldwrk(1:nx,1:ny)
            mask = ( frland >= land_limit )
            found_lsm = .TRUE.
         ENDIF
      ENDIF

      lvisibility = ( found_lsm .AND. lvisibility )

!
!
!*             5.10  surface temperature
!
      IF ( any ( abs (ts(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%name = '#'
        key%ttt = 105
        key%ppp = 011
        key%lll = 000
        CALL print_gribkey('Try',key)
        CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)

        IF (key%pos == -1 ) THEN
          CALL print_gribkey('Not found',key)
          TS = err_ind
        ELSE
          TS = fldwrk(1:nx,1:ny)
        ENDIF
      ENDIF
!
!              5.11  Cloud cover
!
      IF ( any ( abs (ntotal(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%name = '#'
        key%ttt = 105
        key%ppp = 071
        key%lll = 000
        CALL print_gribkey('Try',key)
        CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
        IF (key%pos == -1 ) THEN
          CALL print_gribkey('Not found',key)
          NTOTAL = err_ind
        ELSE
          NTOTAL = fldwrk(1:nx,1:ny)
        ENDIF
      ENDIF
!
!*             5.11  Max wind gust
!
      IF ( any ( abs (gus6(:,:) - err_ind) < 1.e-6_jprb)) THEN
!       CLSU.RAF.MOD.XFU
        key%name = '#'
        key%ttt = 105
        key%ppp = 162
        key%lll = 010
        key%tri = 002
        CALL print_gribkey('Try',key)
        CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
        IF ( key%pos == -1 ) THEN
           gus6 = err_ind
        ELSE
!         CLSV.RAF.MOD.XFU
          key%name = '#'
          key%ttt = 105
          key%ppp = 163
          key%lll = 010
          key%tri = 002
          CALL print_gribkey('Try',key)
          CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk1)
          IF ( key%pos == -1 ) THEN
             CALL print_gribkey('Not found',key)
             gus6 = err_ind
          ELSE
             gus6(:,:) =                                                &
     &       sqrt(fldwrk(1:nx,1:ny)**2+fldwrk1(1:nx,1:ny)**2)
          ENDIF
        ENDIF

      ENDIF
!
!              5.12  Tmin
!
      IF ( any ( abs (tmin(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%name = '#'
        key%ttt = 105
        key%ppp = 016
        key%lll = 002
        key%tri = 002
        CALL print_gribkey('Try',key)
        CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
        IF (key%pos == -1 ) THEN
          CALL print_gribkey('Not found',key)
          tmin = err_ind
        ELSE
          tmin = fldwrk(1:nx,1:ny)
        ENDIF
      ENDIF
!
!              5.13  Tmax
!
      IF ( any ( abs (tmax(:,:) - err_ind) < 1.e-6_jprb)) THEN
        key%name = '#'
        key%ttt = 105
        key%ppp = 015
        key%lll = 002
        key%tri = 002
        CALL print_gribkey('Try',key)
        CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,key,fldwrk)
        IF (key%pos == -1 ) THEN
          CALL print_gribkey('Not found',key)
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
       CALL aclose(lunarc,input_format,'READ',ierr)
!
!-----------------------------------------------------------------------
!
!*      7.0 EXTRACT DDR INFORMATION
!
!
      AHALF = glist%ahalf
      BHALF = glist%bhalf

!
      DO ilev=nlev,1,-1
         afull(ilev) = 0.5_jprb * SUM(ahalf(ilev:ilev+1))
         bfull(ilev) = 0.5_jprb * SUM(bhalf(ilev:ilev+1))
      ENDDO

      IF ( lvisibility ) THEN
        pf = afull(nlev) + bfull(nlev)*ps
        CALL visibility(glist%geo%projection,nx,ny,glist%geo%west,      &
     &       glist%geo%south,glist%geo%projlon,glist%geo%projlat,       &
     &       glist%geo%projlat2,glist%geo%polon,glist%geo%polat,        &
     &       glist%geo%dlon,glist%geo%dlat,                             &
     &       cw,ci,rain,snow,                                           &
     &       graupel,t(:,:,nlev),t2m,rh2m,frland,pf,vis)
      ENDIF
!
!-----------------------------------------------------------------------
!
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)

      RETURN
      END
