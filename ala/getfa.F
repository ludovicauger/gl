      SUBROUTINE GETFA(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,
     x                 t2m,rh2m,u10m,v10m,gus6,accprl,accprc,
     x                 vis,tmin,tmax,
     x                 ntotal,frland,mask,land_limit,
     x                 key,
     x                 AFULL,BFULL,AHALF,BHALF,
     x                 err_ind,found_lsm,
     x                 lunarc,larome)
C
C     Read HARMONIE data for verification. Input format can be either 
C     GRIB or FA controlled by the namelist variable input_format.
C     To make sure this works the GRIB parameters has to be used
C     

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE griblist
      USE spectral
      USE namelist_control, ONLY: input_format

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER(KIND=jpim) NLEV,NX,NY
      LOGICAL LAROME
      REAL(KIND=jprb) FIS(NX,NY),         PS(NX,NY),
     X       T(NX,NY,NLEV),     Q(NX,NY,NLEV),
     X       u(NX,NY,NLEV),     v(NX,NY,NLEV),
     x      ts(nx,ny),
     x     t2m(nx,ny),        rh2m(nx,ny),
     x    u10m(nx,ny),       v10m(nx,ny),
     x  accprl(nx,ny),     accprc(nx,ny),
     x    tmin(nx,ny),     tmax(nx,ny),
     x  ntotal(nx,ny),     gus6(nx,ny),
     x  frland(nx,ny),     vis(nx,ny),
     x      cw(nx,ny),     ci(nx,ny),
     x    rain(nx,ny),
     x    snow(nx,ny),
     x graupel(nx,ny),pf(nx,ny)

      REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)
      REAL(KIND=jprb), ALLOCATABLE :: fldwrk1(:,:)

      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),
     x        AHALF(nlev+1),BHALF(nlev+1),land_limit,
     x        err_ind
      INTEGER(KIND=jpim) LUNARC

      LOGICAL :: mask(nx,ny),found_lsm,lvisibility

      TYPE(gribkey ) :: key
C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER(KIND=jpim) ILEV,IERR
C
C-------------------------------------------------------------------

      lvisibility = .FALSE.
C
C     Prepare the spectral reading
      IF ( input_format == 'FA' .AND.do_spectral)
     +   CALL setup_spectral(glist%geo)
C
C-----------------------------------------------------------------------
C
C*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
      ALLOCATE(fldwrk(glist%geo%nlon,glist%geo%nlat))
      ALLOCATE(fldwrk1(glist%geo%nlon,glist%geo%nlat))
C
C     Remember that nx = nlon - nlon_e
C     Remember that ny = nlat - nlat_e
C
C*             5.1  READ FIS
C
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
C
C
C*             5.2  READ PS
C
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
C
C
C*              5.3  READ MODEL LEVEL FIELDS
C
      IF ( any ( abs (t(:,:,1) - err_ind) < 1.e-6_jprb)) THEN
      key%name = '#'
      KEY%ttt = 109
      DO 500 ILEV=1,NLEV
         KEY%LLL = ILEV
C
C
C*                5.3.3  TEMPERATURE
C
      key%name = '#'
      key%ppp = 011
      CALL print_gribkey('Try',key)
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)

      IF ( key%pos == -1 ) THEN
         WRITE(6,*)'No model level data found in getfa'
         CALL ABORT
      ENDIF

      T(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  HUMIDITY
C
      key%name = '#'
      key%ppp = 051
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      Q(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.3  U COMPONENT
C
      key%name = '#'
      key%ppp = 033
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      U(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  V COMPONENT
C
      key%name = '#'
      key%ppp = 034
      CALL aread(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      V(:,:,ILEV) = fldwrk(1:nx,1:ny)
C

  500 CONTINUE

      ENDIF

C
C
C*                5.3.5  LOWEST MODEL LEVEL HYDROMETEORS
C
      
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

      lvisibility   = ( ALL(cw-err_ind>1.e-6)      .AND.
     x                  ALL(ci-err_ind>1.e-6)      .AND.
     x                  ALL(rain-err_ind>1.e-6)    .AND.
     x                  ALL(snow-err_ind>1.e-6)    .AND.
     x                  ALL(graupel-err_ind>1.e-6) )


C
C*             5.4  2 metre temperature
C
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

      lvisibility = ( ALL( abs(t2m-err_ind)>1.e-6 )      .AND.
     x                lvisibility )

C
C
C*             5.5  2 metre relative humidity
C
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

      lvisibility = ( ALL( abs(rh2m-err_ind)>1.e-6 )      .AND.
     x                lvisibility )

C
C*             5.6  10 metre u wind component
C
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
C
C
C*             5.7  10 metre v wind component
C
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
C

      IF ( LAROME ) THEN

       IF ( any ( abs (accprl(:,:) - err_ind) < 1.e-6_jprb)) THEN

         accprc = 0.0_jprb
C
C*       5.8.1 accumulated rainfall, SURFACCPLUIE
C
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
C
C*             5.8.2 accumulated snow, SURFACCNEIGE
C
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
   
C
C*             5.8.3 accumulated graupel, SURFACCGRAUPEL
C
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
C
C*       5.8.1 large scale precipitation
C
         IF ( any ( abs (accprl(:,:) - err_ind) < 1.e-6_jprb)) THEN

C          SURFPREC.EAU.GEC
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
C
C*           5.8.2  large scale snow
C            SURFPREC.NEI.GEC
C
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
C 
C*       5.9.1  convective precipitation
C        SURFPREC.EAU.CON
C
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
C
C*           5.9.2 Convective snow
C            SURFPREC.NEI.CON
C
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
C
C
C*             5.x LSM
C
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

C
C
C*             5.10  surface temperature
C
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
c
c              5.11  Cloud cover
c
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
C
C*             5.11  Max wind gust
C
      IF ( any ( abs (gus6(:,:) - err_ind) < 1.e-6_jprb)) THEN
c       CLSU.RAF.MOD.XFU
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
c         CLSV.RAF.MOD.XFU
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
             gus6(:,:) = 
     x       sqrt(fldwrk(1:nx,1:ny)**2+fldwrk1(1:nx,1:ny)**2)
          ENDIF
        ENDIF

      ENDIF
c
c              5.12  Tmin
c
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
c
c              5.13  Tmax
c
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
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
       CALL aclose(lunarc,input_format,'READ',ierr)
C
C-----------------------------------------------------------------------
C
C*      7.0 EXTRACT DDR INFORMATION
C
C
      AHALF = glist%ahalf
      BHALF = glist%bhalf

c
      DO ilev=nlev,1,-1
         afull(ilev) = 0.5_jprb * SUM(ahalf(ilev:ilev+1))
         bfull(ilev) = 0.5_jprb * SUM(bhalf(ilev:ilev+1))
      ENDDO

      IF ( lvisibility ) THEN
        pf = afull(nlev) + bfull(nlev)*ps
        CALL visibility(glist%geo%projection,nx,ny,glist%geo%west,
     x       glist%geo%south,glist%geo%projlon,glist%geo%projlat,
     x       glist%geo%projlat2,glist%geo%polon,glist%geo%polat,
     x       glist%geo%dlon,glist%geo%dlat,
     x       cw,ci,rain,snow,
     x       graupel,t(:,:,nlev),t2m,rh2m,frland,pf,vis)
      ENDIF
c
C-----------------------------------------------------------------------
C
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)

      RETURN
      END
