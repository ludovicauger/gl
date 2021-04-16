SUBROUTINE transmittance(gid,par_ind,nreadkey,readkey,geo,allfld)

    ! Calculate Transmittance
    !
    ! Authors
    ! K P. Nielsen: Local DMI implementation based on RADLSW
    !               from IFS by J.-J. Morcrette
    ! K.S. Hintz: gl implementaion of post-processing routine, DMI, 2021
   
    USE glkind,         ONLY : jpim,jprb
    USE typez,          ONLY : geometry,grib_api_key
    USE grib_api_list,  ONLY : glist,soft_check_key,init_grib_api_key
    USE konstants,      ONLY : gravit,rair,tzero,zz,pi
   
    IMPLICIT NONE
   
    ! Input
    INTEGER(KIND=jpim), INTENT(IN   ) :: par_ind,nreadkey,gid
    TYPE(grib_api_key), INTENT(IN   ) :: readkey(nreadkey)
    TYPE(geometry),     INTENT(IN   ) :: geo
    ! Input and Output
    REAL(KIND=jprb),    TARGET,    INTENT(INOUT) :: allfld(geo%nlon,geo%nlat,nreadkey)

    ! Local
    INTEGER(KIND=jpim), PARAMETER     :: NSW=6
    INTEGER(KIND=jpim)                :: i, j, k, ix, jy, kp
    INTEGER(KIND=jpim)                :: JSW
    INTEGER(KIND=jpim)                :: AllocateStatus
   
    REAL(KIND=jprb)                   :: MUAV, UVVIS
    REAL(KIND=jprb)                   :: ZCG, ZOMEGA, ZTAU
   
    REAL(KIND=jprb)                   :: ZASYMX, ZGI, ZGL, ZIWGKG, ZLWGKG,&
                                       & ZOI , ZOL , ZOMGMX, ZTAUMX, ZTEMPC, &
                                       & ZTOI, ZTOL, ZZFIWP, ZZFLWP, ZDPOG , ZPODT
   
    REAL(KIND=jprb)                   :: ZALND, ZASEA, ZD, ZDEN, ZNTOT, ZNUM, Z1RADI, &
                                       & ZBETAI, ZOMGI, ZTCELS, ZFSR, ZAIWC, ZBIWC, &
                                       & ZDefRe, ZRefDe
   
    REAL(KIND=jprb)                   :: RCCNLND, RCCNSEA, RRe2De, REPLOG, REPSC, REPSCW, RTICE
    REAL(KIND=jprb)                   :: zphalf, zphnp1, zpfll
    
    ! Local 1D
    REAL(KIND=jprb)                   ::  RKPNWCA(6), RKPNWCB(6), RKPNWCC(6), RKPNWCD(6), &
                                        & RKPNWCE(6), RKPNWCF(6), RKPNWCG(6), RKPNWCH(6), &
                                        & RFUAA0(6), RFUAA1(6), RFUBB0(6), RFUBB1(6), RFUBB2(6), RFUBB3(6), &
                                        & RFUCC0(6), RFUCC1(6), RFUCC2(6), RFUCC3(6), RSUN2(6)

    ! Local 2D
    REAL(KIND=jprb), POINTER          :: transmit(:,:) => NULL()

    REAL(KIND=jprb)                   :: cloudcover(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ps(geo%nlon,geo%nlat) ! Surface Pressure

    REAL(KIND=jprb)                   :: ZFLWP(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ZFIWP(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ZLWC(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ZIWC(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ZRADLP(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ZRADIP(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: ZDESR(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: PQLWP(geo%nlon,geo%nlat)
    REAL(KIND=jprb)                   :: PQIWP(geo%nlon,geo%nlat)

    REAL(KIND=jprb)                   :: lsm(geo%nlon,geo%nlat) ! Land-Sea Mask
    REAL(KIND=jprb)                   :: albedo(geo%nlon,geo%nlat) ! Albedo

    ! Local 3D
    REAL(KIND=jprb)                   :: tf(geo%nlon,geo%nlat,geo%nlev) ! Full-level Temperature
    REAL(KIND=jprb)                   :: pf(geo%nlon,geo%nlat,geo%nlev) ! Full-level Pressure
    REAL(KIND=jprb)                   :: ph(geo%nlon,geo%nlat,geo%nlev+1) ! Half-level Pressure
    REAL(KIND=jprb)                   :: dpf(geo%nlon,geo%nlat,geo%nlev) ! Renaming of PDP

    TYPE(grib_api_key) :: key
   
   ! ------------------------------------------------------------------------
    write(*,*)'in to transmittance, shortname= ',readkey(par_ind)%shortname
   
    transmit => allfld(:,:,par_ind)
   
    CALL init_grib_api_key(key)

    MUAV = 1.0_jprb/SQRT(3.0_jprb)
   
    RCCNLND = 900.0_JPRB  ! Land CCNs from Martin et al. (1994)
    RCCNSEA = 50.0_JPRB   ! Sea CCNs from Martin et al. (1994)
    RRe2De  = 0.64952_JPRB ! hexagonal crystals for definition of equivalent radius/diameter
   
    !* Water cloud properties - from Nielsen (2014)
    RKPNWCA = (/ 1.500_JPRB     , 1.606_JPRB     , 1.638_JPRB     , 1.685_JPRB     , 1.77_JPRB     , 1.87_JPRB     /)
    RKPNWCB = (/ 1.000_JPRB     , 1.015_JPRB     , 1.019_JPRB     , 1.024_JPRB     , 1.035_JPRB    , 1.046_JPRB    /)
    RKPNWCC = (/ 1.000_JPRB     , 1.000_JPRB     , 1.000_JPRB     , 0.99999_JPRB   , 0.9985_JPRB   , 0.823_JPRB    /)
    RKPNWCD = (/ 1.E-07_JPRB    , 3.3E-08_JPRB   , 1.E-07_JPRB    , 1.49E-05_JPRB  , 9.2E-04_JPRB  , 4.E-03_JPRB   /)
    RKPNWCE = (/ 0.868_JPRB     , 0.868_JPRB     , 0.868_JPRB     , 0.867_JPRB     , 0.864_JPRB    , 0.886_JPRB    /)
    RKPNWCF = (/ 1.4E-04_JPRB   , 1.4E-04_JPRB   , 2.5E-04_JPRB   , 3.1E-04_JPRB   , 5.4E-04_JPRB  , 1.1E-03_JPRB  /)
    RKPNWCG = (/ 0.061_JPRB     , 0.061_JPRB     , 0.063_JPRB     , 0.078_JPRB     , 0.133_JPRB    , 0.20_JPRB     /)
    RKPNWCH = (/ 0.25_JPRB      , 0.25_JPRB      , 0.25_JPRB      , 0.195_JPRB     , 0.194_JPRB    , 0.18_JPRB     /)
   
    !* Ice cloud properties - from Fu (1996) as tabulated in Sun & Rikus (1999)
    RFUAA0 = (/-1.30817E-04_JPRB,-1.30817E-04_JPRB,-1.30817E-04_JPRB,-6.39479E-05_JPRB,-6.74730E-06_JPRB, 1.62674E-04_JPRB /)
    RFUAA1 = (/ 2.52883E+00_JPRB, 2.52883E+00_JPRB, 2.52883E+00_JPRB, 2.52393E+00_JPRB, 2.52056E+00_JPRB, 2.49823E+00_JPRB /)
    RFUBB0 = (/-1.55357E-08_JPRB,-1.55357E-08_JPRB,-1.55357E-08_JPRB,-7.90657E-07_JPRB, 9.64842E-04_JPRB, 2.25112E-01_JPRB /)
    RFUBB1 = (/ 1.95793E-07_JPRB, 1.95793E-07_JPRB, 1.95793E-07_JPRB, 7.79991E-06_JPRB, 9.09809E-04_JPRB, 3.05017E-03_JPRB /)
    RFUBB2 = (/-2.31234E-10_JPRB,-2.31234E-10_JPRB,-2.31234E-10_JPRB, 2.90894E-10_JPRB,-3.57557E-06_JPRB,-2.54236E-05_JPRB /)
    RFUBB3 = (/ 1.12247E-12_JPRB, 1.12247E-12_JPRB, 1.12247E-12_JPRB,-2.02818E-12_JPRB, 1.00197E-08_JPRB, 8.49116E-08_JPRB /)
    RFUCC0 = (/ 7.39781E-01_JPRB, 7.39781E-01_JPRB, 7.39781E-01_JPRB, 7.52335E-01_JPRB, 7.56307E-01_JPRB, 8.30812E-01_JPRB /)
    RFUCC1 = (/ 9.10564E-04_JPRB, 9.10564E-04_JPRB, 9.10564E-04_JPRB, 1.06211E-03_JPRB, 1.73364E-03_JPRB, 2.62788E-03_JPRB /)
    RFUCC2 = (/-4.62479E-07_JPRB,-4.62479E-07_JPRB,-4.62479E-07_JPRB,-2.45770E-06_JPRB,-8.92191E-06_JPRB,-2.43196E-05_JPRB /)
    RFUCC3 = (/-1.05910E-08_JPRB,-1.05910E-08_JPRB,-1.05910E-08_JPRB,-3.03712E-09_JPRB, 1.97757E-08_JPRB, 8.23543E-08_JPRB /)
   
    ! Fractions for the shortwave spectrum per spectral band:
    RSUN2(1)=0.0000_JPRB
    RSUN2(2)=0.1149_JPRB
    RSUN2(3)=0.3813_JPRB
    RSUN2(4)=0.3509_JPRB
    RSUN2(5)=0.1487_JPRB
    RSUN2(6)=0.0042_JPRB
   
    ! Security parameters:
    REPLOG=1.E-12_JPRB
    REPSC=1.E-04_JPRB
    REPSCW=1.E-12_JPRB
    RTICE=250.16_JPRB ! Below -23 deg. C all clouds are assumed to be ice
   
    ! Get depending variables
    ! Find ps
      key%shortname = 'pres'
      key%level     = 000
      key%levtype   = 'heightAboveGround'
      key%tri       = 000
      CALL soft_check_key(key,readkey,nreadkey)
      IF ( key%pos == -1 ) THEN
         key%level = 1
         key%levtype = 'hybrid'
         CALL soft_check_key(key,readkey,nreadkey)
         IF ( key%pos == -1 ) THEN
           WRITE(6,*)'Could not find PS'
           CALL abort
         ENDIF
      ENDIF
   
      ps(:,:) = allfld(:,:,key%pos)
      IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)
   
    ! Get land-sea mask
    key%level     = 0
    key%levtype   = 'heightAboveGround'
    key%tri       = 0
   
    key%shortname = 'lsm'
    CALL soft_check_key(key,readkey,nreadkey)
    lsm(:,:) = allfld(:,:,key%pos)
   
    DO jy = 1,geo%nlat
     DO ix = 1,geo%nlon
       zphnp1 = glist(gid)%ahalf(geo%nlev+1)+glist(gid)%bhalf(geo%nlev+1)*ps(ix,jy)
       zphalf = glist(gid)%ahalf(geo%nlev)+glist(gid)%bhalf(geo%nlev)*ps(ix,jy)
       zpfll = (zphalf+zphnp1)*0.5_jprb
   
       dpf(ix,jy,geo%nlev) = zphnp1 - zphalf
   
       ph(ix,jy,geo%nlev) = zphalf
       ph(ix,jy,geo%nlev+1) = zphnp1
   
       pf(ix,jy,geo%nlev) = zpfll
   
       transmit(ix,jy) = 0.0_jprb ! Initialise transmittance
   
       IF ( lsm(ix,jy)<0.5_jprb ) THEN
          albedo(ix,jy) = 0.07_jprb ! Albedo Sea
       ELSE
          albedo(ix,jy) = 0.18_jprb ! Albedo Land
       ENDIF
   
     ENDDO
    ENDDO
   
   
    key%levtype   = 'hybrid'
    key%tri       = 0
    key%shortname = 't'
   
    DO k = geo%nlev-1,1,-1
   
     kp = k+1
   
     key%level=k
     CALL soft_check_key(key,readkey,nreadkey)
     tf(:,:,k) = allfld(:,:,key%pos)
   
     DO jy=1,geo%nlat
       DO ix=1,geo%nlon
   
         zphalf = glist(gid)%ahalf(kp)+glist(gid)%bhalf(kp)*ps(ix,jy)
         zpfll = ( zphalf + ph(ix,jy,kp) )*0.5_jprb
   
         dpf(ix,jy,k) = ph(ix,jy,kp) - zphalf
         ph(ix,jy,k) = zphalf
   
         pf(ix,jy,k) = zpfll
   
       ENDDO
     ENDDO
   
    ENDDO
   
    !*   1.     SET-UP INPUT QUANTITIES FOR RADIATION
    !           -------------------------------------
   
    ZRefDe = RRe2De
    ZDefRe = 1.0_jprb / ZRefDe
   
    !*   2.     CLOUD PARAMETERS
    !           ----------------
   
    !     2.2    CLOUD ICE AND LIQUID CONTENT AND PATH
    !     --------------------------------------------
   
    DO i = 1,geo%nlev
     j = geo%nlev + 1 - i
   
     key%levtype   = 'hybrid'
     key%tri       = 0
     key%level     = j
   
     key%shortname = 'tcc'
     CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
     cloudcover = allfld(:,:,key%pos)
   
     key%shortname = 'cwat_cond'
     CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
     PQLWP = allfld(:,:,key%pos)
   
     key%shortname = 'ciwc_cond'
     CALL soft_check_key(key,readkey,nreadkey,.TRUE.)
     PQIWP = allfld(:,:,key%pos)
   
     DO jy = 1,geo%nlat
      DO ix = 1,geo%nlon
   
   ! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
       IF (cloudcover(ix,jy) > REPSC) THEN
         ZLWGKG=MAX(PQLWP(ix,jy)*1000.0_JPRB,0.0_JPRB)
         ZIWGKG=MAX(PQIWP(ix,jy)*1000.0_JPRB,0.0_JPRB)
       ELSE
         ZLWGKG=0.0_JPRB
         ZIWGKG=0.0_JPRB
       ENDIF
   
    !* Modifications Martin et al
       ZDPOG=dpf(ix,jy,j)/gravit
       ZFLWP(ix,jy)=ZLWGKG*ZDPOG
       ZFIWP(ix,jy)=ZIWGKG*ZDPOG
   
       ZPODT = pf(ix,jy,j) / (rair*tf(ix,jy,j))
       ZLWC(ix,jy) = ZLWGKG*ZPODT
       ZIWC(ix,jy) = ZIWGKG*ZPODT
   
      ENDDO
     ENDDO
   
     ! --- EFFECTIVE RADIUS FOR WATER AND ICE PARTICLES
     DO jy=1,geo%nlat
       DO ix=1,geo%nlon
   
     !--- Based on Martin et al., 1994, JAS
       IF ( lsm(ix,jy)<0.5_jprb ) THEN
         ZASEA=RCCNSEA
         ZD=0.33_jprb
         ZNTOT=-1.15E-03_JPRB*ZASEA*ZASEA+0.963_JPRB*ZASEA+5.30_JPRB
       ELSE
         ZALND=RCCNLND !ZALAND RCCNLAND
         ZD=0.43_jprb
         ZNTOT=-2.10E-04_JPRB*ZALND*ZALND+0.568_JPRB*ZALND-27.9_JPRB
       ENDIF
   
       ZNUM=3.0_JPRB*ZLWC(ix,jy)*(1.0_JPRB+3.0_JPRB*ZD*ZD)**2.0_jprb
       ZDEN=4.0_JPRB*pi*ZNTOT*(1.0_JPRB+ZD*ZD)**3.0_jprb
   
       IF ( (ZNUM/ZDEN) > REPLOG ) THEN
         ZRADLP(ix,jy) = 100.0_JPRB*EXP(0.333_JPRB*LOG(ZNUM/ZDEN))
         ZRADLP(ix,jy) = MAX(ZRADLP(ix,jy), 4.0_JPRB)
         ZRADLP(ix,jy) = MIN(ZRADLP(ix,jy),16.0_JPRB)
       ELSE
         ZRADLP(ix,jy) = 4.0_jprb
       ENDIF
   
       ENDDO
     ENDDO
   
     !--- Diagnosing the ice particle effective radius/diameter
     !- ice particle effective radius =f(T) from Liou and Ou (1994)
   
     DO jy=1,geo%nlat
       DO ix=1,geo%nlon
   
         IF (tf(ix,jy,j) < RTICE) THEN
           ZTEMPC = tf(ix,jy,j)-tzero
         ELSE
           ZTEMPC = RTICE-tzero
         ENDIF
   
         ZRADIP(ix,jy)=326.3_jprb+ZTEMPC*(12.42_jprb+ZTEMPC*(0.197_jprb+ZTEMPC*0.0012_jprb))
   
         !- ice particle effective radius =f(T,IWC) from Sun and Rikus (1999)
         ! revised by Sun (2001)
         IF (ZIWC(ix,jy)>0.0_jprb) THEN
           ZTEMPC = tf(ix,jy,j)-83.15_jprb
           ZTCELS = tf(ix,jy,j)-tzero
           ZFSR = 1.2351_jprb + 0.0105_jprb * ZTCELS
           ! Sun, 2001 (corrected from Sun & Rikus, 1999)
           ZAIWC = 45.8966_jprb * ZIWC(ix,jy)**0.2214_jprb
           ZBIWC = 0.7957_jprb * ZIWC(ix,jy)**0.2535_jprb
           ZDESR(ix,jy) = ZFSR * (ZAIWC + ZBIWC*ZTEMPC)
           ZDESR(ix,jy) = MIN ( MAX( ZDESR(ix,jy), 30.0_jprb), 155.0_jprb)
           ZRADIP(ix,jy)= ZRefDe * ZDESR(ix,jy) + 15.0_jprb
         ELSE
           ZDESR(ix,jy) = 80.0_jprb
           ZRADIP(ix,jy)= ZRefDe * ZDESR(ix,jy)
         ENDIF
   
       ENDDO
     ENDDO
   
     !   2.3 CLOUD SHORTWAVE OPTICAL PROPERTIES
     !   --------------------------------------
   
     !   -------------------------
     ! --+ SW OPTICAL PARAMETERS +  Water clouds after Fouquart (1987)
     !   -------------------------  Ice clouds (Ebert, Curry, 1992)
   
     JSW=3
     DO jy=1,geo%nlat
       DO ix=1,geo%nlon
         ZTOL=0.0_jprb
         ZGL =0.0_jprb
         ZOL =0.0_jprb
         ZTOI=0.0_jprb
         ZGI =0.0_jprb
         ZOI =0.0_jprb
         ZTAU  = 0.0_jprb
         ZOMEGA= 1.0_jprb
         ZCG   = 0.0_jprb
   
         IF (ZFLWP(ix,jy)+ZFIWP(ix,jy) > 2.0_jprb * REPSCW) THEN
           !-- SW: Nielsen, 2013
           IF (ZFLWP(ix,jy) >= REPSCW) THEN
             ZTOL = ZFLWP(ix,jy)*RKPNWCA(JSW)*ZRADLP(ix,jy)**(-RKPNWCB(JSW))
             ZGL  = RKPNWCE(JSW) + RKPNWCF(JSW)*ZRADLP(ix,jy) - &
                    & RKPNWCG(JSW)*EXP(-RKPNWCH(JSW)*ZRADLP(ix,jy))
             ZOL  = RKPNWCC(JSW) - RKPNWCD(JSW)*ZRADLP(ix,jy)  
           ENDIF
           !-- SW: Fu 1996
           IF (ZFIWP(ix,jy) >= REPSCW) THEN
             Z1RADI = 1.0_jprb / ZDESR(ix,jy)
             ZBETAI = RFUAA0(JSW)+Z1RADI* RFUAA1(JSW)
             ZTOI   = ZFIWP(ix,jy) * ZBETAI
             ZOMGI  = RFUBB0(JSW)+ZDESR(ix,jy)*(RFUBB1(JSW) + ZDESR(ix,jy) &
                    &   *(RFUBB2(JSW)+ZDESR(ix,jy)* RFUBB3(JSW) ))
             ZOI    = 1.0_jprb - ZOMGI
             ZGI    = RFUCC0(JSW)+ZDESR(ix,jy)*(RFUCC1(JSW) + ZDESR(ix,jy) &
                    &   *(RFUCC2(JSW)+ZDESR(ix,jy)* RFUCC3(JSW) ))
             ZGI    = MIN(1.0_jprb, ZGI)
           ENDIF
   
         !  - MIX of WATER and ICE CLOUDS
         ZTAUMX= ZTOL + ZTOI
         ZOMGMX= ZTOL*ZOL + ZTOI*ZOI
         ZASYMX= ZTOL*ZOL*ZGL + ZTOI*ZOI*ZGI
   
         ZASYMX= ZASYMX/ZOMGMX
         ZOMGMX= ZOMGMX/ZTAUMX
   
         ! --- SW FINAL CLOUD OPTICAL PARAMETERS
         ZTAU  = ZTAUMX
         ZOMEGA= ZOMGMX
         ZCG   = ZASYMX
   
         transmit(ix,jy) = transmit(ix,jy) + ZTAU* &
                            & (1.0_jprb-ZOMEGA*(ZCG)**2.0_jprb)
   
         ENDIF
   
       ENDDO
     ENDDO
   
   ENDDO
   
   DO jy=1,geo%nlat
     DO ix=1,geo%nlon
       UVVIS=2.0_jprb*MUAV/(transmit(ix,jy) + 2.0_jprb*MUAV)
       transmit(ix,jy) = UVVIS / (1.0_jprb-(1.0_jprb-UVVIS)*albedo(ix,jy))
     ENDDO
   ENDDO
   
    NULLIFY(transmit)
   
    RETURN
   
   END SUBROUTINE transmittance