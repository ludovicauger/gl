SUBROUTINE setup_harm_intp(gid,oid,nreadkey,   &
 npar_surf_clim,npar_surf,npar_mlev,       &
 climgeo)

 ! 
 ! Setup the namelist for HARMONIE LBC coupling 
 ! with ECMWF, RACMO, or HIRLAM
 ! 
 ! Ulf Andrae, SMHI, 2011
 ! Jisk Attema, KNMI, 2012  Add RACMO as possible host model. Set shortnames
 !                          to 'unknown' and pid to corresponding RACMO fields
 !

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE namelist_control, ONLY : readkey,mlevkey,         &
                              atmkey,max_atmkey,       &
                              afull,bfull,ahalf,bhalf, &
                              outgeo,output_format,    &
                              lnhdyn,lskip_surface,    &
                              latmkey_only,            &
                              lqgp,order,              &
                              luse_any_sfc_time,       &
                              printlev, input_source,  &
                              ldemand_all_levels,      &
                              outkey,nplev,ext_bd_oro, &
                              bdmember,lmap2lima

 USE grib_api_list,    ONLY : glist,soft_check_key,print_grib_api_key
 USE fa_and_grib,      ONLY : find_grb

 IMPLICIT NONE

 ! Input 

 INTEGER(KIND=jpim),        INTENT(IN   ) :: gid,oid
 INTEGER(KIND=jpim),        INTENT(INOUT) :: npar_surf_clim
 INTEGER(KIND=jpim),        INTENT(INOUT) :: npar_surf
 INTEGER(KIND=jpim),        INTENT(INOUT) :: npar_mlev
 INTEGER(KIND=jpim),        INTENT(  OUT) :: nreadkey
 TYPE(geometry), INTENT(  IN ) :: climgeo


 ! Local

 INTEGER(KIND=jpim) :: i,j,iis,iie,nlev,             &
                       ii_geo,ii_ps,nnnq,uid

 CHARACTER(LEN=03) :: ci = ''
 CHARACTER(LEN=20) :: clevtype = ''
 
 TYPE(grib_api_key) :: alt_ps,alt_geo
 !--------------------------------------------------------------------------------


 ! Setup parameters to be read

 nlev        = outgeo%nlev
 outgeo      = climgeo
 outgeo%nlev = nlev

 IF (outgeo%nlev <= 0 ) THEN
    
    ! Copy the levels on the input file

    outgeo%nlev = glist(gid)%geo%nlev

    afull(1:outgeo%nlev)   = glist(gid)%afull
    bfull(1:outgeo%nlev)   = glist(gid)%bfull
    ahalf(1:outgeo%nlev+1) = glist(gid)%ahalf
    bhalf(1:outgeo%nlev+1) = glist(gid)%bhalf

 ENDIF

 ! Use the levels from the namelist
    
 IF (SUM(ahalf)< 1.e-6_jprb .OR. SUM(afull)< 1.e-6_jprb  ) THEN

    IF (SUM(ahalf)< 1.e-6_jprb .AND.          &
        SUM(bhalf)< 1.e-6_jprb  ) THEN
       ahalf(outgeo%nlev+1) = 0._jprb
       bhalf(outgeo%nlev+1) = 1._jprb
   
       DO i=outgeo%nlev,1,-1
          ahalf(i) = 2._jprb * afull(i) - ahalf(i+1)
          bhalf(i) = 2._jprb * bfull(i) - bhalf(i+1)
       ENDDO
   
       ahalf = MAX(0._jprb,ahalf)
       bhalf = MAX(0._jprb,bhalf)
                                                    
    ELSEIF (SUM(afull)< 1.e-6_jprb .AND.          &
            SUM(bfull)< 1.e-6_jprb  ) THEN
   
       DO i=outgeo%nlev,1,-1
          afull(i) = 0.5_jprb * SUM(ahalf(i:i+1))
          bfull(i) = 0.5_jprb * SUM(bhalf(i:i+1))
       ENDDO
   
       afull = MAX(0._jprb,afull)
       bfull = MAX(0._jprb,bfull)
   
    ELSE
       WRITE(6,*)'NO A or B given in namelist'
       CALL ABORT
    ENDIF
 ENDIF

 IF ( lskip_surface .OR. latmkey_only ) THEN

    npar_surf_clim = 0
    npar_surf      = 0
    iis = 0
    iie = 0

 ELSE

 !
 ! The following fields are taken from a
 ! ALADIN climate file or possibly from the previous forecast
 ! See get_aladin_climate.F90
 !
 !
 ! 1 SURFZ0.FOIS.G    083   Surface roughness * g
 ! 2 SURFALBEDO       084   Surface albedo
 ! 3 SURFEMISSIVITE   235   Surface emissivity
 ! 4 SURFEPAIS.SOL    237   Soil depth
 ! 5 SURFET.GEOPOTENT 221   SDV of orography * g
 ! 6 SURFVAR.GEOP.ANI 222   Anisotropy coeff. of topography
 ! 7 SURFVAR.GEOP.DIR 220   Direction of main axis of topography
 ! 8 SURFIND.TERREMER 081   Land/Sea mask
 !18 SURFAEROS.SEA   >001:251-00000-'surface'@   1011500+000 000 Surface aerosol sea           
 !10 SURFIND.VEG.DOMI 231   Index of vegetation
 !11 SURFIND.FOLIAIRE 232   Leaf Area Index
 !12 SURFPROP.ARGILE  225   Percentage of clay within soil
 !13 SURFPROP.SABLE   226   Percentage of sand within soil
 !14 SURFRESI.STO.MIN 2'v'   Stomatal minium resistance
 !15 SURFGZ0.THERM    239   Thermal roughness length
 !16 SURFALBEDO.SOLNU 229   Albedo for bare ground
 !17 SURFALBEDO.VEG   230   Albedo for vegetation
 !18 SURFAEROS.SEA   >001:251-00000-'surface'@   1011500+000 000 Surface aerosol sea           
 !19 SURFAEROS.LAND  >001:252-00000-'surface'@   1011500+000 000 Surface aerosol land          
 !20 SURFAEROS.SOOT  >001:253-00000-'surface'@   1011500+000 000 Surface aerosol soot?         
 !21 SURFAEROS.DESERT>001:254-00000-'surface'@   1011500+000 000 Surface aerosol desert        
 !22 SURFA.OF.OZONE  >001:248-00000-'surface'@   1011500+000 000 SURFA OZONE                   
 !23 SURFB.OF.OZONE  >001:249-00000-'surface'@   1011500+000 000 SURFB OZONE                   
 !24 SURFC.OF.OZONE  >001:250-00000-'surface'@   1011500+000 000 SURFC OZONE     
 
 npar_surf_clim = 24

 iis = 1
 iie = npar_surf_clim 

 !readkey(iis:iie)%shortname = (/083,084,235,237,221,222,220,081,087,231,232,225,226,2'v',239,229,230,251,252,253,254,248,249,250/)

 readkey(iis:iie)%nnn = 0
 readkey(iis:iie)%faname = (/ &
  'SURFZ0.FOIS.G   ', &
  'SURFALBEDO      ', &
  'SURFEMISSIVITE  ', &
  'SURFEPAIS.SOL   ', &
  'SURFVAR.GEOP.ANI', &
  'SURFVAR.GEOP.DIR', &
  'SURFET.GEOPOTENT', &
  'SURFIND.TERREMER', &
  'SURFPROP.VEGETAT', &
  'SURFIND.VEG.DOMI', &
  'SURFIND.FOLIAIRE', &
  'SURFPROP.ARGILE ', &
  'SURFPROP.SABLE  ', &
  'SURFRESI.STO.MIN', &
  'SURFGZ0.THERM   ', &
  'SURFALBEDO.SOLNU', &
  'SURFALBEDO.VEG  ', &
  'SURFAEROS.SEA   ', &
  'SURFAEROS.LAND  ', &
  'SURFAEROS.SOOT  ', &
  'SURFAEROS.DESERT', &
  'SURFA.OF.OZONE  ', &
  'SURFB.OF.OZONE  ', &
  'SURFC.OF.OZONE  '/)


 !
 ! Surface gridpoint fields to be read from a previous 
 ! forecast or ECMWF
 !
 !   ALADIN                        ECMWF              DESCRIPTION
 ! 
 ! 1 SURFTEMPERATURE  (K)          skt (K)            Surface temperature 
 ! 2 SURFRESERV.EAU   (kg/m2)      swvl1 (m3/m3)      Surface soil wetness
 ! 3 PROFTEMPERATURE  (K)          stl2  (K)          Deep soil temperature
 ! 4 PROFRESERV.EAU   (kg/m2)      swvl2 (m3/m3)      Deep soil wetness
 ! 5 SURFRESERV.INTER (kg/m2)      198 (kg/m2)        Interception content
 ! 6 SURFRESERV.NEIGE (kg/m2)      sd (kg/m2)         Snow depth
 ! 7 SURFALBEDO NEIGE              as                 Snow albedo
 ! 8 SURFDENSIT.NEIGE              src  (kg/m3)       Snow density
 !

 !
 ! The following are set constant in ec2ald.f90
 !
 !09 SURFRESERV.GLACE (kg/m2)      193 (m3/m3)        Frozen superficial soil wetness 
 !10 PROFRESERV.GLACE (kg/m2)      193 (m3/m3)        Frozen deep soil wetness
 !11 SURFRES.EVAPOTRA              240                Resistance to evapotranspiration
 !
 
 npar_surf = 11

 iis = iie + 1
 iie = iis + npar_surf - 1

 SELECT CASE(input_source)

  CASE('ifs','hir')

   readkey(iis:iie)%shortname = (/ &
    'skt  ', &
    'swvl1', &
    'stl2 ', &
    'swvl2', &
    'src  ', &
    'sd   ', &
    'asn  ', &
    'rsn  ', &
    '#    ', &
    '#    ', &
    '#    '/)
   readkey(iis:iie)%level     = (/    0,      0,     7,      7,    0,   0,    0,   0,-1,-1,-1/)
   readkey(iis:iie)%levtype   = (/ &
    'surface            ', &
    'depthBelowLandLayer', &
    'depthBelowLandLayer', &
    'depthBelowLandLayer', &
    'surface            ', &
    'surface            ', &
    'surface            ', &
    'surface            ', &
    '#                  ', &
    '#                  ', &
    '#                  '/)
   readkey(iis:iie)%tri = 1

   ! Data is pure gridpoint 
   readkey(iis:iie)%nnn = 0

  CASE('racmo')

   readkey(iis:iie)%shortname = (/ &
    'unknown', &
    'unknown', &
    'unknown', &
    'unknown', &
    'unknown', &
    'unknown', &
    'unknown', &
    'unknown', &
    '#      ', &
    '#      ', &
    '#      '/)
   !                                skt,  swvl1,  stl2,  swvl2,  src,  sd,  asn, rsn, #, #, #
   readkey(iis:iie)%pid       = (/   11,     86,    11,     86,  194,  66,  156, 157,-1,-1,-1/)
   readkey(iis:iie)%level     = (/  999,    999,   998,    998,    0,   0,    0,   0,-1,-1,-1/)
   readkey(iis:iie)%levtype   = (/ &
    'heightAboveGround', &
    'heightAboveGround', &
    'heightAboveGround', &
    'heightAboveGround', &
    'heightAboveGround', &
    'heightAboveGround', &
    'heightAboveGround', &
    'heightAboveGround', &
    '#                ', &
    '#                ', &
    '#                '/)
   !readkey(iis:iie)%t2v = (/128,128,128,128,128,128,128,128,-1,-1,-1/)

   ! Data is pure gridpoint 
   readkey(iis:iie)%nnn = 0

 END SELECT 

 readkey(iis:iie)%faname = (/ &
  'SURFTEMPERATURE ', &
  'SURFRESERV.EAU  ', &
  'PROFTEMPERATURE ', &
  'PROFRESERV.EAU  ', &
  'SURFRESERV.INTER', &
  'SURFRESERV.NEIGE', &
  'SURFALBEDO NEIGE', &
  'SURFDENSIT.NEIGE', &
  'SURFRESERV.GLACE', &
  'PROFRESERV.GLACE', &
  'SURFRES.EVAPOTRA'/)


  IF ( input_source == 'ifs' .OR. input_source == 'racmo' ) THEN
    ! Do not require ice nor evapotranspration
    readkey(iie-2:iie)%loptional = (/.TRUE.,.TRUE.,.TRUE./)
    !
    ! Patrick Samuelsson: For SURFEX_PREP="yes" set unnecessary
    ! varibales to TRUE: 
    readkey(iis+4:iis+4)%loptional = (/.TRUE./) ! 5 SURFRESERV.INTER  src  Interception content
    readkey(iis+5:iis+5)%loptional = (/.TRUE./) ! 6 SURFRESERV.NEIGE  sd   Snow depth
    readkey(iis+6:iis+6)%loptional = (/.TRUE./) ! 7 SURFALBEDO NEIGE  asn  Snow albedo
    readkey(iis+7:iis+7)%loptional = (/.TRUE./) ! 8 SURFDENSIT.NEIGE  rsn  Snow density
  ENDIF

  readkey(iis:iie)%member = bdmember

 ENDIF ! lskip_surface

 !
 ! Surface spectral fields
 !
 ! Surface pressure
 ! Surface orography
 !

 iis = iie + 1
 iie = iis + 1

 SELECT CASE(input_source)
  CASE('ifs')
    readkey(iis:iie)%shortname = (/'lnsp','z   '/)
    readkey(iis:iie)%level     = 1
    readkey(iis:iie)%levtype   = 'hybrid'
    ! Define alternative ps and oro
    alt_ps%shortname = 'sp'
    alt_ps%level     = 0
    alt_ps%levtype   = 'surface'
    alt_geo%level    = 0
    alt_geo%levtype  = 'surface'
  CASE('parp')
    readkey(iis:iie)%shortname = (/'sp','h '/)
    readkey(iis:iie)%level     = 0
    readkey(iis:iie)%levtype   = 'surface'
  CASE('hir')
    readkey(iis:iie)%shortname = (/'pres','z   '/)
    readkey(iis:iie)%level     = 0
    readkey(iis:iie)%levtype   = 'heightAboveGround'
  CASE('racmo')
    readkey(iis:iie)%shortname = (/'sp','z '/)
    readkey(iis:iie)%level     = 0
    readkey(iis:iie)%levtype   = 'heightAboveGround'
 END SELECT

 readkey(iis:iie)%nnn       = 1
 readkey(iis:iie)%faname    = (/ &
  'SURFPRESSION    ', &
  'SPECSURFGEOPOTEN'/)

 readkey(iis:iie)%member = bdmember

 IF ( latmkey_only ) readkey(iis:iie)%lwrite = .FALSE.

 !
 ! Save postions of Surface orography and surface pressure
 ! Use it to change forecast length in the end
 !
 ii_ps  = iis
 ii_geo = iie

 !
 ! Copy date and time from the surface pressure field
 ! and fill the fa names
 !

 DO i=1,4

  CALL soft_check_key(readkey(ii_ps),glist(gid)%key,glist(gid)%nkey)
  IF ( readkey(ii_ps)%pos /= -1 ) EXIT

  SELECT CASE(i)
  CASE(1)
   readkey(ii_ps)%tri = 1
  CASE(2)
   readkey(ii_ps)%shortname = alt_ps%shortname
   readkey(ii_ps)%level     = alt_ps%level
   readkey(ii_ps)%levtype   = alt_ps%levtype
  CASE(3)
   readkey(ii_ps)%tri = 0
  END SELECT

 ENDDO

 IF ( readkey(ii_ps)%pos == -1 ) THEN
   WRITE(6,*)'Surface pressure not found in input file'
   CALL abort
 ENDIF
 IF ( latmkey_only ) readkey(ii_ps)%lwrite = .FALSE.


 ! Set output date and time information if not set
 ! in the namelist
 IF ( outkey%date ==-1 ) outkey = readkey(ii_ps)


 ! External boundary conditions

 !
 ! Basic model level fields
 !
 !
 ! Remember that :
 ! nnn = 1 means spectral  field
 ! nnn = 0 means gridpoint field

 IF ( lqgp ) THEN
    nnnq = 0
 ELSE
    nnnq = 1
 ENDIF

 mlevkey(1:4)%shortname = (/'u','v','t','q'/)
 mlevkey(1:4)%nnn       = (/001,001,001,nnnq/)
 mlevkey(1:4)%intpm     = (/000,000,001,001/)
 mlevkey(1:4)%loptional = ( .NOT. ldemand_all_levels )
 mlevkey(1:4)%faname    = (/ &
 'WIND.U.PHYS ', &
 'WIND.V.PHYS ', &
 'TEMPERATURE ', &
 'HUMI.SPECIFI'/)
  
 npar_mlev = 4
 IF ( latmkey_only ) THEN
   mlevkey(1:4)%lwrite    = .FALSE.
   mlevkey(1:2)%loptional = .TRUE.
 ENDIF

 !
 ! Extra scalar fields
 ! Should always be added at the very end !!!!!
 !

 IF ( lnhdyn ) THEN

    !  
    ! Add NH fields
    ! press departure     as pdep, PRESS.DEPART
    ! vertical divergence as vdiv, VERTIC.DIVER
    !

    mlevkey(npar_mlev+1:npar_mlev+2)%shortname = (/'pdep','vdiv'/)
    mlevkey(npar_mlev+1:npar_mlev+2)%nnn       = (/001,001/)
    mlevkey(npar_mlev+1:npar_mlev+2)%intpm     = (/000,000/)
    mlevkey(npar_mlev+1:npar_mlev+2)%loptional = (/.TRUE.,.TRUE./)
    mlevkey(npar_mlev+1:npar_mlev+2)%faname    = (/ &
    'PRESS.DEPART', &
    'VERTIC.DIVER'/)
    IF ( latmkey_only ) mlevkey(npar_mlev+1:npar_mlev+2)%lwrite = .FALSE.
    npar_mlev = npar_mlev + 2

 ENDIF

 !
 ! Extra namelist (atmkey) provided variables
 ! Define if it is a spectral variable by setting nnn
 ! Force it to a given FA name by specifying then %faname in
 ! the namelist
 !

 DO j = 1,max_atmkey

    IF ( atmkey(j)%shortname == '#' .AND. &
         atmkey(j)%pid       == -1        ) CYCLE
    npar_mlev = npar_mlev + 1
    IF ( atmkey(j)%faname == '#' ) THEN
       IF ( lmap2lima ) THEN
          WRITE(ci,'(I3.3)')j
          atmkey(j)%faname='DUMMY'//ci
       ELSE
         WRITE(6,*)'Please give a corresponding fa name for ',atmkey(j)%shortname
         CALL abort
       ENDIF
    ENDIF
    mlevkey(npar_mlev)%faname    = atmkey(j)%faname

    IF ( atmkey(j)%shortname /= '#' )THEN
       mlevkey(npar_mlev)%shortname = atmkey(j)%shortname
       mlevkey(npar_mlev)%pid       = -1
    ELSEIF ( atmkey(j)%pid /= -1 ) THEN
       mlevkey(npar_mlev)%pid       = atmkey(j)%pid
       mlevkey(npar_mlev)%shortname = 'unknown'
    ENDIF

    IF (atmkey(j)%nnn /= -1) THEN
       mlevkey(npar_mlev)%nnn = atmkey(j)%nnn
    ELSE
       mlevkey(npar_mlev)%nnn = 0
    ENDIF
    mlevkey(npar_mlev)%intpm     = atmkey(j)%intpm
    mlevkey(npar_mlev)%loptional = .TRUE.

 ENDDO

 !
 ! Fill readkey with model level fields.
 ! The parameters have to be filled by level
 ! othervise we will get errors in vinterp if
 ! outgeo%nlev < ingeo%nlev
 !

 IF ( nplev > 0 ) THEN
    nlev=MAX(outgeo%nlev,nplev)
    clevtype = 'isobaricInhPa'
 ELSE
    nlev=MAX(outgeo%nlev,glist(gid)%geo%nlev)
    clevtype = 'hybrid'
 ENDIF

 DO j = 1,npar_mlev
    DO i=1,nlev

       iis = iie + 1
       iie = iis
       readkey(iis)%shortname = mlevkey(j)%shortname
       readkey(iis)%pid       = mlevkey(j)%pid      
       readkey(iis)%nnn       = mlevkey(j)%nnn
       readkey(iis)%level     = i
       readkey(iis)%levtype   = TRIM(clevtype)
       readkey(iis)%loptional = mlevkey(j)%loptional
       IF ( i > outgeo%nlev ) THEN
         readkey(iis)%lwrite  = .FALSE.
       ELSE
         readkey(iis)%lwrite  = mlevkey(j)%lwrite
       ENDIF
       readkey(iis)%tri       = readkey(ii_ps)%tri
       readkey(iis)%member    = readkey(ii_ps)%member

       ! Set name if given by user
       IF (mlevkey(j)%faname /= '#') THEN
          WRITE(ci,'(I3.3)')i
          readkey(iis)%faname='S'//ci//TRIM(mlevkey(j)%faname)
       ENDIF

    ENDDO
 ENDDO

 nreadkey = iie

 output_format    = 'FA'
 outgeo%center    = 96
 outgeo%subcenter = 99
 outgeo%process   = 01

 IF ( outgeo%truncx == -1 .OR. outgeo%truncy == -1 ) THEN
    WRITE(6,*)'Truncation not set'
    CALL abort
 ENDIF

 outgeo%arakawa    = 'A'

 ! Set output date and time information if not set
 ! in the namelist
 IF ( outkey%date ==-1 ) outkey = readkey(ii_ps)

 ! Fill all keys
 DO i=1,nreadkey

   readkey(i)%date      = readkey(ii_ps)%date
   readkey(i)%time      = readkey(ii_ps)%time
   readkey(i)%endstep   = readkey(ii_ps)%endstep
   readkey(i)%startstep = readkey(ii_ps)%startstep

   IF ( TRIM(readkey(i)%faname) == '#' ) THEN
      WRITE(6,*)'Missing FANAME for field',i
      WRITE(6,*)'shortname:',readkey(i)%shortname
      CALL abort
   ENDIF

 ENDDO

 !
 ! ECMWF orography may have any timestamp
 ! and several names... Search and 
 ! copy the time information from the file
 !

 readkey(ii_geo)%date    = -1
 readkey(ii_geo)%time    = -1
 readkey(ii_geo)%endstep = -1
 readkey(ii_geo)%tri     = -1
 readkey(ii_geo)%pdtn    = -1
 readkey(ii_geo)%member  = -1

 uid = gid
 IF ( ext_bd_oro ) THEN
   uid = oid
   IF ( bdmember /= -1 ) readkey(ii_geo)%member = 0
 ENDIF

 DO i=1,2

  CALL soft_check_key(readkey(ii_geo),glist(uid)%key,glist(uid)%nkey)
  IF ( readkey(ii_geo)%pos /= -1 ) EXIT

  SELECT CASE(i)
  CASE(1)
   readkey(ii_geo)%level     = alt_geo%level
   readkey(ii_geo)%levtype   = alt_geo%levtype
  END SELECT

 ENDDO

 IF ( readkey(ii_geo)%pos == -1 ) THEN
   WRITE(6,*)'Orography not found in input file'
   CALL abort
 ENDIF
 IF ( latmkey_only ) readkey(ii_geo)%lwrite = .FALSE.

 IF ( luse_any_sfc_time ) THEN
    !
    ! Copy the time stamp for all surface fields
    ! from the input file. The indicatorOfUnitOfTimeRange may differ 
    ! depending on if you start from an anlysis or forecast, thus we need to 
    ! check this here
    !
    DO i=npar_surf_clim+1,ii_ps-1
      IF ( readkey(i)%shortname /= '#' ) THEN
       readkey(i)%date    = -1
       readkey(i)%time    = -1
       readkey(i)%endstep = -1
       CALL soft_check_key(readkey(i),glist(gid)%key,glist(gid)%nkey,.FALSE.)
       IF ( readkey(i)%pos == -1 ) THEN
         readkey(i)%tri = MERGE(0, 1, readkey(i)%tri == 0)
         CALL soft_check_key(readkey(i),glist(gid)%key,glist(gid)%nkey,.TRUE.)
       ENDIF
       CALL print_grib_api_key('Copy timestap for:',readkey(i))
      ENDIF
    ENDDO
 ENDIF

 RETURN

END SUBROUTINE setup_harm_intp
