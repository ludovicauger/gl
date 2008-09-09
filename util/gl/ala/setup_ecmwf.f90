SUBROUTINE setup_ecmwf(nreadkey,npar_surf_clim,npar_surf,npar_mlev,climgeo)

 ! 
 ! Setup the namelist for ALADIN LBC coupling with ECMWF
 ! 
 ! Ulf Andrae, SMHI, 2006
 !

 USE types
 USE namelist_control
 USE griblist, ONLY : check_geo,glist,print_allkeys,soft_check_key

 IMPLICIT NONE

 ! Input 

 INTEGER,        INTENT(INOUT) :: npar_surf_clim
 INTEGER,        INTENT(INOUT) :: npar_surf
 INTEGER,        INTENT(INOUT) :: npar_mlev
 INTEGER,        INTENT(  OUT) :: nreadkey
 TYPE(geometry), INTENT(  IN ) :: climgeo


 ! Local

 INTEGER, PARAMETER :: klun = 23

 INTEGER :: i,j,iis,iie,iret,knrec,nlev,ii_geo

 CHARACTER(LEN=03) :: ci = ''

 !--------------------------------------------------------------------------------


 ! Setup parameters to be read

 nlev        = outgeo%nlev
 outgeo      = climgeo
 outgeo%nlev = nlev

 IF (outgeo%nlev <= 0 ) THEN
    
    ! Copy the levels on the input file

    outgeo%nlev = glist%geo%nlev

    afull(1:outgeo%nlev)   = glist%afull
    bfull(1:outgeo%nlev)   = glist%bfull
    ahalf(1:outgeo%nlev+1) = glist%ahalf
    bhalf(1:outgeo%nlev+1) = glist%bhalf

 ENDIF

 ! Use the levels from the namelist
    
 IF (SUM(ahalf)< 1.e-6 .OR. SUM(afull)< 1.e-6  ) THEN

    IF (SUM(ahalf)< 1.e-6 .AND.          &
        SUM(bhalf)< 1.e-6  ) THEN
       ahalf(outgeo%nlev+1) = 0.
       bhalf(outgeo%nlev+1) = 1.
   
       DO i=outgeo%nlev,1,-1
          ahalf(i) = 2. * afull(i) - ahalf(i+1)
          bhalf(i) = 2. * bfull(i) - bhalf(i+1)
       ENDDO
   
       ahalf = MAX(0.,ahalf)
       bhalf = MAX(0.,bhalf)
                                                    
    ELSEIF (SUM(afull)< 1.e-6 .AND.          &
            SUM(bfull)< 1.e-6  ) THEN
   
       DO i=outgeo%nlev,1,-1
          afull(i) = 0.5 * SUM(ahalf(i:i+1))
          bfull(i) = 0.5 * SUM(bhalf(i:i+1))
       ENDDO
   
       afull = MAX(0.,afull)
       bfull = MAX(0.,bfull)
   
    ELSE
       WRITE(6,*)'NO A or B given in namelist'
       CALL ABORT
    ENDIF
 ENDIF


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
 !18 SURFAEROS.SEA   >001:251-00000-105@   1011500+000 000 Surface aerosol sea           
 !10 SURFIND.VEG.DOMI 231   Index of vegetation
 !11 SURFIND.FOLIAIRE 232   Leaf Area Index
 !12 SURFPROP.ARGILE  225   Percentage of clay within soil
 !13 SURFPROP.SABLE   226   Percentage of sand within soil
 !14 SURFRESI.STO.MIN 234   Stomatal minium resistance
 !15 SURFGZ0.THERM    239   Thermal roughness length
 !16 SURFALBEDO.SOLNU 229   Albedo for bare ground
 !17 SURFALBEDO.VEG   230   Albedo for vegetation
 !18 SURFAEROS.SEA   >001:251-00000-105@   1011500+000 000 Surface aerosol sea           
 !19 SURFAEROS.LAND  >001:252-00000-105@   1011500+000 000 Surface aerosol land          
 !20 SURFAEROS.SOOT  >001:253-00000-105@   1011500+000 000 Surface aerosol soot?         
 !21 SURFAEROS.DESERT>001:254-00000-105@   1011500+000 000 Surface aerosol desert        
 !22 SURFA.OF.OZONE  >001:248-00000-105@   1011500+000 000 SURFA OZONE                   
 !23 SURFB.OF.OZONE  >001:249-00000-105@   1011500+000 000 SURFB OZONE                   
 !24 SURFC.OF.OZONE  >001:250-00000-105@   1011500+000 000 SURFC OZONE     
 
 npar_surf_clim = 24

 iis = 1
 iie = npar_surf_clim 

 readkey(iis:iie)%ppp = (/083,084,235,237,221,222,220,081,087,231,232,225,226,234,239,229,230,251,252,253,254,248,249,250/)
 readkey(iis:iie)%lll = 000
 readkey(iis:iie)%ttt = 105
 readkey(iis:iie)%nnn = 000
 readkey(iis:iie)%ggg = 001
 readkey(iis:iie)%pos = -99


 !
 ! Surface gridpoint fields to be read from a previous 
 ! forecast or ECMWF
 !
 !   ALADIN                        ECMWF              DESCRIPTION
 ! 
 ! 1 -                             034 (K)            SST
 ! 2 SURFTEMPERATURE  (K)          235 (K)            Surface temperature 
 ! 3 SURFRESERV.EAU   (kg/m2)      039 (m3/m3)        Surface soil wetness
 ! 4 PROFTEMPERATURE  (K)          170 (K)            Deep soil temperature
 ! 5 PROFRESERV.EAU   (kg/m2)      040 (m3/m3)        Deep soil wetness
 ! 6 SURFRESERV.INTER (kg/m2)      198 (kg/m2)        Interception content
 ! 7 SURFRESERV.NEIGE (kg/m2)      141 (kg/m2)        Snow depth
 ! 8 SURFALBEDO NEIGE              032                Snow albedo
 ! 9 SURFDENSIT.NEIGE              033 (kg/m3)        Snow density
 !

 !
 ! The following are set constant in ec2ald.f90
 !
 !10 SURFRESERV.GLACE (kg/m2)      193 (m3/m3)        Frozen superficial soil wetness 
 !11 PROFRESERV.GLACE (kg/m2)      193 (m3/m3)        Frozen deep soil wetness
 !12 SURFRES.EVAPOTRA              240                Resistance to evapotranspiration
 !
 ! NEW for improved soil moisture
 ! 13 NO_ALADIN_NAME               041                Soil water level 3
 ! 14 NO_ALADIN_NAME               042                Soil water level 4
 ! 15 NO_ALADIN_NAME               139                Soil temp level 1
 ! 16 NO_ALADIN_NAME               183                Soil temp level 3
 ! 17 NO_ALADIN_NAME               236                Soil temp level 4



 npar_surf = 17

 iis = iie + 1
 iie = iis + npar_surf - 1

 readkey(iis:iie)%ppp = (/034,235,039,170,040,198,141,032,033,193,193,240,041,042,139,183,236/)
 readkey(iis:iie)%lll = (/000,000,000,007,007,000,000,000,000,000,999,000,028,100,000,028,100/)
 readkey(iis:iie)%ttt = (/001,001,112,112,112,001,001,001,001,105,105,105,112,112,112,112,112/)
 readkey(iis:iie)%ggg = (/128,128,128,128,128,128,128,128,128,001,001,001,128,128,128,128,128/)
 readkey(iis:iie)%nnn = 000

 

 !
 ! Surface spectral fields
 !
 ! Surface pressure
 ! Surface orography
 !

 iis = iie + 1
 iie = iis + 1

 readkey(iis:iie)%ppp = (/152,mars_oro_param(1)/)
 readkey(iis:iie)%lll = (/001,mars_oro_param(2)/)
 readkey(iis:iie)%ttt = (/109,mars_oro_param(3)/)
 readkey(iis:iie)%nnn = (/001,001/)
 readkey(iis:iie)%ggg = (/128,128/)

 !
 ! Save positions of Surface orography
 ! Use it to change forecast length in the end
 !

 ii_geo = iie

 ! External boundary conditions

 !
 ! Basic model level fields
 !
 !
 ! Remember that :
 ! nnn = 1 means spectral  field
 ! nnn = 0 means gridpoint field

 !
 ! 131 U
 ! 132 V
 ! 130 T
 ! 133 q
 ! 

 mlevkey(1:4)%ppp   = (/131,132,130,133/)
 mlevkey(1:4)%nnn   = (/001,001,001,001/)
 mlevkey(1:4)%intpm = (/000,000,001,001/)
 npar_mlev = 4

 !
 ! Extra scalar fields
 ! Should always be added at the very end !!!!!
 !

 IF ( lnhdyn ) THEN

    ! NH
    ! 212 press departure
    ! 213 vertical divergence
    !

    mlevkey(npar_mlev+1:npar_mlev+2)%ppp   = (/212,213/)
    mlevkey(npar_mlev+1:npar_mlev+2)%nnn   = (/001,001/)
    mlevkey(npar_mlev+1:npar_mlev+2)%intpm = (/000,000/)
    npar_mlev = npar_mlev + 2

 ENDIF


 !
 ! Extra namelist (atmkey) provided variables
 ! Define if it is a spectral variable by setting nnn
 ! Force it to a given FA name by specifying then %name in
 ! the namelist
 !

 DO j = 1,max_atmkey

    IF ( atmkey(j)%ppp == -1) CYCLE
    npar_mlev = npar_mlev + 1

    mlevkey(npar_mlev)%ppp    = atmkey(j)%ppp
    IF (atmkey(j)%nnn /= -1) THEN
       mlevkey(npar_mlev)%nnn = atmkey(j)%nnn
    ELSE
       mlevkey(npar_mlev)%nnn = 0
    ENDIF
    mlevkey(npar_mlev)%intpm  = atmkey(j)%intpm
    mlevkey(npar_mlev)%name   = atmkey(j)%name

 ENDDO

 !
 ! Fill readkey with model level fields.
 ! The parameters have to be filled by level
 ! othervise we will get errors in vinterp if
 ! outgeo%nlev < ingeo%nlev
 !

 DO i=1,MAX(outgeo%nlev,glist%geo%nlev)
    DO j = 1,npar_mlev

       iis = iie + 1
       iie = iis
       readkey(iis)%ppp = mlevkey(j)%ppp
       readkey(iis)%nnn = mlevkey(j)%nnn
       readkey(iis)%lll = i
       readkey(iis)%ttt = 109
       readkey(iis)%ggg = 128

       ! Set name if given by user
       IF (mlevkey(j)%name /= '#') THEN
          WRITE(ci,'(I3.3)')i
          readkey(iis)%name = 'S'//ci//TRIM(mlevkey(j)%name)
       ENDIF

    ENDDO
 ENDDO

 nreadkey = iie

 output_format    = 'FA'
 order            = 1
 outgeo%center    = 96
 outgeo%subcenter = 99
 outgeo%process   = 01

 IF ( outgeo%truncx == -1 .OR. outgeo%truncy == -1 ) THEN
    WRITE(6,*)'Truncation not set'
    CALL abort
 ENDIF

 outgeo%arakawa    = 'A'

 !
 ! Copy date and time from the input file
 !

 DO i=1,nreadkey
   readkey(i)%yy = glist%key(2)%yy
   readkey(i)%mm = glist%key(2)%mm
   readkey(i)%dd = glist%key(2)%dd
   readkey(i)%hh = glist%key(2)%hh
   readkey(i)%mn = glist%key(2)%mn
   readkey(i)%ff = glist%key(2)%ff
   readkey(i)%f0 = glist%key(2)%f0
 ENDDO

 !
 ! ECMWF orography may have any timestamp
 ! Copy the time information from the file
 !

 CALL soft_check_key(readkey(ii_geo),glist%key,glist%nkey)

 ! Print a list 
 IF (printlev > 1 ) CALL print_allkeys(readkey,nreadkey)

 RETURN

END SUBROUTINE setup_ecmwf
