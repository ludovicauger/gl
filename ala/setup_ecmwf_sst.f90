SUBROUTINE setup_ecmwf_sst(nreadkey,climgeo)

 ! Setup the namelist for interpolation of ECMWF SST and SIC with Land Sea Mask
 !
 ! Copy of setup_ecmwf:
 ! Setup the namelist for ALADIN LBC coupling with ECMWF or RACMO
 ! 
 ! Ulf Andrae, SMHI, 2006
 ! Jisk Attema, KNMI, 2012 Add RACMO as possible host model
 !

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : geometry
 USE namelist_control, ONLY : input_source,order,outgeo,output_format, &
                              printlev,readkey
 USE grib_api_list,    ONLY : glist,nhead,soft_check_key,print_allkeys

 IMPLICIT NONE

 ! Input/output 

 INTEGER(KIND=jpim),        INTENT(  OUT) :: nreadkey
 TYPE(geometry), INTENT(  IN ) :: climgeo


 ! Local

 INTEGER(KIND=jpim) :: i,iis,iie,gid

 !--------------------------------------------------------------------------------


 ! Setup parameters to be read

 outgeo         = climgeo
 outgeo%nlev    = 1
 outgeo%arakawa = 'A'

 !
 ! Surface gridpoint fields to be read from a previous 
 ! forecast or ECMWF
 !
 !   ALADIN     RACMO              ECMWF              DESCRIPTION
 ! 
 ! 1 -          81-105-0           xxx                LSM
 ! 2 -          91-102-0           031                Sea Ice Concentration
 ! 3 -          11-102-0           0'v' (K)           SST
 ! 4 -          11-105-0           235 (K)            Surface temperature
 !

 iis = 1
 iie = 4
 gid = nhead

 SELECT CASE(TRIM(input_source))
  CASE('ifs')
     WRITE(6,*)'This is the ECMWF SST converter'
     readkey(iis:iie)%shortname = (/'lsm','ci ','sst','skt'/)
     readkey(iis:iie)%levtype   = 'surface'
     readkey(iis:iie)%level     = 0
     readkey(iis:iie)%nnn       = 0
     readkey(iis:iie)%tri       = 1
     readkey(iis:iie)%loptional = (/.TRUE.,.FALSE.,.FALSE.,.FALSE./)
     readkey(iis:iie)%lwrite    = (/.FALSE.,.TRUE.,.TRUE.,.TRUE./)
  CASE('racmo')
     WRITE(6,*)'This is the RACMO SST converter'
     readkey(iis:iie)%shortname = (/'lsm','ci ','sst','skt'/)
     readkey(iis:iie)%levtype   = (/'heightAboveGround',&
                                    'meanSea          ',&
                                    'meanSea          ',&
                                    'heightAboveGround' /)
     readkey(iis:iie)%level     = 0
     readkey(iis:iie)%nnn       = 0
     readkey(iis:iie)%loptional = (/.FALSE.,.FALSE.,.FALSE.,.FALSE./)
     readkey(iis:iie)%lwrite    = (/.TRUE.,.TRUE.,.TRUE.,.TRUE./)
  CASE DEFAULT
     WRITE(6,*)'This is the default SST converter'
     readkey(iis:iie)%shortname = (/'lsm','ci ','sst','skt'/)
     readkey(iis:iie)%levtype   = 'surface'
     readkey(iis:iie)%level     = 0
     readkey(iis:iie)%nnn       = 0
     readkey(iis:iie)%tri       = 0
 END SELECT
 readkey(iis:iie)%faname = (/ &
  'SFX.FRAC_SEA    ',&
  'SURFSEA.ICECONC ',&
  'SURFSEA.TEMPERA ',&
  'SURFTEMPERATURE '/)

 nreadkey = iie

 output_format    = 'FA'
 order            = 1

 IF ( outgeo%truncx == -1 .OR. outgeo%truncy == -1 ) THEN
    WRITE(6,*)'Truncation not set'
    CALL abort
 ENDIF

 ! Copy the time information from the file
 DO i=1,nreadkey
    CALL soft_check_key(readkey(i),glist(gid)%key,glist(gid)%nkey)
    IF ( readkey(i)%pos <= 0 ) THEN
      readkey(i)%tri = 0
      CALL soft_check_key(readkey(i),glist(gid)%key,glist(gid)%nkey,.TRUE.)
    ENDIF
 ENDDO

 ! Print a list 
 IF (printlev > 1 ) CALL print_allkeys(nreadkey, readkey)

 RETURN

END SUBROUTINE setup_ecmwf_sst
