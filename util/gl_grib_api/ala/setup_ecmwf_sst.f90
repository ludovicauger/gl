SUBROUTINE setup_ecmwf_sst(nreadkey,climgeo)

 ! Setup the namelist for interpolation of ECMWF SST and SIC with Land Sea Mask
 !
 ! Copy of setup_ecmwf:
 ! Setup the namelist for ALADIN LBC coupling with ECMWF
 ! 
 ! Ulf Andrae, SMHI, 2006
 !

 USE glkind, ONLY: jpim,jprb
 USE typez
 USE namelist_control
 USE grib_api_list, ONLY : glist,nhead,soft_check_key

 IMPLICIT NONE

 ! Input/output 

 INTEGER(KIND=jpim),        INTENT(  OUT) :: nreadkey
 TYPE(geometry), INTENT(  IN ) :: climgeo


 ! Local

 INTEGER(KIND=jpim), PARAMETER :: klun = 23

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
 !   ALADIN                        ECMWF              DESCRIPTION
 ! 
 ! 1 -                             031                Sea Ice Concentration
 ! 2 -                             0'v' (K)            SST
 ! 3 -                             235 (K)            Surface temperature
 !

 iis = 1
 iie = 3
 gid = nhead

 readkey(iis:iie)%shortname = (/'ci ','sst','skt'/)
 readkey(iis:iie)%levtype   = 'surface'
 readkey(iis:iie)%level     = 000
 readkey(iis:iie)%nnn       = 000
 readkey(iis:iie)%faname = (/ &
  'SURFSEA.ICECONC',&
  'SURFSEA.TEMPERA',&
  'SURFTEMPERATURE'/)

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
 ENDDO

 ! Print a list 
 IF (printlev > 1 ) CALL print_allkeys(readkey,nreadkey)

 RETURN

END SUBROUTINE setup_ecmwf_sst
