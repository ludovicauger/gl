SUBROUTINE setup_ecmwf_sst(nreadkey,climgeo,ii_geo)

 ! Setup the namelist for interpolation of ECMWF SST and SIC with Land Sea Mask
 !
 ! Copy of setup_ecmwf:
 ! Setup the namelist for ALADIN LBC coupling with ECMWF
 ! 
 ! Ulf Andrae, SMHI, 2006
 !

 USE types
 USE namelist_control
 USE griblist, ONLY : check_geo,glist,print_allkeys,soft_check_key

 IMPLICIT NONE

 ! Input 

 INTEGER,        INTENT(  OUT) :: nreadkey, ii_geo
 TYPE(geometry), INTENT(  IN ) :: climgeo


 ! Local

 INTEGER, PARAMETER :: klun = 23

 INTEGER :: i,j,iis,iie,iret,knrec,nlev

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
 ! Surface gridpoint fields to be read from a previous 
 ! forecast or ECMWF
 !
 !   ALADIN                        ECMWF              DESCRIPTION
 ! 
 ! 1 -                             031                Sea Ice Concentration
 ! 2 -                             034 (K)            SST
 ! 3 -                             172                Land Sea Mask
 !

 iis = 1
 iie = 3

 readkey(iis:iie)%ppp = (/031,034,172/)
 readkey(iis:iie)%lll = (/000,000,000/)
 readkey(iis:iie)%ttt = (/001,001,001/)
 readkey(iis:iie)%ggg = (/128,128,128/)
 ! Remember that :
 ! nnn = 1 means spectral  field
 ! nnn = 0 means gridpoint field
 readkey(1:iie)%nnn = 000

 !
 ! Save postions of Surface orography
 ! Use it to change forecast length in the end
 !

 ii_geo = iie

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

END SUBROUTINE setup_ecmwf_sst
