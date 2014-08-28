SUBROUTINE output_2_musc_atm_ascii( &
           allfld,    &
           nreadkey,  &
           outfile)
 
 !
 ! Output to MUSC_FORCING
 !
 ! Ulf Andrae, 2011, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,trans
 USE namelist_control, ONLY : readkey,outgeo,printlev,gplat,gplon
 USE grib_api_list,    ONLY : glist
 USE fa_and_grib,      ONLY : find_grb
 USE interpol,         ONLY : lat,lon,clear_interpol,setup_interpol

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),   INTENT(INOUT) :: outfile
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim),PARAMETER  :: ounit = 31
 INTEGER(KIND=jpim) :: i
 
 ! ----------------------------------------------------------------

 !        
 ! Create an ascii file
 !
 CALL print_geo(outgeo)

 OPEN(ounit,FILE=outfile)

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 WRITE(ounit,*)'DATE'
 WRITE(ounit,*)readkey(1)%date
 WRITE(ounit,*)'TIME'
 WRITE(ounit,*)readkey(1)%time
 WRITE(ounit,*)'ENDSTEP'
 WRITE(ounit,*)readkey(1)%endstep

 WRITE(ounit,*)'GRIDTYPE'
 WRITE(ounit,*)'MUSC'
 WRITE(ounit,*)'LON'
 WRITE(ounit,*)outgeo%west
 WRITE(ounit,*)'LAT'
 WRITE(ounit,*)outgeo%south
 WRITE(ounit,*)'DLON'
 WRITE(ounit,*)outgeo%dlon
 WRITE(ounit,*)'DLAT'
 WRITE(ounit,*)outgeo%dlat

 WRITE(ounit,*)'NLON'
 WRITE(ounit,*)outgeo%nlon
 WRITE(ounit,*)'NLAT'
 WRITE(ounit,*)1
 WRITE(ounit,*)'NLEV'
 WRITE(ounit,*)outgeo%nlev
 WRITE(ounit,*)'AHALF'
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist(1)%ahalf(i)
 ENDDO
 WRITE(ounit,*)'BHALF'
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist(1)%bhalf(i)
 ENDDO
 DO i=1,nreadkey
   IF ( .NOT. readkey(i)%lwrite ) CYCLE 
   WRITE(ounit,'(1X,A16)')readkey(i)%faname
   WRITE(ounit,*)allfld(1,1,i), readkey(i)%nnn
 ENDDO

 CLOSE(ounit)

 CALL clear_interpol

 RETURN

END SUBROUTINE output_2_musc_atm_ascii
