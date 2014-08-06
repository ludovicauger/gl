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
 USE typez,            ONLY : geometry,gribkey,trans
 USE namelist_control, ONLY : readkey,outgeo,printlev,gplat,gplon
 USE griblist,         ONLY : do_set_ksec,glist,soft_check_key,print_geo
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

 WRITE(ounit,*)'YY'
 WRITE(ounit,*)readkey(1)%yy
 WRITE(ounit,*)'DD'
 WRITE(ounit,*)readkey(1)%dd
 WRITE(ounit,*)'MM'
 WRITE(ounit,*)readkey(1)%mm
 WRITE(ounit,*)'HH'
 WRITE(ounit,*)readkey(1)%hh
 WRITE(ounit,*)'FF'
 WRITE(ounit,*)readkey(1)%ff

 WRITE(ounit,*)'PROJECTION'
 WRITE(ounit,*)-1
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
    WRITE(ounit,*)glist%ahalf(i)
 ENDDO
 WRITE(ounit,*)'BHALF'
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist%bhalf(i)
 ENDDO
 DO i=1,nreadkey
   IF ( .NOT. readkey(i)%lwrite ) CYCLE 
   WRITE(ounit,'(1XA16)')readkey(i)%name
   WRITE(ounit,*)allfld(1,1,i), readkey(i)%nnn
 ENDDO

 CLOSE(ounit)

 CALL clear_interpol

 RETURN

END SUBROUTINE output_2_musc_atm_ascii
