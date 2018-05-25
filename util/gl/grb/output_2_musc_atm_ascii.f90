SUBROUTINE output_2_musc_atm_ascii( &
           allfld,    &
           nreadkey,  &
           outfile)
 
 !
 ! Output to MUSC_FORCING
 !
 ! Ulf Andrae, 2011-2017, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : geometry,gribkey,trans
 USE namelist_control, ONLY : readkey,outgeo,printlev,gplat,gplon
 USE griblist,         ONLY : glist,print_geo
 USE fa_and_grib,      ONLY : find_grb
 USE lfi_header

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),   INTENT(INOUT) :: outfile
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim),PARAMETER  :: ounit = 31
 INTEGER(KIND=jpim) :: i,j,k,l
 CHARACTER(LEN=15) :: cdum
 CHARACTER(LEN=40) :: cdesc
 CHARACTER(LEN=2) :: cc = 'ZZ'

 INTEGER :: nr_pts_active
 
 ! ----------------------------------------------------------------

 !        
 ! Create an ascii file
 !
 CALL print_geo(outgeo)

 OPEN(ounit,FILE=outfile)

 IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

 WRITE(ounit,1)'YY',cc
 WRITE(ounit,*)readkey(1)%yy
 WRITE(ounit,1)'DD',cc
 WRITE(ounit,*)readkey(1)%dd
 WRITE(ounit,1)'MM',cc
 WRITE(ounit,*)readkey(1)%mm
 WRITE(ounit,1)'HH',cc
 WRITE(ounit,*)readkey(1)%hh
 WRITE(ounit,1)'FF',cc
 WRITE(ounit,*)readkey(1)%ff

 WRITE(ounit,1)'PROJECTION',cc
 WRITE(ounit,*)-1
 WRITE(ounit,1)'LON',cc
 WRITE(ounit,*)outgeo%west
 WRITE(ounit,1)'LAT',cc
 WRITE(ounit,*)outgeo%south
 WRITE(ounit,1)'DLON',cc
 WRITE(ounit,*)outgeo%dlon
 WRITE(ounit,1)'DLAT',cc
 WRITE(ounit,*)outgeo%dlat

 WRITE(ounit,1)'NLON',cc
 WRITE(ounit,*)outgeo%nlon
 WRITE(ounit,1)'NLAT',cc
 WRITE(ounit,*)1
 WRITE(ounit,1)'NLEV',cc
 WRITE(ounit,*)outgeo%nlev
 WRITE(ounit,1)'AHALF',cc
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist%ahalf(i)
 ENDDO
 WRITE(ounit,1)'BHALF',cc
 DO i=1,outgeo%nlev+1
    WRITE(ounit,*)glist%bhalf(i)
 ENDDO

 ! Write regular fields
 l = 0
 DO i=1,nreadkey
   IF ( .NOT. readkey(i)%lwrite ) CYCLE 

   cc = 'ZZ'
   IF ( lfih%nc > 0 ) THEN
     k=-1
     DO j=1,lfih%nc
      IF ( TRIM(readkey(i)%name(5:)) == TRIM(lfih%conf(j)%txt)) THEN
       k=j
       EXIT
      ENDIF
     ENDDO
     IF ( k == -1 ) THEN 
       WRITE(6,*)'No match found for ',TRIM(readkey(i)%name)
       CALL ABORT
     ENDIF
     cc = TRIM(lfih%conf(k)%com)
   ENDIF
   
   WRITE(ounit,1)readkey(i)%name,cc
   WRITE(ounit,*)allfld(1,1,i), readkey(i)%nnn
 ENDDO

 IF ( lfih%nc > 0 ) THEN

  !
  ! Modify the number of points information
  !

  CALL get_lfih_ind('DIM_FULL',i)
  lfih%conf(i)%val=outgeo%nlon*outgeo%nlat
  CALL get_lfih_ind('IMAX',i)
  lfih%conf(i)%val=outgeo%nlon
  CALL get_lfih_ind('JMAX',i)
  lfih%conf(i)%val=outgeo%nlat

  DO j=1,ntiles
   cdum = 'DIM_'//TRIM(tiles(j))
   CALL get_lfih_ind(cdum,i)
   IF ( i > 0) THEN
    cdum = 'FRAC_'//TRIM(tiles(j))
    lfih%conf(i)%val = &
    nr_pts_active(cdum,1,1,nreadkey,allfld,-1.0_jprb) * outgeo%nlat
   ENDIF
  ENDDO

  !
  ! Write surfex information if available
  !
  WRITE(ounit,1)'SURFEX_CONFIG','ZZ'
  WRITE(ounit,*)lfih%nc

  DO i=1,lfih%nc

    WRITE(ounit,*)TRIM(lfih%conf(i)%txt)
    WRITE(ounit,*)TRIM(lfih%conf(i)%com),SIZE(lfih%conf(i)%val)

    SELECT CASE(TRIM(lfih%conf(i)%com))
     CASE('C0')
      DO j=1,SIZE(lfih%conf(i)%val)
         cdesc(j:j)=CHAR(lfih%conf(i)%val(j))
      ENDDO
      IF ( LEN(TRIM(cdesc)) == 0 ) cdesc = 'UNDEF'
      WRITE(ounit,*)TRIM(cdesc)
     CASE DEFAULT
      WRITE(ounit,*)lfih%conf(i)%val
     END SELECT 
  ENDDO

  CALL clear_lfi_header

 ENDIF

 CLOSE(ounit)

 1 FORMAT(1X,A16,1X,A2)

 RETURN

END SUBROUTINE output_2_musc_atm_ascii
