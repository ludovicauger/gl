SUBROUTINE output_2_lfi(fid,outkey,nreadkey,outfile,allfld)
 
 !
 ! Output to LFI file aimed for SURFEX
 !
 ! Ulf Andrae, 2011, SMHI
 !


 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE namelist_control, ONLY : outgeo,readkey,printlev,&
                              output_format,rmisval
 USE grib_api_list,    ONLY : glist,print_grib_api_key
 USE fa_and_grib,      ONLY : find_grb,trans
 USE lfi_header,       ONLY : lfilog,lfih,clear_lfi_header
 USE cadre,            ONLY : xundef

 IMPLICIT NONE

 ! Input

 ! Input
 INTEGER(KIND=jpim),          INTENT(INOUT) :: fid,nreadkey
 TYPE(grib_api_key),          INTENT(INOUT) :: outkey
 CHARACTER(LEN=*),            INTENT(INOUT) :: outfile
 REAL(KIND=jprb),             INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local

 INTEGER(KIND=jpim) :: j,jjc,iret,ngpout,ilenc,&
                       inature,itown,isea,iwater

 REAL(KIND=8), ALLOCATABLE :: fld(:,:)

 LOGICAL :: lmusc = .FALSE.

 TYPE(trans)        :: t
 TYPE(grib_api_key) :: key
 
 INTEGER,external :: nr_pts_active

 ! ----------------------------------------------------------------

 IF (printlev > 0 ) THEN
    WRITE(6,*)
    WRITE(6,*)' Start output '
    WRITE(6,*)
 ENDIF 

 !
 ! Find the number of active points for each tile
 ! We need to check on both T2M and FRAC to cover both
 ! the first guess and the PGD file case
 !

 inature = nr_pts_active('FRAC_NATURE',outgeo%nlon,outgeo%nlat,nreadkey,allfld,0.0_jprb)
 IF ( inature < 0) &
 inature = nr_pts_active('T2M_ISBA',outgeo%nlon,outgeo%nlat,nreadkey,allfld,rmisval)
 itown = nr_pts_active('FRAC_TOWN',outgeo%nlon,outgeo%nlat,nreadkey,allfld,0.0_jprb)
 IF ( itown < 0) &
 itown   = nr_pts_active('T2M_TEB' ,outgeo%nlon,outgeo%nlat,nreadkey,allfld,rmisval)
 isea = nr_pts_active('FRAC_SEA',outgeo%nlon,outgeo%nlat,nreadkey,allfld,0.0_jprb)
 IF ( isea < 0) &
 isea    = nr_pts_active('T2M_SEA' ,outgeo%nlon,outgeo%nlat,nreadkey,allfld,rmisval)
 iwater = nr_pts_active('FRAC_WATER',outgeo%nlon,outgeo%nlat,nreadkey,allfld,0.0_jprb)
 IF ( iwater < 0) &
 iwater  = nr_pts_active('T2M_WAT' ,outgeo%nlon,outgeo%nlat,nreadkey,allfld,rmisval)

 !
 ! MUSC settings
 !
 IF ( TRIM(output_format) == 'MUSC_FORCING_LFI' ) THEN
   outgeo%nlon   = 1
   outgeo%nlat   = 4
   lmusc = .TRUE.
   inature = inature * outgeo%nlat
   itown   = itown   * outgeo%nlat
   isea    = isea    * outgeo%nlat
   iwater  = iwater  * outgeo%nlat
 ELSE 
   lmusc = .FALSE.
 ENDIF

 !
 ! Find out which date to use
 !

 IF ( outkey%date /=-1 ) THEN
    ! Copy date and time information from the namelist
    key = outkey
 ELSE
    ! Find the first appropriate non ASIMOF field
    j = 1
    DO WHILE ( glist(fid)%key(j)%pid == 254 ) 
      j = j + 1
    ENDDO
    key = glist(fid)%key(j)
 ENDIF

 !        
 ! Create a LFI file
 !

 CALL makelfi(outfile,outgeo,&
              inature,isea,itown,iwater)

 ALLOCATE(fld(0:outgeo%nlon+1,0:outgeo%nlat+1))

 ngpout = SIZE(fld)
 fld = rmisval

 !
 ! Loop over all fields
 !

 DO j=1,nreadkey

    IF ( .NOT. readkey(j)%lwrite ) CYCLE

    !
    ! Check the lfi name
    !
    IF (readkey(j)%faname == '#' ) THEN
       CALL find_grb(readkey(j),t,-1)
          IF ( t%pid == -1 ) THEN
          CALL print_grib_api_key('No translation found for:',readkey(j))
          CALL abort
       ENDIF 
    ENDIF

    !
    ! Get the comment for this field
    !
    CALL get_lfih_ind(readkey(j)%faname,jjc)
    ilenc = LEN(TRIM(lfih%conf(jjc)%com))

    !
    ! Copy field and set lfi missing value
    !
    IF ( lmusc ) THEN
      fld(1:outgeo%nlon,1:outgeo%nlat) = allfld(1,1,j)
    ELSE
      fld(1:outgeo%nlon,1:outgeo%nlat) = allfld(:,:,j)
    ENDIF
    WHERE(ABS(fld-rmisval)<1.e-4_jprb) fld = xundef

    ! Write to file
    CALL FM_WRIT(TRIM(outfile),readkey(j)%faname, &
    lfilog,ngpout,fld,0,ilenc,lfih%conf(jjc)%com,iret)

 ENDDO

 ! Close lfi file
 CALL FMCLOS(TRIM(outfile),'KEEP',lfilog,IRET)


 ! Clear memory
 DEALLOCATE(fld)

 CALL clear_lfi_header

 RETURN

END SUBROUTINE output_2_lfi
