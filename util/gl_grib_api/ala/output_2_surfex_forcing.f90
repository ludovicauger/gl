SUBROUTINE output_2_surfex_forcing( nreadkey,      &
                                    allfld)

 !
 ! Output to Surfex forcing. First part assigns memory variables
 !
 ! Trygve Aspelien met.no
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE namelist_control, ONLY : readkey,printlev,pppkey,outgeo
 USE grib_api_list,    ONLY : glist,nhead
 USE surfex_forcing,   ONLY : forcing_key,sfx_t_ind,sfxdim,sfxvar, &
                              set_surfex_const_forc, &
                              make_surfex_compatible,set_surfex_forc_z0

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 INTEGER :: i,j
 LOGICAL :: lfound


 forcing_key = glist(nhead)%key(2)

 do i=1,sfxdim
  lfound = .FALSE.
  do j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if ((readkey(j)%pid     == pppkey(i)%pid     ) .and. &
         (readkey(j)%levtype == pppkey(i)%levtype ) .and. &
         (readkey(j)%tri     == pppkey(i)%tri     )) then
         if ( pppkey(i)%level == -1 ) then
           pppkey(i)%level = outgeo%nlev
         endif
         if (readkey(j)%level == pppkey(i)%level ) then
           if (printlev > 0 ) write(*,*) 'Found: ',trim(sfxvar(i)), &
             pppkey(i)%pid,pppkey(i)%levtype,pppkey(i)%level,pppkey(i)%tri
           call make_surfex_compatible(i,outgeo%nlon,outgeo%nlat,allfld(:,:,j))
           lfound = .TRUE.
         endif
     endif
   endif
  enddo
  if (.not.lfound) write(*,*) 'Missing: ',trim(sfxvar(i)), &
    pppkey(i)%pid,pppkey(i)%levtype,pppkey(i)%level,pppkey(i)%tri
 enddo

 ! Z0 is sfxdim+1
 if (sfx_t_ind == 1) then
  i = sfxdim+1
  lfound = .FALSE.
  do j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if (( readkey(j)%pid == pppkey(i)%pid         ) .and. &
         ( readkey(j)%levtype == pppkey(i)%levtype ) .and. &
         ( readkey(j)%level == pppkey(i)%level     ) .and. &
         ( readkey(j)%tri == pppkey(i)%tri         )) then
         if (printlev > 0 ) write(*,*) 'Found: PSZ ', &
           pppkey(i)%pid,pppkey(i)%levtype,pppkey(i)%level,pppkey(i)%tri
         lfound = .TRUE.
         call set_surfex_forc_z0(outgeo%nlon,outgeo%nlat,allfld(:,:,j))
     endif
   endif
  enddo
  if (.not.lfound) write(*,*) 'Missing: PSZ ', &
    pppkey(i)%pid,pppkey(i)%levtype,pppkey(i)%level,pppkey(i)%tri

  ! Set the not time dependent forcing not found directly in the input file
  call set_surfex_const_forc(outgeo%nlon,outgeo%nlat)

 endif

end subroutine output_2_surfex_forcing
