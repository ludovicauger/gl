SUBROUTINE output_2_surfex_forcing( nreadkey,      &
                                    allfld)

 !
 ! Output to Surfex forcing. First part assigns memory variables
 !
 ! Trygve Aspelien met.no
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE namelist_control, ONLY : readkey,printlev,lffmin,   &
                              forc_interv,forc_tstep,outgeo
 USE griblist,         ONLY : glist
 USE surfex_forcing 

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 INTEGER :: i,j
 LOGICAL :: lfound

 do i=1,sfxdim
  lfound = .FALSE.
  do j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if ((readkey(j)%ppp == sfxkey(i,1) ) .and. &
         (readkey(j)%ttt == sfxkey(i,2) ) .and. &
         (readkey(j)%tri == sfxkey(i,4) )) then
         if ( sfxkey(i,3) == -1 ) then
              sfxkey(i,3) = outgeo%nlev
         endif
         if (readkey(j)%lll == sfxkey(i,3) ) then
           if (printlev > 0 ) write(*,*) 'Found: ',trim(sfxvar(i)),sfxkey(i,:),i,j
           call make_surfex_compatible(i,outgeo%nlon,outgeo%nlat,allfld(:,:,j))
           lfound = .TRUE.
         endif
     endif
   endif
  enddo
  if (.not.lfound) write(*,*) 'Missing: ',trim(sfxvar(i)),sfxkey(i,:),i,j
 enddo

 ! Z0 is sfxdim+1
 if (sfx_t_ind == 1) then
  i = sfxdim+1
  lfound = .FALSE.
  do j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if (( readkey(j)%ppp == sfxkey(i,1) ) .and. &
         ( readkey(j)%ttt == sfxkey(i,2) ) .and. &
         ( readkey(j)%lll == sfxkey(i,3) ) .and. &
         ( readkey(j)%tri == sfxkey(i,4) )) then
         if (printlev > 0 ) write(*,*) 'Found: PSZ ',sfxkey(i,:),i,j
         lfound = .TRUE.
         call set_surfex_forc_z0(outgeo%nlon,outgeo%nlat,allfld(:,:,j))
     endif
   endif
  enddo
  if (.not.lfound) write(*,*) 'Missing: PSZ ',sfxkey(i,:),i,j

  ! Set the not time dependent forcing not found directly in the input file
  call set_surfex_const_forc(outgeo%nlon,outgeo%nlat)

 endif


end subroutine output_2_surfex_forcing
