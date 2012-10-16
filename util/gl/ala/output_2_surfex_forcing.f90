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
                              forc_interv,forc_tstep,pppkey,&
                              outgeo
 USE griblist,         ONLY : glist
 USE surfex_forcing 

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 INTEGER :: i,j
 LOGICAL :: lfound


 forcing_key = glist%key(2)

 do i=1,sfxdim
  lfound = .FALSE.
  do j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if ((readkey(j)%ppp == pppkey(i)%ppp ) .and. &
         (readkey(j)%ttt == pppkey(i)%ttt ) .and. &
         (readkey(j)%tri == pppkey(i)%tri )) then
         if ( pppkey(i)%lll == -1 ) then
           pppkey(i)%lll = outgeo%nlev
         endif
         if (readkey(j)%lll == pppkey(i)%lll ) then
           if (printlev > 0 ) write(*,*) 'Found: ',trim(sfxvar(i)), &
             pppkey(i)%ppp,pppkey(i)%ttt,pppkey(i)%lll,pppkey(i)%tri
           call make_surfex_compatible(i,outgeo%nlon,outgeo%nlat,allfld(:,:,j))
           lfound = .TRUE.
         endif
     endif
   endif
  enddo
  if (.not.lfound) write(*,*) 'Missing: ',trim(sfxvar(i)), &
    pppkey(i)%ppp,pppkey(i)%ttt,pppkey(i)%lll,pppkey(i)%tri
 enddo

 ! Z0 is sfxdim+1
 if (sfx_t_ind == 1) then
  i = sfxdim+1
  lfound = .FALSE.
  do j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if (( readkey(j)%ppp == pppkey(i)%ppp ) .and. &
         ( readkey(j)%ttt == pppkey(i)%ttt ) .and. &
         ( readkey(j)%lll == pppkey(i)%lll ) .and. &
         ( readkey(j)%tri == pppkey(i)%tri )) then
         if (printlev > 0 ) write(*,*) 'Found: PSZ ', &
           pppkey(i)%ppp,pppkey(i)%ttt,pppkey(i)%lll,pppkey(i)%tri
         lfound = .TRUE.
         call set_surfex_forc_z0(outgeo%nlon,outgeo%nlat,allfld(:,:,j))
     endif
   endif
  enddo
  if (.not.lfound) write(*,*) 'Missing: PSZ ', &
    pppkey(i)%ppp,pppkey(i)%ttt,pppkey(i)%lll,pppkey(i)%tri

  ! Set the not time dependent forcing not found directly in the input file
  call set_surfex_const_forc(outgeo%nlon,outgeo%nlat)

 endif

end subroutine output_2_surfex_forcing
