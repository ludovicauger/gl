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

 DO j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if (printlev > 4 ) write(*,*) readkey(j)%ppp
     do i=1,sfxdim
       if ((readkey(j)%ppp == sfxkey(i,1) ) .and. (readkey(j)%ttt == sfxkey(i,2) )) then
         if ( sfxkey(i,3) == -1 ) then
           sfxkey(i,3) = outgeo%nlev
         endif
         if (readkey(j)%lll == sfxkey(i,3) ) then
           if (printlev > 3 ) write(*,*) 'Found: ',trim(sfxvar(i)),sfxkey(i,1),sfxkey(i,2),sfxkey(i,3),i,j
           call make_surfex_compatible(i,outgeo%nlon,outgeo%nlat,allfld(:,:,j))
         endif
       endif
     enddo
     ! Z0 is sfxdim+1
     if (sfx_t_ind == 1) then
       if (( readkey(j)%ppp == sfxkey(sfxdim+1,1) ) .and. (readkey(j)%ttt == sfxkey(sfxdim+1,2)) .and. &
          ( readkey(j)%lll == sfxkey(sfxdim+1,3) )) then
         if (printlev > 3 ) write(*,*) 'Found: PZS ',sfxkey(sfxdim+1,1),sfxkey(sfxdim+1,2),sfxkey(sfxdim+1,3)
         call set_surfex_forc_z0(outgeo%nlon,outgeo%nlat,allfld(:,:,j))
       endif
     endif
   endif
 enddo
 ! Set the not time dependent forcing not found directly in the input file
 if (sfx_t_ind == 1) call set_surfex_const_forc(outgeo%nlon,outgeo%nlat)

end subroutine output_2_surfex_forcing
