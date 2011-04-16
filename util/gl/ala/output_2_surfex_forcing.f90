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

 DO j=1,nreadkey
   if (readkey(j)%lwrite ) then
     if (printlev > 4 ) write(*,*) readkey(j)%ppp
     do i=1,sfxdim
       if ((readkey(j)%ppp == pppkey(i)%ppp ) .and. (readkey(j)%ttt == pppkey(i)%ttt )) then
         if ( pppkey(i)%lll == -1 ) then
           pppkey(i)%lll = outgeo%nlev
         endif
         if (readkey(j)%lll == pppkey(i)%lll ) then
           if (printlev > 3 ) write(*,*) 'Found: ',trim(sfxvar(i)),pppkey(i)%ppp,pppkey(i)%ttt,pppkey(i)%lll
           call make_surfex_compatible(i,outgeo%nlon,outgeo%nlat,allfld(:,:,j))
         endif
       endif
     enddo
     ! Z0 is sfxdim+1
     if (sfx_t_ind == 1) then
       if (( readkey(j)%ppp == pppkey(sfxdim+1)%ppp ) .and. (readkey(j)%ttt == pppkey(sfxdim+1)%ttt) .and. &
          ( readkey(j)%lll == pppkey(sfxdim+1)%lll )) then
         if (printlev > 3 ) write(*,*) 'Found: PZS ',pppkey(sfxdim+1)%ppp,pppkey(sfxdim+1)%ttt,pppkey(sfxdim+1)%lll
         call set_surfex_forc_z0(outgeo%nlon,outgeo%nlat,allfld(:,:,j))
       endif
     endif
   endif
 enddo
 ! Set the not time dependent forcing not found directly in the input file
 if (sfx_t_ind == 1) call set_surfex_const_forc(outgeo%nlon,outgeo%nlat)

end subroutine output_2_surfex_forcing
