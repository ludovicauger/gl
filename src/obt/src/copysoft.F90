subroutine copysoft

   ! transfer soft stats previously read by inisoft from overlayed stat file 
   ! into array sta2, so that the main soft stat can be read later by
   ! another call to inisoft.

use globvar
use general
use obsdata
use statsoft
implicit none
integer js

if (insdef==0) return     ! nothing to do if nothing read

! Allocate sta2 & copy sta into sta2
insdef2=insdef
allocate(sta2(insdef2))
do js=1,insdef2
  sta2(js)=sta(js)   ! copies everything except pointer arrays
  ! Security
  nullify(sta2(js)%typ,sta2(js)%par,sta2(js)%itm,sta2(js)%stat,sta2(js)%pop)
  allocate(sta2(js)%typ(sta2(js)%nbtyp))
  allocate(sta2(js)%par(sta2(js)%nbpar))
  allocate(sta2(js)%itm(sta2(js)%nbitm))
  if (iverb>0) print*,'inisoftarea: allocating softstat storage sta2'
  call allocsoft(js,'sta2')
  sta2(js)%typ(:)=sta(js)%typ(:)
  sta2(js)%par(:)=sta(js)%par(:)
  sta2(js)%itm(:)=sta(js)%itm(:)
  sta2(js)%stat(:,:,:,:,:)=sta(js)%stat(:,:,:,:,:)
  sta2(js)%pop(:,:,:,:)=sta(js)%pop(:,:,:,:)
enddo
print*,'copysoft: transferred stat arrays for index range: 1 to ',js

! Deallocate sta, releasing all space allocated with it.
do js=1,insdef
  deallocate(sta(js)%typ,sta(js)%par,sta(js)%itm,sta(js)%stat,sta(js)%pop)
enddo
deallocate(sta)

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

return
end
 
