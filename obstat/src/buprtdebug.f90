subroutine buprtdebug

!     print bufr contents (must be after a busel call)

use bufrvar
implicit none
integer iret

call buprs0(isec0)
call buprs1(isec1)
call buukey(isec1,isec2,ikey,isecsup,iret)
call buprs2(isec2,ikey)
call buprs3(isec3,ktdlen,ktdlst,ktdexl,ktdexp,ielem,cnames)
return
end
