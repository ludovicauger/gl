subroutine iniodb(khandle)

!     Setup the access to ODB
!                                                    F.Bouttier ECMWF Sept 99
!   Global variables
use globvar
use odb
implicit none
!   Argument
integer, intent(out) :: khandle    ! handle to the ODB view
!   Local variables
character(len=20) dbname
integer irc, npools

npools = 0
dbname = 'CCMA'
khandle = ODB_open(dbname, 'READONLY', npools)
print *,'iniodb:npools=',npools

irc = ODB_addview(khandle,'obstatview', &
  select='obschar.codetype,varno,obschar.instype,lat,lon,press,time,'// & !1-7
         'obsvalue,fg_depar,an_depar,'// &                           !8-10
         'obs_error,fg_error,lores[1],hires[1],lores[2],'// &        !11-15
         'fg_check[1],fg_check[2],status@hdr,status@body,'//  &      !16-19
 'event1@hdr,sensor,anflag,event1@body,statid,biascorr', &  !20-25
     from='hdr,body,update,errstat', & 
     where='ALIGN(body,update,errstat)')

!   select='obschar.codetype,lat,lon,status@hdr,event1@hdr,date,time,'// &
!          'statid,sensor,obschar.instype,obschar.retrtype,'// &
!          'press,varno,obsvalue,fg_depar,an_depar,'// &
!          'status@body,event1@body,'// &
!          'obs_error,fg_error,lores[1],hires[1],lores[2],'// &
!          'biascorr', &

!     select='lat,lon,varno,obsvalue,fg_depar,an_depar', &
!     from='hdr,body,update,errstat', &
!     where='ALIGN(body,update,errstat)')

print*,'iniodb:khandle=',khandle

return
end

