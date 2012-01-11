program readsql

!     2011-Mar-16   M Rennie          Change sonde_type@hdr to retrtype@hdr

use odb_module

implicit none

real(8), allocatable :: data(:,:)
real(8) zlat,zlon
real(8) zlat_auxmet,zlon_auxmet
!currently not used
!real(8) zradtolat
integer myproc, nproc
integer iretcode, npools, ihandle
integer j, nrows, ncols, ipoolno

character(len=20) chdbname
character(len=64) chviewname
!currently not used
!character(len=8) :: cstatid

iretcode = ODB_init(myproc=myproc,nproc=nproc)
! should this kind of checks be added to all ODB calls?
if (iretcode .ne. 0) then
   print *,"problem in call to ODB_init()"
   stop 1
end if

npools = 0
chdbname = 'ECMA'
ihandle = ODB_open(chdbname, 'READONLY', npools)

chviewname='odb2ee_aeolus_auxmet'

!-- once per run

iretcode = ODB_addview(ihandle, chviewname)

!-- (possibly) multiple times per run 
!-- All pools : set poolno = -1
!-- A particular pool only f.ex. poolno = 2

ipoolno = -1
iretcode = ODB_select(ihandle, chviewname, nrows, ncols, poolno=ipoolno)
allocate(data(nrows, 0:ncols))

iretcode = ODB_get(ihandle, chviewname, data, nrows, ncols, poolno=ipoolno)

!currently not used
!zradtolat= 180./3.14159265

write(6,*) ' nrows ',nrows

!! sql layout (check in filter.sql that this is up-to-date)
!! Removed: date,time,lat,lon,codetype,statid,fg_depar,rdbflag@hdr,event1@hdr 
!! seqno@hdr,
!! lat@hdr, lon@hdr,
!! lat@aeolus_auxmet, lon@aeolus_auxmet, lev@aeolus_auxmet,
!! ptop@aeolus_auxmet, pnom@aeolus_auxmet, ztop@aeolus_auxmet, znom@aeolus_auxmet, 
!! u@aeolus_auxmet, v@aeolus_auxmet, 
!! t@aeolus_auxmet, rh@aeolus_auxmet, 
!! q@aeolus_auxmet, cc@aeolus_auxmet, 
!! clwc@aeolus_auxmet, ciwc@aeolus_auxmet, 
!! timeslot@timeslot_index, tslot@index, 
!! date@hdr, time@hdr, 
!! andate@desc, antime@desc, 
!! error_t@aeolus_auxmet, error_rh@aeolus_auxmet, error_p@aeolus_auxmet, 
!! aeolus_hdrflag@aeolus_hdr, retrtype@hdr

data_loop: do j=1,nrows

  zlat=data(j,2) ! *zradtolat ! Leave in radians for now
  zlon=data(j,3) ! *zradtolat ! Leave in radians for now
  zlat_auxmet=data(j,4) ! *zradtolat ! Already in degrees in ODB
  zlon_auxmet=data(j,5) ! *zradtolat ! Already in degrees in ODB

!  write(6,'(I10,I10,2F10.2,I6,A,F15.2,2B32)') & 
!   &    int(data(j,1)),int(data(j,2)),zlat,zlon,int(data(j,5)), &
!   &    cstatid,data(j,7),int(data(j,8)),int(data(j,9))

  write(6,'(4X,I10,2F22.13,2F22.6,I22,4F22.13,8F22.8,I16,I13,I9,I7,I9,I7,3F22.8,1X,B32,7X,I6)') & 
   &    int(data(j,1)),zlat,zlon,zlat_auxmet,zlon_auxmet,int(data(j,6)), &
   &    data(j,7),data(j,8),data(j,9),data(j,10),&
   &    data(j,11),data(j,12),data(j,13),data(j,14),&
   &    data(j,15),data(j,16),data(j,17),data(j,18),&
   &    int(data(j,19)),int(data(j,20)),&
   &    int(data(j,21)),int(data(j,22)),&
   &    int(data(j,23)),int(data(j,24)),&
   &    data(j,25),data(j,26),data(j,27),&
   &    int(data(j,28)),int(data(j,29))

enddo data_loop



iretcode = ODB_cancel(ihandle, chviewname, poolno=ipoolno)
deallocate(data)

iretcode = ODB_close(ihandle,save=.FALSE.)
iretcode = ODB_end()

end program readsql
