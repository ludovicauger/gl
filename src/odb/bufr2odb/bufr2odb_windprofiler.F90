subroutine bufr2odb_windprofiler(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_windprofiler*


!     Purpose.
!     --------




!**   Interface.
!     ----------


!     Method.
!     -------





!     Externals.
!     ----------



!     Reference.
!     ----------



!     Author.
!     -------

!          M. Dragosavac    *ECMWF*       


!     Modifications.
!     --------------

!          NONE.
!---------------------------------------------------------------------------

USE odb_module
USE bufr_module
USE init_module
USE varindex_module
USE getval_module

implicit none


!-- ODB variable

character(len=10) :: dbase = 'ECMA'
INTEGER(KIND=JPIM) :: rc, npools, poolno
REAL(KIND=JPRB) :: str_real8

REAL(KIND=JPRB)  , parameter :: eps=1.0E-6_JPRB

REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: bufr_tables(:,:)
REAL(KIND=JPRB), allocatable :: bufr(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: update(:,:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat

INTEGER(KIND=JPIM), dimension(:), allocatable :: nrows_update
INTEGER(KIND=JPIM), dimension(:), allocatable :: ncols_update



!   Local variable


INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst, ios
INTEGER(KIND=JPIM)                 :: ind_008024,ind_222000
INTEGER(KIND=JPIM)                 :: ind_pressure
INTEGER(KIND=JPIM)                 :: ik
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime
INTEGER(KIND=JPIM)                 :: iqcv, iqc
INTEGER(KIND=JPIM)                 :: izz, iz, last, f_inc, f_start
integer(kind=jpim)                 :: kout, igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst
CHARACTER(LEN=4)                   :: c_up_no


INTEGER(KIND=JPIM)                                :: i_001001, i_001002
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_011003, i_011004, i_011001, i_011002
INTEGER(KIND=JPIM)                                :: i_007001, i_007006, i_007007

!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032, f_007004, f_010195
INTEGER(KIND=JPIM)                 :: f_011003, f_011004

! used for departures

INTEGER(KIND=JPIM)                 :: i_033211h, i_033210h, i_008024h, i_008023h
INTEGER(KIND=JPIM)                 :: f_obs_fg
INTEGER(KIND=JPIM)                 :: f_obs_an

INTEGER(KIND=JPIM), dimension(:,:), allocatable    :: f_update

! Used in errstat table

INTEGER(KIND=JPIM)                 :: f_final_obs_error, f_obs_error
INTEGER(KIND=JPIM)                 :: f_repres_error, f_pers_error, f_fg_error

! Used in summary quality control

INTEGER(KIND=JPIM)                 :: f_033220 ! report event1
INTEGER(KIND=JPIM)                 :: f_033232 ! report blacklist event
INTEGER(KIND=JPIM)                 :: f_033226 ! analysis airep event2
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033244 ! variational analysis pilot datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 6)                 :: B_index
INTEGER(KIND=JPIM), dimension( 6)                 :: B_list=(/007006, 007007, 011001, 011002, 011003, 011004/)

INTEGER(KIND=JPIM)                                :: br, b_surface, b_sign_w, b_sign_t

INTEGER(KIND=JPIM)                                :: ival,skip,width,irval, delta
INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length, errstat_offset

INTEGER(KIND=JPIM), dimension(:), allocatable     :: update_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_WINDPROFILER',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0
ibufr=0

ierr=0
ksec1(7)=0
iword=kbufl/nbytpw+1
call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,ierr)
if(ierr /= 0) then
  print*,'bus012 : ierr=',ierr
  call bexit(2)
ENDIF

! Set partial expansion



if(feedback) then
   kreq(1)=0
   kreq(2)=0
else
   kreq(1)=2
   kreq(2)=0
end if

krql=0
call busrq(kreq,krql,krq,rqv,ierr)
if(ierr /= 0) then
  print*,'busrq : ierr=',ierr
  call bexit(2)
ENDIF


kel=kelem
if(ksup(6) > 1) then
  kel=jwork/ksup(6)
  if(kel > kelem) kel=kelem
ENDIF

ierr=0
call bufrex(iword,kbuff,ksup,ksec0 ,ksec1,ksec2 ,ksec3 , &
 & ksec4,kel,cnames,cunits,kvals,values,cvals,ierr) 

if(ierr /= 0)  then
  print*,'bufrex : error=',ierr
  call bexit(2)
ENDIF

!   Set number of variables for windprofillers
!   ------------------------------------------
   
if(ksec1(7) == 95 ) then
  number_of_variables=2
elseif(ksec1(7) == 96 ) then
  number_of_variables=4
ENDIF

if(ksec1(7) == 96) then
  number_of_levels=values(21)
  if(number_of_levels == 0) go to 900
elseif(ksec1(7) ==  95 ) then
  number_of_levels=43
ENDIF

call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

!   Print section zero of bufr message.
!    -----------------------------------

!   call buprs0(ksec0)

!   Print section one of bufr message.
!   -----------------------------------

!   call buprs1(ksec1)


!   Print section two of bufr message.
!   -----------------------------------

!   ecmwf section 2 contains rdb key.
!              so unpack key

call buukey(ksec1,ksec2,key,ksup,ierr)

!   print key

!   call buprs2(ksup ,key)

!   call buprs3(ksec3,ktdlen,ktdlst,ktdexl,ktdexp,kel,cnames)


ist=1
iend=1


!   do  ik=ist,iend

!   call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
!              kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr)

!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

!   end do


!-- Get no. of columns in hdr and body table
!   Note: @LINK contains actually two columns: offset & length

rc = ODB_getsize(h, '@hdr', nrows_hdr, ncols_hdr,poolno=pool_number)
!   write(0,*) 'No. of columns in "hdr"-table : ',ncols_hdr
!   write(0,*) 'No. of rows    in "hdr"-table : ',nrows_hdr

rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat

rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body

!   rc = ODB_getsize(h, '@bufr_tables', nrows_bufr_tables, ncols_bufr_tables,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr_tables"-table: ',ncols_bufr_tables
!   write(0,*) 'No. of rows    in "bufr_tables"-table: ',nrows_bufr_tables

rc = ODB_getsize(h, '@bufr', nrows_bufr, ncols_bufr,poolno=pool_number)
!   write(0,*) 'No. of columns in "bufr"-table: ',ncols_bufr
!   write(0,*) 'No. of rows    in "bufr"-table: ',nrows_bufr

if(feedback) then

  if(.not.allocated(nrows_update)) allocate(nrows_update(number_of_updates))
  if(.not.allocated(ncols_update)) allocate(ncols_update(number_of_updates))
  if(.not.allocated(update_offset)) allocate(update_offset(number_of_updates))
  if(.not.allocated(f_update)) allocate(f_update(4,number_of_updates))

  do i=1,number_of_updates
  c_up_no=' '
  write(c_up_no,'(i4)') i
  rc = ODB_getsize(h, '@update_'//trim(adjustl(c_up_no)),  nrows_update(i),ncols_update(i),poolno=pool_number)
!        write(0,*) 'No. of columns in ','@update_'//trim(adjustl(c_up_no)),'-table: ',ncols_update(i)
!        write(0,*) 'No. of rows    in ','@update_'//trim(adjustl(c_up_no)),'-table: ',nrows_update(i)
  end do

  do i=1,number_of_updates
   update_offset(i)=nrows_update(i)
  end do

end if

body_offset=nrows_body
bufr_offset=nrows_bufr
sequence_number=nrows_hdr
errstat_offset=nrows_errstat

if(ksec1(7) == 96 ) then
  number_of_levels=values(21)
elseif(ksec1(7) == 95 ) then
  number_of_levels=43
ENDIF

!-- Create poolno=pool_number


!   nrows_bufr_tables=1

!   if(.not.allocated(bufr_tables)) allocate(bufr_tables(nrows_bufr_tables, 0:ncols_bufr_tables))
!   bufr_tables=0


!   fill in bufr_tables

!   bufr_tables(1,1)=bcd_tables(1:bcd_len)    ! bcd_len in words

!-- hdr

number_of_subsets=ksec3(3)
nrows_hdr =number_of_subsets  ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_levels*number_of_subsets  ! redefine nrows_body to numbers
!                                                              of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=0

nrows_bufr=iword
if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
bufr=0

if(feedback) then
  do i=1,number_of_updates
      c_up_no=' '
      write(c_up_no,'(i4)') i
      nrows_update(i)=number_of_variables*number_of_levels*number_of_subsets
      if(.not. allocated(update)) allocate(update(nrows_update(i),0:ncols_update(i),number_of_updates))
!     write(0,*) 'No. of rows    in ','@update_'//trim(adjustl(c_up_no)),'-table: ',nrows_update(i)
!     write(0,*) 'No. of cols    in ','@update_'//trim(adjustl(c_up_no)),'-table: ',ncols_update(i)
   end do

   if(allocated(update)) update=0
end if


!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



do i=1,ksec3(3)   !  1 to number of subsets


  ierr=0
  call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
  if(ierr /= 0) then
    print*,'bubox error'
    call bexit(2)
  ENDIF

  iobs=iobs+1
  sequence_number=sequence_number+1

!     Fill in hdr

    !--  Fill in body

  if( i == 1 ) then

    i_001001=0
    i_001002=0
    i_004001=0
    i_004002=0
    i_004003=0
    i_004004=0
    i_004005=0
    i_005001=0
    i_006001=0
    i_005002=0
    i_006002=0
    i_007001=0
    i_007006=0
    i_007007=0
    i_011001=0
    i_011002=0
    i_011003=0
    i_011004=0
      
    f_obs_fg=0
    f_obs_an=0
    if(allocated(f_update)) f_update=0 ! is array

    f_final_obs_error=0
    f_obs_error=0
    f_repres_error=0
    f_pers_error=0
    f_fg_error=0

    f_033220=0
    f_033232=0
    f_033226=0
    f_033233=0

    f_033209=0
    f_033208=0
    f_033207=0
    f_033206=0
    f_033205=0
    f_033236=0
    f_033249=0
    f_033244=0
    f_033234=0
    f_033250=0
    f_033251=0
    f_001032h=0

    do ix=1,kbox
      if(kboxr(ix) ==001032) then
         ik=ix
         exit
      end if
    ENDDO

    last=kbox
    if(feedback) last=ik



    do ix=1,last !kbox 
      if(kboxr(ix) == 001001) i_001001=ix
      if(kboxr(ix) == 001002) i_001002=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 005001) i_005001=ix
      if(kboxr(ix) == 006001) i_006001=ix
      if(kboxr(ix) == 005002) i_005002=ix
      if(kboxr(ix) == 006002) i_006002=ix


!       verical coordinates

      if(kboxr(ix) == 007001) i_007001=ix         ! Station height


    ENDDO


    if(feedback) then

!      find indices for summary quality control
!      ----------------------------------------
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 64) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 033220) f_033220=ix
            if(kboxr(ix) == 033232) f_033232=ix
            if(kboxr(ix) == 033226) f_033226=ix
            if(kboxr(ix) == 033233) f_033233=ix
         end if
       ENDDO
    end if

    B_index = 0

    do iy=1,kbox 
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) B_index(ix)=iy
      ENDDO
    ENDDO

  ENDIF

  if(i_001001 /= 0) then
    if(abs(vals(i_001001)-rvind) < eps .or. abs(vals(i_001002)-rvind) < eps ) then
      print*,'Block or station number missing.'
      print*,'The observation is skipped.'
      deallocate(hdr)
      deallocate(body)
      deallocate(errstat)
      deallocate(bufr)
      go to 900
    elseif(vals(i_001001) > 99. .or. vals(i_001002) > 999) then
      print*,'Block/station number greater than 99/999.'
      print*,'This observation is skipped.'
      deallocate(hdr)
      deallocate(body)
      deallocate(errstat)
      deallocate(bufr)
      go to 900
    ENDIF 
    ibst=my_nint(vals(i_001001)*1000+vals(i_001002))
    write(csgn(i),'(i5.5)',iostat=ios) ibst
    if(ios /= 0) then
      print*,'Internal write error for identifier. The observation is skipped.'
      deallocate(hdr)
      deallocate(body)
      deallocate(errstat)
      deallocate(bufr)
      go to 900
    ENDIF
  else
    print*,'Block number is missing'
    call bexit(2)
  ENDIF


  if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
    idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(i_004004 /= 0 .and. i_004005 /= 0) then
    itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(i_005001 /= 0 ) then
    br=i_005001
  elseif(i_005002 /= 0 ) then
    br=i_005002
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF
  ival=0
  irval=0
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)

!     qc longitude

  if(i_006001 /= 0 ) then
    br=i_006001
  elseif(i_006002 /= 0 ) then
    br=i_006002
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF

!     qc station height

  ival=0
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)


  ival=0
  skip=3
  width=2
  call sbyte(irval,ival,skip,width)


  if(ksec1(7) == 96) then
    number_of_levels=vals(27)
  elseif(ksec1(7) ==  95 ) then
    number_of_levels=43
  ENDIF

  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)      ! statid
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005001)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006001)        ! longitude
  elseif(i_005002 /= 0 .and. i_006002 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005002)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006002)        ! longitude
  else
    print*,'Latitude/Longitude not found'
    call bexit(2)
  ENDIF
  hdr(iobs,i_stalt) = vals(i_007001)    ! station height
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype) 
     isensor = nvind
     isatid = nvind
!*AF set other MARS keys
     ireportype = -nvind
     igroupid = -nvind
     call map_reportype(igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst)
     hdr(iobs,i_obstype) = iobstype
     hdr(iobs,i_codetype) = icodetype
     hdr(iobs,i_reportype) = ireportype
     hdr(iobs,i_groupid) = igroupid
!*AF END 

  if(feedback) then
!    Add summary quality control

     if(abs(vals(f_033220)-rvind) > eps .and. f_033220 /=0) then
        hdr(iobs,i_event1)=ishft(nint(vals(f_033220)),-1)
     else
        hdr(iobs,i_event1)=-nvind
     end if
     if(abs(vals(f_033232)-rvind) > eps .and. f_033232 /=0) then
        hdr(iobs,i_blacklist)=ishft(nint(vals(f_033232)),-1)
     else
        hdr(iobs,i_blacklist)=-nvind
     end if
     if(abs(vals(f_033226)-rvind) > eps .and. f_033226 /=0) then
        hdr(iobs,i_event2)=ishft(nint(vals(f_033226)),-1)
     else
        hdr(iobs,i_event2)=-nvind
     end if
     if(abs(vals(f_033233)-rvind) > eps .and. f_033233 /=0) then
        hdr(iobs,i_status)=ishft(nint(vals(f_033233)),-1)
     else
        hdr(iobs,i_status)=-nvind
     end if

     f_001032=0
     do ix=ik,kbox
       if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 65 ) then
          f_001032=ix
          exit
       end if
     ENDDO
  END IF

      

      
  if( ksec1(7) == 95 )then
    start=15
    delta=11
    f_start=f_001032-3
  elseif(ksec1(7) >= 96) then
    start=19
    delta=9
    f_start=f_001032-3
  ENDIF



!     Loop through all levels
!     ------------------------

  entry_number=0
  do k=1,number_of_levels

    if( ksec1(7) == 95 )then
      inc=10
      start=start+delta
      f_inc=4
      f_start=f_start+5    
    elseif(ksec1(7) == 96) then
      inc=8
      start=start+delta
      f_inc=4
      f_start=f_start+5    
    ENDIF

    B_index = 0

    do iy=start,start+inc
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 007006 ) i_007006=B_index(ix)
          if(B_list(ix) == 007007 ) i_007007=B_index(ix)
          if(B_list(ix) == 011001 ) i_011001=B_index(ix)
          if(B_list(ix) == 011002 ) i_011002=B_index(ix)
          if(B_list(ix) == 011003 ) i_011003=B_index(ix)
          if(B_list(ix) == 011004 ) i_011004=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

!      find indices for feedback elements ( analysis variables)
!      --------------------------------------------------------

    if(feedback) then
       f_007004=0
       f_011003=0
       f_011004=0
       f_010195=0

       do ix=f_start,f_start+f_inc
          if(kboxr(ix) == 007004 .and. f_007004==0) f_007004=ix
          if(kboxr(ix) == 011003 .and. f_011003==0) f_011003=ix
          if(kboxr(ix) == 011004 .and. f_011004==0) f_011004=ix
          if(kboxr(ix) == 010195 .and. f_010195==0) f_010195=ix
       end do
       if(f_007004 == 0) then
          print*,'Found f_007004=0 ',ksec1(7)
          call bexit(2)
       elseif(f_011003==0) then
          print*,'Found f_011003=0 ',ksec1(7)
          call bexit(2)
       elseif(f_011004==0) then
          print*,'Found f_011003=0 ',ksec1(7)
          call bexit(2)
       elseif(f_010195==0) then
          print*,'Found f_010195=0 ',ksec1(7)
          call bexit(2)
       end if

!      find quality control indices
!      ----------------------------

       do ix=2,kapp

         iy=(ix-1)*klen
         i_operator=1+iy
         if(kboxr(i_operator) == 222000) then
            f_001032h=3+iy
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_007004+iy) == 033209 ) f_033209=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_007004+iy) == 033208 ) f_033208=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_007004+iy) == 033207 ) f_033207=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_007004+iy) == 033206 ) f_033206=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_007004+iy) == 033205 ) f_033205=ix

            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_007004+iy) == 033236 ) f_033236=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_007004+iy) == 033249 ) f_033249=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_007004+iy) == 033244 ) f_033244=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_007004+iy) == 033234 ) f_033234=ix

            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_007004+iy) == 033250 ) f_033250=ix
            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_007004+iy) == 033251 ) f_033251=ix
         endif

       ENDDO

!      find departures indices
!      -----------------------

       do ix=2,kapp

         iy=(ix-1)*klen
         i_operator=1+iy
         if(kboxr(i_operator) == 225000) then
            i_008024h=4+iy
            i_033210h=5+iy                      ! IV analysis update number
            i_033211h=6+iy                      ! minimization simulation number

            if(nint(vals(i_008024h)) == 32 ) f_obs_fg=ix

            do iz=1,number_of_updates
              if(nint(vals(i_008024h)) == 33 .and. nint(vals(i_033210h)) == iz .and. &
                 nint(vals(i_033211h)) == 0) f_update(1,iz)=ix
              if(nint(vals(i_008024h)) == 33 .and. nint(vals(i_033210h)) == iz .and. &
                 nint(vals(i_033211h)) == 1001) f_update(2,iz)=ix
              if(nint(vals(i_008024h)) == 33 .and. nint(vals(i_033210h)) == iz .and. &
                 nint(vals(i_033211h)) == 1002) f_update(3,iz)=ix
              if(nint(vals(i_008024h)) == 33 .and. nint(vals(i_033210h)) == iz .and. &
                 nint(vals(i_033211h)) == 999) f_update(4,iz)=ix
            end do

            if(nint(vals(i_008024h)) == 33 .and. nint(vals(i_033210h)) == 9 .and. &
               nint(vals(i_033211h)) == 999) f_obs_an=ix
         endif

       ENDDO

!      find first order statistics indices
!      -----------------------------------

       do ix=2,kapp
         iy=(ix-1)*klen
         i_operator=1+iy
         if(kboxr(i_operator) == 224000) then
            i_008023h=4+iy
            if(nint(vals(i_008023h)) == 32 ) f_fg_error=ix
            if(nint(vals(i_008023h)) == 33 ) f_obs_error=ix
            if(nint(vals(i_008023h)) == 34 ) f_pers_error=ix
            if(nint(vals(i_008023h)) == 35 ) f_final_obs_error=ix
            if(nint(vals(i_008023h)) == 36 ) f_repres_error=ix
         endif
       ENDDO

    ENDIF


      
    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 011001)

!          Wind direction
!          --------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_dd
        body(jobs,j_varno)  = val
        if(i_007006  /= 0 .or.  i_007007 /= 0) then
          body(jobs,j_vertco_type) = g_gpheight
        else
          print*,'There is no pressure vertical coordinate'
          call bexit(2)
        ENDIF

        br=i_011001
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007006 /= 0) then
          body(jobs,j_press)=vals(i_007006)
        elseif(i_007007 /= 0 ) then
          body(jobs,j_press)=vals(i_007007)
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_011001)

        body(jobs,j_aux_1)=vals(i_011001-1)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind




!          Wind speed
!          ----------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_ff

        body(jobs,j_varno)  = val
        if(i_007006  /= 0 .or. i_007007 /= 0) then
          body(jobs,j_vertco_type) = g_gpheight
        ENDIF
        br=i_011002
        ival=0
        irval=0

        skip=27
        width=2
        ival=0
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007006 /= 0) then
          body(jobs,j_press)=vals(i_007006)
        elseif(i_007007 /= 0 ) then
          body(jobs,j_press)=vals(i_007007)
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_011002)
        body(jobs,j_aux_1)=vals(i_011001-1)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind




!          u - wind component  - reserve space
!          -----------------------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_u

        body(jobs,j_varno)  = val
        if(i_007006  /= 0 .or. i_007007 /= 0) then
          body(jobs,j_vertco_type) = g_gpheight
        ENDIF
        body(jobs,j_rdbflag)=0
        body(jobs,j_entryno)=entry_number
        if(i_007006 /= 0) then
          body(jobs,j_press)=vals(i_007006)
        elseif(i_007007 /= 0) then
          body(jobs,j_press)=vals(i_007007)
        ENDIF
        if(feedback) then
           body(jobs,j_vertco_type) = g_pressure
           body(jobs,j_press)=vals(f_007004)
        end if

        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=-nvind
!--        body(jobs,j_aux_1)=vals(i_011001-1)
        body(jobs,j_aux_1)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

        if(feedback) then

!          departures
!          ----------

           body(jobs,j_obsvalue)=vals(f_011003)

           body(jobs,j_an_depar)= vals(f_011003+(f_obs_an -1)*klen)
           body(jobs,j_fg_depar)= vals(f_011003+(f_obs_fg -1)*klen)

           do izz=1,number_of_updates
              update(jobs, m_update(1,izz),izz)= vals(f_011003+(f_update(1,izz)-1)*klen)
              update(jobs, m_update(2,izz),izz)= vals(f_011003+(f_update(2,izz)-1)*klen)
              update(jobs, m_update(3,izz),izz)= vals(f_011003+(f_update(3,izz)-1)*klen)
              update(jobs, m_update(4,izz),izz)= vals(f_011003+(f_update(4,izz)-1)*klen)
           ENDDO


!          quality control
!          ---------------

         iqcv=0
         iqc=0
         if(abs(vals(f_011003+(f_033209 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033209 -1)*klen))
         end if
         call sbyte(iqcv,iqc,28,4)
         iqc=0
         if(abs(vals(f_011003+(f_033208 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033208 -1)*klen))
         end if
         call sbyte(iqcv,iqc,24,4)
         iqc=0
         if(abs(vals(f_011003+(f_033207 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033207 -1)*klen))
         end if
         call sbyte(iqcv,iqc,20,4)
         iqc=0
         if(abs(vals(f_011003+(f_033206 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033206 -1)*klen))
         end if
         call sbyte(iqcv,iqc,16,4)
         iqc=0
         if(abs(vals(f_011003+(f_033205 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033205 -1)*klen))
         end if
         call sbyte(iqcv,iqc,12,4)

         body(jobs,j_anflag)    =iqcv

         if(abs(vals(f_011003+(f_033236 -1)*klen)-rvind) > eps) then
            body(jobs,j_event1)    =ishft(nint(vals(f_011003+(f_033236 -1)*klen)),-1)
         else
            body(jobs,j_event1)    = -nvind
         end if
         if(abs(vals(f_011003+(f_033249 -1)*klen)-rvind) > eps) then
            body(jobs,j_blacklist) =ishft(nint(vals(f_011003+(f_033249 -1)*klen)),-1)
         else
            body(jobs,j_blacklist) = -nvind
         end if
         if(abs(vals(f_011003+(f_033244 -1)*klen)-rvind) > eps) then
            body(jobs,j_event2)    =ishft(nint(vals(f_011003+(f_033244 -1)*klen)),-1)
         else
            body(jobs,j_event2)=-nvind
         end if

         iqc=0
         iqcv=0
         if(abs(vals(f_011003+(f_033234 -1)*klen)-rvind) > eps) then
            iqc=ishft(nint(vals(f_011003+(f_033234 -1)*klen)),-1)
         end if
         call sbyte(iqcv,iqc,28,4)

         body(jobs,j_status)    =iqcv

         if(abs(vals(f_011003+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_011003+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=0
         end if
         if(abs(vals(f_011003+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_011003+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)= 0
         end if




!          first order statistics
!          ----------------------

           errstat(jobs, m_final_obs_error) = vals(f_011003+(f_final_obs_error -1)*klen)
           errstat(jobs, m_obs_error      ) = vals(f_011003+(f_obs_error -1)*klen)
           errstat(jobs, m_repres_error   ) = vals(f_011003+(f_repres_error -1)*klen)
           errstat(jobs, m_pers_error     ) = vals(f_011003+(f_pers_error -1)*klen)
           errstat(jobs, m_fg_error       ) = vals(f_011003+(f_fg_error -1)*klen)

        end if



!          v - wind component
!          ------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_v

        body(jobs,j_varno)  = val
        if(i_007006  /= 0 .or.  i_007007 /= 0) then
          body(jobs,j_vertco_type) = g_gpheight
        ENDIF
        body(jobs,j_rdbflag)=0
        body(jobs,j_entryno)=entry_number
        if(i_007006 /= 0) then
          body(jobs,j_press)=vals(i_007006)
        elseif(i_007007 /= 0) then
          body(jobs,j_press)=vals(i_007007)
        ENDIF
        if(feedback) then
          body(jobs,j_vertco_type) = g_pressure
          body(jobs,j_press)=vals(f_007004)
        end if
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=-nvind
!--        body(jobs,j_aux_1)=vals(i_011001-1)
        body(jobs,j_aux_1)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

      if(feedback) then

         if(f_011004 /= 0) then
            body(jobs,j_obsvalue)=vals(f_011004)
         else
            body(jobs,j_obsvalue)=nvind
         end if


!        departures
!        ----------

         body(jobs,j_an_depar)= vals(f_011004+(f_obs_an-1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_011004+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_011004+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_011004+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_011004+(f_update(4,izz)-1)*klen)
         end do


         body(jobs,j_fg_depar)= vals(f_011004+(f_obs_fg-1)*klen)

!        quality control
!        ---------------

         iqc=0
         iqcv=0
         if(abs(vals(f_011004+(f_033209 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033209 -1)*klen))
         end if
         call sbyte(iqcv,iqc,28,4)
         iqc=0
         if(abs(vals(f_011004+(f_033208 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033208 -1)*klen))
         end if
         call sbyte(iqcv,iqc,24,4)
         iqc=0
         if(abs(vals(f_011004+(f_033207 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033207 -1)*klen))
         end if
         call sbyte(iqcv,iqc,20,4)
         iqc=0
         if(abs(vals(f_011004+(f_033206 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033206 -1)*klen))
         end if
         call sbyte(iqcv,iqc,16,4)
         iqc=0
         if(abs(vals(f_011004+(f_033205 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033205 -1)*klen))
         end if
         call sbyte(iqcv,iqc,12,4)
         body(jobs,j_anflag)    =iqcv

         if(abs(vals(f_011004+(f_033236 -1)*klen)-rvind) > eps) then
            body(jobs,j_event1)    =ishft(nint(vals(f_011004+(f_033236 -1)*klen)),-1)
         else
            body(jobs,j_event1)=-nvind
         end if
         if(abs(vals(f_011004+(f_033249 -1)*klen)-rvind) > eps) then
            body(jobs,j_blacklist) =ishft(nint(vals(f_011004+(f_033249 -1)*klen)),-1)
         else
            body(jobs,j_blacklist)=-nvind
         end if
         if(abs(vals(f_011004+(f_033244 -1)*klen)-rvind) > eps) then
            body(jobs,j_event2)    =ishft(nint(vals(f_011004+(f_033244 -1)*klen)),-1)
         else
            body(jobs,j_event2)    =-nvind
         end if

         iqcv=0
         iqc=0
         if(abs(vals(f_011004+(f_033234 -1)*klen)-rvind) > eps) then
            iqc=ishft(nint(vals(f_011004+(f_033234 -1)*klen)),-1)
         end if
         call sbyte(iqcv,iqc,28,4)

         body(jobs,j_status)    =iqcv

         if(abs(vals(f_011004+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_011004+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(abs(vals(f_011004+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_011004+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if


!        first order statistics
!        ----------------------

         errstat(jobs, m_final_obs_error  ) = vals(f_011004+(f_final_obs_error -1)*klen)
         errstat(jobs, m_obs_error        ) = vals(f_011004+(f_obs_error -1)*klen)
         errstat(jobs, m_repres_error     ) = vals(f_011004+(f_repres_error -1)*klen)
         errstat(jobs, m_pers_error       ) = vals(f_011004+(f_pers_error -1)*klen)
         errstat(jobs, m_fg_error         ) = vals(f_011004+(f_fg_error -1)*klen)

      end if



      case( 011003)

!          u - wind component
!          ------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_u

        body(jobs,j_varno)  = val
        if(i_007006  /= 0 .or. i_007007 /= 0 ) then
          body(jobs,j_vertco_type) = g_gpheight
        ENDIF
        br=i_011003
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007006 /= 0) then
          body(jobs,j_press)=vals(i_007006)
        elseif(i_007007 /= 0) then
          body(jobs,j_press)=vals(i_007007)
        ENDIF
        if(feedback) then
           body(jobs,j_vertco_type) = g_pressure
           body(jobs,j_press)=vals(f_007004)
        end if
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_011003)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

        if(feedback) then

!          departures
!          ----------

           body(jobs,j_obsvalue)=vals(f_011003)

           body(jobs,j_an_depar)= vals(f_011003+(f_obs_an -1)*klen)
           body(jobs,j_fg_depar)= vals(f_011003+(f_obs_fg -1)*klen)

           do izz=1,number_of_updates
              update(jobs, m_update(1,izz),izz)= vals(f_011003+(f_update(1,izz)-1)*klen)
              update(jobs, m_update(2,izz),izz)= vals(f_011003+(f_update(2,izz)-1)*klen)
              update(jobs, m_update(3,izz),izz)= vals(f_011003+(f_update(3,izz)-1)*klen)
              update(jobs, m_update(4,izz),izz)= vals(f_011003+(f_update(4,izz)-1)*klen)
           ENDDO


!          quality control
!          ---------------

         iqcv=0
         iqc=0
         if(abs(vals(f_011003+(f_033209 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033209 -1)*klen))
         end if
         call sbyte(iqcv,iqc,28,4)
         iqc=0
         if(abs(vals(f_011003+(f_033208 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033208 -1)*klen))
         end if
         call sbyte(iqcv,iqc,24,4)
         iqc=0
         if(abs(vals(f_011003+(f_033207 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033207 -1)*klen))
         end if
         call sbyte(iqcv,iqc,20,4)
         iqc=0
         if(abs(vals(f_011003+(f_033206 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033206 -1)*klen))
         end if
         call sbyte(iqcv,iqc,16,4)
         iqc=0
         if(abs(vals(f_011003+(f_033205 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011003+(f_033205 -1)*klen))
         end if
         call sbyte(iqcv,iqc,12,4)

         body(jobs,j_anflag)    =iqcv
         if(abs(vals(f_011003+(f_033236 -1)*klen)-rvind) > eps) then
            body(jobs,j_event1)    =ishft(nint(vals(f_011003+(f_033236 -1)*klen)),-1)
         else
            body(jobs,j_event1)    = -nvind
         end if
         if(abs(vals(f_011003+(f_033249 -1)*klen)-rvind) > eps) then
            body(jobs,j_blacklist) =ishft(nint(vals(f_011003+(f_033249 -1)*klen)),-1)
         else
            body(jobs,j_blacklist) = -nvind
         end if
         if(abs(vals(f_011003+(f_033244 -1)*klen)-rvind) > eps) then
            body(jobs,j_event2)    =ishft(nint(vals(f_011003+(f_033244 -1)*klen)),-1)
         else
            body(jobs,j_event2)=-nvind
         end if

         iqc=0
         iqcv=0
         if(abs(vals(f_011003+(f_033234 -1)*klen)-rvind) > eps) then
            iqc=ishft(nint(vals(f_011003+(f_033234 -1)*klen)),-1)
         end if
         call sbyte(iqcv,iqc,28,4)

         body(jobs,j_status)    =iqcv

         if(abs(vals(f_011003+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_011003+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=0
         end if
         if(abs(vals(f_011003+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_011003+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)= 0
         end if



!          first order statistics
!          ----------------------

           errstat(jobs, m_final_obs_error) = vals(f_011003+(f_final_obs_error -1)*klen)
           errstat(jobs, m_obs_error      ) = vals(f_011003+(f_obs_error -1)*klen)
           errstat(jobs, m_repres_error   ) = vals(f_011003+(f_repres_error -1)*klen)
           errstat(jobs, m_pers_error     ) = vals(f_011003+(f_pers_error -1)*klen)
           errstat(jobs, m_fg_error       ) = vals(f_011003+(f_fg_error -1)*klen)

        end if



  
      case( 011004)

!          v - component
!          -----------


        jobs=jobs+1
        entry_number=entry_number+1

        val= g_v

        body(jobs,j_varno)  = val
        if(i_007006  /= 0 .or. i_007007 /= 0) then
          body(jobs,j_vertco_type) = g_gpheight
        ENDIF
        br=i_011004
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(i_007006 /= 0) then
          body(jobs,j_press)=vals(i_007006)
        elseif(i_007007 /= 0) then
          body(jobs,j_press)=vals(i_007007)
        ENDIF
        if(feedback) then
           body(jobs,j_vertco_type) = g_pressure
           body(jobs,j_press)=vals(f_007004)
        end if
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_011004)

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind


        if(feedback) then
           body(jobs,j_obsvalue)=vals(f_011004)

!          departures
!          ----------

           body(jobs,j_an_depar)= vals(f_011004+(f_obs_an-1)*klen)

           do izz=1,number_of_updates
              update(jobs, m_update(1,izz),izz)= vals(f_011004+(f_update(1,izz)-1)*klen)
              update(jobs, m_update(2,izz),izz)= vals(f_011004+(f_update(2,izz)-1)*klen)
              update(jobs, m_update(3,izz),izz)= vals(f_011004+(f_update(3,izz)-1)*klen)
              update(jobs, m_update(4,izz),izz)= vals(f_011004+(f_update(4,izz)-1)*klen)
           end do


           body(jobs,j_fg_depar)= vals(f_011004+(f_obs_fg-1)*klen)

!          quality control
!          ---------------

         iqc=0
         iqcv=0
         if(abs(vals(f_011004+(f_033209 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033209 -1)*klen))
         end if
         call sbyte(iqcv,iqc,28,4)
         iqc=0
         if(abs(vals(f_011004+(f_033208 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033208 -1)*klen))
         end if
         call sbyte(iqcv,iqc,24,4)
         iqc=0
         if(abs(vals(f_011004+(f_033207 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033207 -1)*klen))
         end if
         call sbyte(iqcv,iqc,20,4)
         iqc=0
         if(abs(vals(f_011004+(f_033206 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033206 -1)*klen))
         end if
         call sbyte(iqcv,iqc,16,4)
         iqc=0
         if(abs(vals(f_011004+(f_033205 -1)*klen)-rvind) > eps) then
            iqc=nint(vals(f_011004+(f_033205 -1)*klen))
         end if
         call sbyte(iqcv,iqc,12,4)

         body(jobs,j_anflag)    =iqcv


         if(abs(vals(f_011004+(f_033236 -1)*klen)-rvind) > eps) then
            body(jobs,j_event1)    =ishft(nint(vals(f_011004+(f_033236 -1)*klen)),-1)
         else
            body(jobs,j_event1)=-nvind
         end if
         if(abs(vals(f_011004+(f_033249 -1)*klen)-rvind) > eps) then
            body(jobs,j_blacklist) =ishft(nint(vals(f_011004+(f_033249 -1)*klen)),-1)
         else
            body(jobs,j_blacklist)=-nvind
         end if
         if(abs(vals(f_011004+(f_033244 -1)*klen)-rvind) > eps) then
            body(jobs,j_event2)    =ishft(nint(vals(f_011004+(f_033244 -1)*klen)),-1)
         else
            body(jobs,j_event2)    =-nvind
         end if
         iqcv=0
         iqc=0
         if(abs(vals(f_011004+(f_033234 -1)*klen)-rvind) > eps) then
            iqc=ishft(nint(vals(f_011004+(f_033234 -1)*klen)),-1)
         end if
         call sbyte(iqcv,iqc,28,4)

         body(jobs,j_status)    =iqcv

         if(abs(vals(f_011004+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_011004+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(abs(vals(f_011004+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_011004+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if


!          first order statistics
!          ----------------------

           errstat(jobs, m_final_obs_error  ) = vals(f_011004+(f_final_obs_error -1)*klen)
           errstat(jobs, m_obs_error        ) = vals(f_011004+(f_obs_error -1)*klen)
           errstat(jobs, m_repres_error     ) = vals(f_011004+(f_repres_error -1)*klen)
           errstat(jobs, m_pers_error       ) = vals(f_011004+(f_pers_error -1)*klen)
           errstat(jobs, m_fg_error         ) = vals(f_011004+(f_fg_error -1)*klen)

        end if



      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels


!     Update body length

  if(i == 1) then
    length=number_of_variables*number_of_levels

    body_offset=body_offset
    bufr_offset=bufr_offset
    errstat_offset=errstat_offset

    if(feedback) then
       do izz=1,number_of_updates
          update_offset(izz)=update_offset(izz)
       end do
    end if


    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    if(feedback) then
       do izz=1,number_of_updates
          hdr(iobs,im_update(izz))=update_offset(izz)
          hdr(iobs,im_update(izz)+1)=length
       end do
    end if

  else
    length=number_of_variables*number_of_levels
    body_offset=body_offset+length
    errstat_offset=errstat_offset+length

    if(feedback) then
       do izz=1,number_of_updates
         update_offset(izz)=update_offset(izz)+length
       end do
    end if

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    if(feedback) then
       do izz=1,number_of_updates
          hdr(iobs,im_update(izz))=update_offset(izz)
          hdr(iobs,im_update(izz)+1)=length
       end do
    end if

  ENDIF

ENDDO   ! 1 to number of subsets



!   Fill in bufr message
!   --------------------
do iii=1,iword
  ibufr=ibufr+1
  bufr(ibufr,1)=kbuff(iii)
ENDDO



!   Write data into ODB
!   -------------------



where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
  hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
ENDWHERE


rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
deallocate(hdr)

where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
  errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
ENDWHERE

rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
deallocate(errstat)

where (body(1:nrows_body,1:ncols_body) == rvind)
  body(1:nrows_body,1:ncols_body)=-nvind
ENDWHERE

rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
deallocate(body)

rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)

if(feedback) then
   do i=1,number_of_updates
    where( update(1:nrows_update(i),0:ncols_update(i),i) == rvind)
     update(1:nrows_update(i),0:ncols_update(i),i) = -nvind
    ENDWHERE
   end do

   do i=1,number_of_updates
    c_up_no=' '
    write(c_up_no,'(i4)') i
    rc = ODB_put(h, '@update_'//trim(adjustl(c_up_no)),update(1:,0:,i),nrows_update(i),poolno=pool_number)
   end do

end if

900 continue

if(allocated(update)) deallocate(update)
if(allocated(nrows_update)) deallocate(nrows_update)
if(allocated(ncols_update)) deallocate(ncols_update)
if(allocated(update_offset))deallocate(update_offset)
if(allocated(f_update)) deallocate(f_update)
if(allocated(csgn)) deallocate(csgn)


IF (LHOOK) CALL DR_HOOK('BUFR2ODB_WINDPROFILER',1,ZHOOK_HANDLE)

end subroutine bufr2odb_windprofiler
