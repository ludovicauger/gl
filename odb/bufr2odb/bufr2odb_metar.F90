subroutine bufr2odb_metar(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_metar*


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

!          M. Dragosavac    *ECMWF*       03/12/2003.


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


REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB
INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy,jj
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst, ios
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
INTEGER(KIND=JPIM)                 :: izz,iz,last
CHARACTER(LEN=4)                   :: c_up_no


INTEGER(KIND=JPIM)                                :: i_001063, i_002001
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_007006, i_010004
INTEGER(KIND=JPIM)                                :: i_011001, i_011002, i_012001, i_012003
INTEGER(KIND=JPIM)                                :: i_007001 ,i_235000
    
INTEGER(KIND=JPIM)                                :: i_operator
INTEGER(KIND=JPIM)                                :: i_bias


!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: f_001032, f_012004, f_010195
INTEGER(KIND=JPIM)                 :: f_007004, f_011192, f_011193, f_013192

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
INTEGER(KIND=JPIM)                 :: f_033221 ! analysis synop event2
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033237 ! variational analysis synop datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension(6)                 :: B_index
INTEGER(KIND=JPIM), dimension(6)                 :: B_list=(/001063,                  &
 & 010004,  &
 & 012001, 012003, 011001, 011002/)
INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,ksec17
INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length, errstat_offset

INTEGER(KIND=JPIM), dimension(:), allocatable     :: update_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start
INTEGER(KIND=JPIM)                                :: ippcode
INTEGER(KIND=JPIM)                                :: time_period
INTEGER(kind=jpim)                                :: kout, igroupid, isatid, &
                                                   & ibufrtype,isubtype,iobstype,&
                                                   & icodetype,isensor,ireportype,isatinst

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------



IF (LHOOK) CALL DR_HOOK('BUFR2ODB_METAR',0,ZHOOK_HANDLE)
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

number_of_variables=8


call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) then
  print*,'busel error :',ierr
  call bexit(2)
ENDIF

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

rc = ODB_getsize(h, '@body', nrows_body, ncols_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "body"-table: ',ncols_body
!   write(0,*) 'No. of rows    in "body"-table: ',nrows_body

rc = ODB_getsize(h, '@errstat', nrows_errstat, ncols_errstat,poolno=pool_number)
!   write(0,*) 'No. of columns in "errstat"-table: ',ncols_errstat
!   write(0,*) 'No. of rows    in "errstat"-table: ',nrows_errstat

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


nrows_body=number_of_variables*number_of_subsets  ! redefine nrows_body to numbers of variables

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=0

if(feedback) then
  do i=1,number_of_updates
      c_up_no=' '
      write(c_up_no,'(i4)') i
      nrows_update(i)=number_of_variables*number_of_subsets
      if(.not. allocated(update)) allocate(update(nrows_update(i),0:ncols_update(i),number_of_updates))
!     write(0,*) 'No. of rows    in ','@update_'//trim(adjustl(c_up_no)),'-table: ',nrows_update(i)
!     write(0,*) 'No. of cols    in ','@update_'//trim(adjustl(c_up_no)),'-table: ',ncols_update(i)
   end do

   if(allocated(update)) update=0
end if

nrows_bufr=iword
if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
bufr=0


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


    i_001063=0
    i_002001=0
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
    i_010004=0
    i_012001=0
    i_012003=0
    i_011001=0
    i_011002=0

    i_008024h=0
    i_operator=0
    i_bias=0

    f_001032=0
    f_007004=0
    f_012004=0
    f_010195=0
    f_011192=0
    f_011193=0
    f_013192=0
    i_008024h=0
    i_008023h=0
    i_033210h=0
    i_033211h=0

    f_obs_fg=0
    f_obs_an=0
    if(allocated(f_update)) f_update=0      ! is array

    f_final_obs_error=0
    f_obs_error=0
    f_repres_error=0
    f_pers_error=0
    f_fg_error=0

    f_033220=0
    f_033232=0
    f_033221=0
    f_033233=0

    f_033209=0
    f_033208=0
    f_033207=0
    f_033206=0
    f_033205=0
    f_033236=0
    f_033249=0
    f_033237=0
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

    do ix=1,last
      if(kboxr(ix) == 001063) i_001063=ix
      if(kboxr(ix) == 002001) i_002001=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 005001) i_005001=ix
      if(kboxr(ix) == 006001) i_006001=ix
      if(kboxr(ix) == 005002) i_005002=ix
      if(kboxr(ix) == 006002) i_006002=ix
      if(kboxr(ix) == 012001) i_012001=ix
      if(kboxr(ix) == 012003) i_012003=ix
      if(kboxr(ix) == 011001) i_011001=ix
      if(kboxr(ix) == 011002) i_011002=ix
      if(kboxr(ix) == 010004) i_010004=ix
   

!          verical coordinates

      if(kboxr(ix) == 007001) i_007001=ix         ! Height or altitude


    ENDDO

    if(feedback) then

!      find indices for summary quality control
!      ----------------------------------------
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 64) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 033220) f_033220=ix
            if(kboxr(ix) == 033232) f_033232=ix
            if(kboxr(ix) == 033221) f_033221=ix
            if(kboxr(ix) == 033233) f_033233=ix
         end if
       ENDDO


!      find indices for feedback elements
!      ----------------------------------

       f_001032=0
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 65) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 012004) f_012004=ix
            if(kboxr(ix) == 010195) f_010195=ix
            if(kboxr(ix) == 007004) f_007004=ix
            if(kboxr(ix) == 011192) f_011192=ix
            if(kboxr(ix) == 011193) f_011193=ix
            if(kboxr(ix) == 013192) f_013192=ix
         end if
       ENDDO

!      find quality control indices
!      ----------------------------

       do ix=2,kapp

         i_operator=1+(ix-1)*klen
         if(kboxr(i_operator) == 222000) then
            k=(ix-1)*klen
            f_001032h=3+k
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_012004+k) == 033209 ) f_033209=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_012004+k) == 033208 ) f_033208=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_012004+k) == 033207 ) f_033207=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_012004+k) == 033206 ) f_033206=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_012004+k) == 033205 ) f_033205=ix

            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_012004+k) == 033236 ) f_033236=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_012004+k) == 033249 ) f_033249=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_012004+k) == 033237 ) f_033237=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_012004+k) == 033234 ) f_033234=ix

            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_012004+k) == 033250 ) f_033250=ix
            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_012004+k) == 033251 ) f_033251=ix
         endif

       ENDDO

!      find departures indices
!      -----------------------

       do ix=2,kapp

         i_operator=1+(ix-1)*klen
         if(kboxr(i_operator) == 225000) then
            k=(ix-1)*klen
            i_008024h=4+k
            i_033210h=5+k                      ! IV analysis update number
            i_033211h=6+k                      ! minimization simulation number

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
         i_operator=1+(ix-1)*klen
         if(kboxr(i_operator) == 224000) then
            k=(ix-1)*klen
            i_008023h=4+k
            if(nint(vals(i_008023h)) == 32 ) f_fg_error=ix
            if(nint(vals(i_008023h)) == 33 ) f_obs_error=ix
            if(nint(vals(i_008023h)) == 34 ) f_pers_error=ix
            if(nint(vals(i_008023h)) == 35 ) f_final_obs_error=ix
            if(nint(vals(i_008023h)) == 36 ) f_repres_error=ix
         endif
       ENDDO



    end if


    do ix=1,kbox
      i_operator=1+(ix-1)*klen
      if(kboxr(i_operator) == 225000) then
         k=(ix-1)*klen
         i_008024h=4+k
         if(nint(vals(i_008024h)) == 40) i_bias=ix  ! index to bias column
      end if
    ENDDO

    B_index = 0

    do iy=1,kbox 
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) B_index(ix)=iy
      ENDDO
    ENDDO

  ENDIF

  if(i_001063 /= 0) then
    ibst=my_nint(vals(i_001063))/1000
    csgn(i)=cvals(ibst)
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
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23) ival= 3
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

  ival=0
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23) ival= 3
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)

!     qc station height

  br=i_007001
  ival=0
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23) ival= 3

  skip=3
  width=2
  call sbyte(irval,ival,skip,width)

!     qc date/time

  ival=0

  skip=9
  width=2
  call sbyte(irval,ival,skip,width)

  ival=0

  skip=15
  width=2
  call sbyte(irval,ival,skip,width)


  
  ksec17= ksec1(7)

  hdr(iobs,i_satinst) = ksec17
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
  hdr(iobs,i_numlev)  = 1               ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  if(i_007001 /= 0 ) then
    hdr(iobs,i_stalt)=vals(i_007001)      ! station height
  else
    hdr(iobs,i_stalt)=0.0_JPRB
  ENDIF

  hdr(iobs,i_anemoht)=-nvind

  hdr(iobs,i_station_type)= vals(i_002001) ! type of station

  if(feedback) then
!    Add summary quality control
     hdr(iobs,i_event1)=ishft(nint(vals(f_033220)),-1)
     hdr(iobs,i_blacklist)=ishft(nint(vals(f_033232)),-1)
     hdr(iobs,i_event2)=ishft(nint(vals(f_033221)),-1)
     hdr(iobs,i_status)=ishft(nint(vals(f_033233)),-1)
  end if

  ippcode=0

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


  entry_number=0

  do j=1,size(B_list)

    if(B_index(j) == 0) cycle


    select case( B_list(j))


    case( 011001)

!          Wind direction at 10 m
!          --------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_dd
      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      irval=0
      ival=0
      skip=27
      width=2
      if(br /= 0 ) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_011001
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3

      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_011001)
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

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
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(br /= 0 ) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)


      br=i_011002
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3

      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_011002)
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind



!          u - wind component  - reserve space
!          -----------------------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_u10m

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if( br /= 0 ) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)


      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

      if(feedback) then

!        departures
!        ----------

         body(jobs,j_obsvalue)=vals(f_011192)

         body(jobs,j_an_depar)= vals(f_011192+(f_obs_an -1)*klen)
         body(jobs,j_fg_depar)= vals(f_011192+(f_obs_fg -1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_011192+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_011192+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_011192+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_011192+(f_update(4,izz)-1)*klen)
         ENDDO


!        quality control
!        ---------------

         iqcv=0
         if(vals(f_011192) /= rvind) then
           iqc=nint(vals(f_011192+(f_033209 -1)*klen))
           call sbyte(iqcv,iqc,28,4)
           iqc=nint(vals(f_011192+(f_033208 -1)*klen))
           call sbyte(iqcv,iqc,24,4)
           iqc=nint(vals(f_011192+(f_033207 -1)*klen))
           call sbyte(iqcv,iqc,20,4)
           iqc=nint(vals(f_011192+(f_033206 -1)*klen))
           call sbyte(iqcv,iqc,16,4)
           iqc=nint(vals(f_011192+(f_033205 -1)*klen))
           call sbyte(iqcv,iqc,12,4)
           body(jobs,j_anflag)    =iqcv
           body(jobs,j_event1)    =ishft(nint(vals(f_011192+(f_033236 -1)*klen)),-1)
           body(jobs,j_blacklist) =ishft(nint(vals(f_011192+(f_033249 -1)*klen)),-1)
           body(jobs,j_event2)    =ishft(nint(vals(f_011192+(f_033237 -1)*klen)),-1)
         else
           body(jobs,j_anflag)    = -nvind
           body(jobs,j_event1)    = -nvind
           body(jobs,j_blacklist) = -nvind
           body(jobs,j_event2)    = -nvind
         end if

         if(abs(vals(f_011192)-rvind) > eps ) then
            iqcv=0
            iqc=ishft(nint(vals(f_011192+(f_033234 -1)*klen)),-1)
            call sbyte(iqcv,iqc,28,4)
            body(jobs,j_status)    =iqcv
         else
            body(jobs,j_status)    = -nvind
         end if

         if(abs(vals(f_011192+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_011192+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(abs(vals(f_011192+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_011192+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if


!        first order statistics
!        ----------------------

         errstat(jobs, m_final_obs_error) = vals(f_011192+(f_final_obs_error -1)*klen)
         errstat(jobs, m_obs_error      ) = vals(f_011192+(f_obs_error -1)*klen)
         errstat(jobs, m_repres_error   ) = vals(f_011192+(f_repres_error -1)*klen)
         errstat(jobs, m_pers_error     ) = vals(f_011192+(f_pers_error -1)*klen)
         errstat(jobs, m_fg_error       ) = vals(f_011192+(f_fg_error -1)*klen)

      end if



!          v - wind component
!          ------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_v10m

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if( br /= 0 ) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

      if(feedback) then
         body(jobs,j_obsvalue)=vals(f_011193)

!        departures
!        ----------

         body(jobs,j_an_depar)= vals(f_011193+(f_obs_an-1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_011193+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_011193+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_011193+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_011193+(f_update(4,izz)-1)*klen)
         end do


         body(jobs,j_fg_depar)= vals(f_011193+(f_obs_fg-1)*klen)

!        quality control
!        ---------------

         iqcv=0
         if(vals(f_011193) /= rvind) then
           iqc=nint(vals(f_011193+(f_033209 -1)*klen))
           call sbyte(iqcv,iqc,28,4)
           iqc=nint(vals(f_011193+(f_033208 -1)*klen))
           call sbyte(iqcv,iqc,24,4)
           iqc=nint(vals(f_011193+(f_033207 -1)*klen))
           call sbyte(iqcv,iqc,20,4)
           iqc=nint(vals(f_011193+(f_033206 -1)*klen))
           call sbyte(iqcv,iqc,16,4)
           iqc=nint(vals(f_011193+(f_033205 -1)*klen))
           call sbyte(iqcv,iqc,12,4)
           body(jobs,j_anflag)    =iqcv
           body(jobs,j_event1)    =ishft(nint(vals(f_011193+(f_033236 -1)*klen)),-1)
           body(jobs,j_blacklist) =ishft(nint(vals(f_011193+(f_033249 -1)*klen)),-1)
           body(jobs,j_event2)    =ishft(nint(vals(f_011193+(f_033237 -1)*klen)),-1)
         else
           body(jobs,j_anflag)    = -nvind
           body(jobs,j_event1)    = -nvind
           body(jobs,j_blacklist) = -nvind
           body(jobs,j_event2)    = -nvind
         end if

         if(abs(vals(f_011193)-rvind) > eps) then
            iqcv=0
            iqc=ishft(nint(vals(f_011193+(f_033234 -1)*klen)),-1)
            call sbyte(iqcv,iqc,28,4)
            body(jobs,j_status)    =iqcv
         else
            body(jobs,j_status)    = -nvind
         end if

         if(abs(vals(f_011193+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_011193+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(abs(vals(f_011193+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_011193+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if

!        first order statistics
!        ----------------------

         errstat(jobs, m_final_obs_error  ) = vals(f_011193+(f_final_obs_error -1)*klen)
         errstat(jobs, m_obs_error        ) = vals(f_011193+(f_obs_error -1)*klen)
         errstat(jobs, m_repres_error     ) = vals(f_011193+(f_repres_error -1)*klen)
         errstat(jobs, m_pers_error       ) = vals(f_011193+(f_pers_error -1)*klen)
         errstat(jobs, m_fg_error         ) = vals(f_011193+(f_fg_error -1)*klen)

      end if



    case( 012001)

!          Temperature at 2m
!          -----------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_t2m

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if( br /= 0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_012001
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_012001)
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

      if(feedback) then

!        departures
!        ----------

         body(jobs,j_an_depar)= vals(f_012004+(f_obs_an-1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_012004+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_012004+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_012004+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_012004+(f_update(4,izz)-1)*klen)
         end do


         body(jobs,j_fg_depar)= vals(f_012004+(f_obs_fg-1)*klen)

!        quality control
!        ---------------

         iqcv=0
         if(vals(f_012004) /= rvind) then
            iqc=nint(vals(f_012004+(f_033209 -1)*klen))
            call sbyte(iqcv,iqc,28,4)
            iqc=nint(vals(f_012004+(f_033208 -1)*klen))
            call sbyte(iqcv,iqc,24,4)
            iqc=nint(vals(f_012004+(f_033207 -1)*klen))
            call sbyte(iqcv,iqc,20,4)
            iqc=nint(vals(f_012004+(f_033206 -1)*klen))
            call sbyte(iqcv,iqc,16,4)
            iqc=nint(vals(f_012004+(f_033205 -1)*klen))
            call sbyte(iqcv,iqc,12,4)
            body(jobs,j_anflag)    =iqcv
            body(jobs,j_event1)    =ishft(nint(vals(f_012004+(f_033236 -1)*klen)),-1)
            body(jobs,j_blacklist) =ishft(nint(vals(f_012004+(f_033249 -1)*klen)),-1)
            body(jobs,j_event2)    =ishft(nint(vals(f_012004+(f_033237 -1)*klen)),-1)
         else
            body(jobs,j_anflag)    =-nvind
            body(jobs,j_event1)    = -nvind
            body(jobs,j_blacklist) = -nvind
            body(jobs,j_event2)    = -nvind
         end if


         if(vals(f_012004+(f_033234 -1)*klen) /= rvind) then
            iqcv=0
            iqc=ishft(nint(vals(f_012004+(f_033234 -1)*klen)),-1)
            call sbyte(iqcv,iqc,28,4)
            body(jobs,j_status)    =iqcv
         else
            body(jobs,j_status)    =-nvind
         end if

         if(vals(f_012004+(f_033250 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_1)=vals(f_012004+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if

         if(vals(f_012004+(f_033251 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_2)=vals(f_012004+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if

!        first order statistics
!        ----------------------

         errstat(jobs, m_final_obs_error)   = vals(f_012004+(f_final_obs_error -1)*klen)
         errstat(jobs, m_obs_error        ) = vals(f_012004+(f_obs_error -1)*klen)
         errstat(jobs, m_repres_error     ) = vals(f_012004+(f_repres_error -1)*klen)
         errstat(jobs, m_pers_error       ) = vals(f_012004+(f_pers_error -1)*klen)
         errstat(jobs, m_fg_error         ) = vals(f_012004+(f_fg_error -1)*klen)

      end if


  
    case( 012003)

!          Dew point Temperature at 2m
!          ---------------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_td2m

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(br /= 0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_012003
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_012003)
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind



!          Relative humidity reserved
!          --------------------------


      jobs=jobs+1
      entry_number=entry_number+1

      val= g_rh2m

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if( br /= 0 ) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=0.0_JPRB
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


      if(feedback) then

!        departures
!        ----------
         if(abs(vals(f_013192)-rvind) > eps) then
            body(jobs,j_obsvalue)=vals(f_013192)/100.
         else
            body(jobs,j_obsvalue)=-nvind
         end if

         if(abs(vals(f_013192+(f_obs_an-1)*klen)-rvind) > eps) then
            body(jobs,j_an_depar)= vals(f_013192+(f_obs_an-1)*klen)/100.
         else
            body(jobs,j_an_depar)=-nvind
         end if

         do izz=1,number_of_updates
            if(abs(vals(f_013192+(f_update(1,izz)-1)*klen)-rvind) > eps) then
               update(jobs, m_update(1,izz),izz)= vals(f_013192+(f_update(1,izz)-1)*klen)/100.
            else
               update(jobs, m_update(1,izz),izz)=-nvind
            end if
            if(abs(vals(f_013192+(f_update(2,izz)-1)*klen)-rvind) > eps) then
               update(jobs, m_update(2,izz),izz)= vals(f_013192+(f_update(2,izz)-1)*klen)/100.
            else
               update(jobs, m_update(2,izz),izz)=-nvind
            end if
            if(abs(vals(f_013192+(f_update(3,izz)-1)*klen)-rvind) > eps) then
               update(jobs, m_update(3,izz),izz)= vals(f_013192+(f_update(3,izz)-1)*klen)/100.
            else
               update(jobs, m_update(3,izz),izz)=-nvind
            end if
            if(abs(vals(f_013192+(f_update(4,izz)-1)*klen)-rvind) > eps) then
               update(jobs, m_update(4,izz),izz)= vals(f_013192+(f_update(4,izz)-1)*klen)/100.
            else
               update(jobs, m_update(4,izz),izz)=-nvind 
            end if
         end do


         if(abs(vals(f_013192+(f_obs_fg-1)*klen)-rvind) > eps) then
            body(jobs,j_fg_depar)= vals(f_013192+(f_obs_fg-1)*klen)/100.
         else
            body(jobs,j_fg_depar)=-nvind
         end if

!        quality control
!        ---------------


         if(vals(f_013192) /= rvind) then
            iqcv=0
            if(vals(f_013192+(f_033209 -1)*klen) == rvind) then
               iqc=0
            else
               iqc=nint(vals(f_013192+(f_033209 -1)*klen))
            end if
            call sbyte(iqcv,iqc,28,4)
            if(vals(f_013192+(f_033208 -1)*klen) == rvind) then
               iqc=0
            else
               iqc=nint(vals(f_013192+(f_033208 -1)*klen))
            end if
            call sbyte(iqcv,iqc,24,4)
            if(vals(f_013192+(f_033207 -1)*klen) == rvind) then
               iqc=0
            else
               iqc=nint(vals(f_013192+(f_033207 -1)*klen))
            end if
            call sbyte(iqcv,iqc,20,4)
            if(vals(f_013192+(f_033206 -1)*klen) == rvind) then
               iqc=0
            else
               iqc=nint(vals(f_013192+(f_033206 -1)*klen))
            end if
            call sbyte(iqcv,iqc,16,4)
            if(vals(f_013192+(f_033205 -1)*klen) == rvind) then
               iqc=0
            else
               iqc=nint(vals(f_013192+(f_033205 -1)*klen))
            end if
            call sbyte(iqcv,iqc,12,4)
            body(jobs,j_anflag)    =iqcv
            if(vals(f_013192+(f_033236 -1)*klen) /= rvind) then
               body(jobs,j_event1)    =ishft(nint(vals(f_013192+(f_033236 -1)*klen)),-1)
            else
               body(jobs,j_event1)    = -nvind
            end if
            if(vals(f_013192+(f_033249 -1)*klen) /= rvind) then
               body(jobs,j_blacklist) =ishft(nint(vals(f_013192+(f_033249 -1)*klen)),-1)
            else
               body(jobs,j_blacklist) = -nvind
            end if
            if(vals(f_013192+(f_033237 -1)*klen) /= rvind) then
               body(jobs,j_event2)    =ishft(nint(vals(f_013192+(f_033237 -1)*klen)),-1)
            else
               body(jobs,j_event2)    = -nvind
            end if
         else
            body(jobs,j_anflag)    = -nvind
            body(jobs,j_event1)    = -nvind
            body(jobs,j_blacklist) = -nvind
            body(jobs,j_event2)    = -nvind
         end if

         if(abs(vals(f_013192)-rvind) > eps ) then
            iqcv=0
            if(abs(vals(f_013192+(f_033234 -1)*klen)-rvind) > eps) then
               iqc=ishft(nint(vals(f_013192+(f_033234 -1)*klen)),-1)
               call sbyte(iqcv,iqc,28,4)
            end if

            body(jobs,j_status)    =iqcv
         else
            body(jobs,j_status)    = -nvind
         end if

         if(vals(f_013192+(f_033250 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_1)=vals(f_013192+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(vals(f_013192+(f_033251 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_2)=vals(f_013192+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if

!        first order statistics
!        ----------------------

         if(abs(vals(f_013192+(f_final_obs_error -1)*klen)-rvind) > eps) then
            errstat(jobs, m_final_obs_error  ) = vals(f_013192+(f_final_obs_error -1)*klen)/100.
         else
            errstat(jobs, m_final_obs_error  ) = -nvind
         end if
         if(abs(vals(f_013192+(f_obs_error -1)*klen)-rvind) > eps) then
            errstat(jobs, m_obs_error        ) = vals(f_013192+(f_obs_error -1)*klen)/100.
         else
            errstat(jobs, m_obs_error        ) = -nvind
         end if
         if(abs(vals(f_013192+(f_repres_error -1)*klen)-rvind) > eps) then
            errstat(jobs, m_repres_error     ) = vals(f_013192+(f_repres_error -1)*klen)/100.
         else
            errstat(jobs, m_repres_error     ) = -nvind
         end if
         if(abs(vals(f_013192+(f_pers_error -1)*klen)-rvind) > eps) then
            errstat(jobs, m_pers_error       ) = vals(f_013192+(f_pers_error -1)*klen)/100.
         else
            errstat(jobs, m_pers_error       ) = -nvind
         end if
         if(abs(vals(f_013192+(f_fg_error -1)*klen)-rvind) > eps) then
            errstat(jobs, m_fg_error         ) = vals(f_013192+(f_fg_error -1)*klen)/100.
         else
            errstat(jobs, m_fg_error         ) = -nvind
         end if


      end if





    case( 010004)

!          Station level pressure
!          ----------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_ps

      body(jobs,j_varno)  = val
      if(i_007001 /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=i_007001
      else
        body(jobs,j_vertco_type) = g_gpheight
        br=0
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(br /= 0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_010004
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(i_007001 /= 0) then
        body(jobs,j_press)=vals(i_007001)
        ippcode=1
      else
        body(jobs,j_press)=0.0_JPRB
        ippcode=1
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_010004)
      body(jobs,j_ppcode)=real(ippcode)
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind
      if(i_bias /= 0) then
!        body(jobs,j_biascorr)=vals(i_010004+(i_bias-1)*kel)   ! add bias correction
         body(jobs,j_biascorr)=vals(i_010004+(i_bias-1)*klen)   ! add bias correction
      else
         body(jobs,j_biascorr)=-nvind
      end if

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


      if(feedback) then

!        departures
!        ----------

         body(jobs,j_an_depar)= vals(f_007004+(f_obs_an-1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_007004+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_007004+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_007004+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_007004+(f_update(4,izz)-1)*klen)
         end do


         body(jobs,j_fg_depar)= vals(f_007004+(f_obs_fg-1)*klen)

!        quality control
!        ---------------

         iqcv=0
         if(abs(vals(f_007004)-rvind) > eps ) then
            if(abs(vals(f_007004+(f_033209 -1)*klen)-rvind) > eps) then
               iqc=nint(vals(f_007004+(f_033209 -1)*klen))
            end if
            call sbyte(iqcv,iqc,28,4)
            if(abs(vals(f_007004+(f_033208 -1)*klen)-rvind) > eps) then
               iqc=nint(vals(f_007004+(f_033208 -1)*klen))
            end if
            call sbyte(iqcv,iqc,24,4)
            if(abs(vals(f_007004+(f_033207 -1)*klen)-rvind) > eps) then
               iqc=nint(vals(f_007004+(f_033207 -1)*klen))
            end if
            call sbyte(iqcv,iqc,20,4)
            if(abs(vals(f_007004+(f_033206 -1)*klen)-rvind) > eps) then
               iqc=nint(vals(f_007004+(f_033206 -1)*klen))
            end if
            call sbyte(iqcv,iqc,16,4)
            if(abs(vals(f_007004+(f_033205 -1)*klen)-rvind) > eps) then
               iqc=nint(vals(f_007004+(f_033205 -1)*klen))
            end if
            call sbyte(iqcv,iqc,12,4)
            body(jobs,j_anflag)    =iqcv
            if(abs(vals(f_007004+(f_033236 -1)*klen)-rvind) > eps) then
               body(jobs,j_event1)    =ishft(nint(vals(f_007004+(f_033236 -1)*klen)),-1)
            else
               body(jobs,j_event1)    =-nvind
            end if
            if(abs(vals(f_007004+(f_033249 -1)*klen)-rvind) > eps) then
            body(jobs,j_blacklist) =ishft(nint(vals(f_007004+(f_033249 -1)*klen)),-1)
            else
               body(jobs,j_blacklist) =-nvind
            end if
            if(abs(vals(f_007004+(f_033237 -1)*klen)-rvind) > eps) then
               body(jobs,j_event2)    =ishft(nint(vals(f_007004+(f_033237 -1)*klen)),-1)
            else
               body(jobs,j_event2)=-nvind
            end if
            
            iqcv=0
            iqc=ishft(nint(vals(f_007004+(f_033234 -1)*klen)),-1)
            call sbyte(iqcv,iqc,28,4)
            body(jobs,j_status)    =iqcv
         else
            body(jobs,j_anflag)    = -nvind
            body(jobs,j_status)    = -nvind
            body(jobs,j_event1)    = -nvind
            body(jobs,j_blacklist) = -nvind
            body(jobs,j_event2)    = -nvind
         end if


         if(vals(f_007004+(f_033250 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_1)=vals(f_007004+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if

         if(vals(f_007004+(f_033251 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_2)=vals(f_007004+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if

!        first order statistics
!        ----------------------

         errstat(jobs, m_final_obs_error)   = vals(f_007004+(f_final_obs_error -1)*klen)
         errstat(jobs, m_obs_error        ) = vals(f_007004+(f_obs_error -1)*klen)
         errstat(jobs, m_repres_error     ) = vals(f_007004+(f_repres_error -1)*klen)
         errstat(jobs, m_pers_error       ) = vals(f_007004+(f_pers_error -1)*klen)
         errstat(jobs, m_fg_error         ) = vals(f_007004+(f_fg_error -1)*klen)

      end if


    case default


    end select

  ENDDO   ! 1 to number of variables


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    bufr_offset=bufr_offset
    errstat_offset=errstat_offset

    if(feedback) then
       do izz=1,number_of_updates
          update_offset(izz)=update_offset(izz)
       end do
    end if

    length=number_of_variables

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
    length=number_of_variables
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

where (body(1:nrows_body,1:ncols_body) == rvind)
  body(1:nrows_body,1:ncols_body)=-nvind
ENDWHERE

rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
deallocate(body)

where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
  errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
ENDWHERE

rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
deallocate(errstat)

rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
deallocate(bufr)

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

   if(allocated(update)) deallocate(update)
end if

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)

if(allocated(nrows_update)) deallocate(nrows_update)
if(allocated(ncols_update)) deallocate(ncols_update)
if(allocated(update_offset))deallocate(update_offset)
if(allocated(f_update)) deallocate(f_update)
if(allocated(csgn)) deallocate(csgn)


IF (LHOOK) CALL DR_HOOK('BUFR2ODB_METAR',1,ZHOOK_HANDLE)
end subroutine bufr2odb_metar
