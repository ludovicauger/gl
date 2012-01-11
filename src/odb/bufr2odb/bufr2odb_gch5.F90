subroutine bufr2odb_gch5(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_gch5*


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


REAL(KIND=JPRB), allocatable :: hdr(:,:)
REAL(KIND=JPRB), allocatable :: body(:,:)
REAL(KIND=JPRB), allocatable :: bufr_tables(:,:)
REAL(KIND=JPRB), allocatable :: bufr(:,:)
REAL(KIND=JPRB), allocatable :: sat(:,:)
REAL(KIND=JPRB), allocatable :: reo3(:,:)
REAL(KIND=JPRB), allocatable :: reo3_body(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: update(:,:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat
INTEGER(KIND=JPIM) :: nrows_reo3, ncols_reo3
INTEGER(KIND=JPIM) :: nrows_reo3_body, ncols_reo3_body
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat

INTEGER(KIND=JPIM), dimension(:), allocatable :: nrows_update
INTEGER(KIND=JPIM), dimension(:), allocatable :: ncols_update


!   Local variable


REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB
INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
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
INTEGER(KIND=JPIM)                 :: izz, iz, last, f_start, f_inc
INTEGER(KIND=JPIM)                 :: ibst
CHARACTER(LEN=4)                   :: c_up_no

INTEGER(KIND=JPIM)                 :: ikk
INTEGER(KIND=JPIM)                 :: ikel
INTEGER(KIND=JPIM)                 :: iikel
INTEGER(KIND=JPIM)                 :: ijj
INTEGER(KIND=JPIM)                 :: ij
INTEGER(KIND=JPIM)                 :: ksec33
INTEGER(KIND=JPIM)                 :: kdlen, kk
INTEGER(KIND=JPIM)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype,&
                                    & isensor,ireportype,isatinst

REAL(KIND=JPRB), dimension(:), allocatable  :: values1


INTEGER(KIND=JPIM)                                :: i_001211
INTEGER(KIND=JPIM)                                :: i_001007, i_002019, i_002172, i_001034
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005, i_004006
INTEGER(KIND=JPIM)                                :: i_005001, i_006001
INTEGER(KIND=JPIM)                                :: i_027001, i_028001
INTEGER(KIND=JPIM)                                :: i_007022, i_005043, i_020010, i_020016, i_013040
INTEGER(KIND=JPIM)                                :: i_008043, i_033054
INTEGER(KIND=JPIM)                                :: i_010040, i_007004, i_008090, i_010001
INTEGER(KIND=JPIM)                                :: i_015008_apfirst, i_015021
INTEGER(KIND=JPIM)                                :: i_015043, i_015043_fixed

INTEGER(KIND=JPIM), parameter  :: MAX_AK_LEVELS = 50  ! This should be consistent with
                                                      ! mx_ak in odb/ddl/cma.h and
                                                      ! JPMX_AK in ifs/module/parcma.F90
                                                      ! and module/varindex_module.F90                      
    
!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032, f_007004, f_015021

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
INTEGER(KIND=JPIM)                 :: f_033227 ! analysis reo3 event2
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033245 ! variational analysis reo3 datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension( 4)                 :: B_index
INTEGER(KIND=JPIM), dimension( 4)                 :: B_list=(/007004, 008090, 015021, 015043/)



INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,br

INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, errstat_offset
INTEGER(KIND=JPIM)                                :: reo3_offset, reo3_body_offset

INTEGER(KIND=JPIM), dimension(:), allocatable     :: update_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, kobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: number_of_levels
INTEGER(KIND=JPIM)                                :: number_of_ak_levels
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start,inc
INTEGER(KIND=JPIM)                                :: number_of_levels_1
INTEGER(KIND=JPIM)                                :: sat_inst_idx
INTEGER(KIND=JPIM)                                :: iak, iakpos
INTEGER(KIND=JPIM)                                :: iappos, iapinc

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: thinning
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_GCH5',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0
kobs=0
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

!   Set number of variables for temp and pilot
!   ------------------------------------------
   
call busel(ktdlen,ktdlst,ktdexl,ktdexp,ierr)
if(ierr /= 0) call bexit(2)

!   Find position of satellite instrument

sat_inst_idx=0
do i=1,ktdexl
  if(ktdexp(i) == 002019) then
    sat_inst_idx=i
    exit
  ENDIF
ENDDO

if(ksec1(7) == 217 ) then
  number_of_variables=1
  iapinc = 4  ! Number of BUFR elements per a priori level 
else
  print*,'Wrong subtype for gch5 data ', ksec1(7)
  call bexit(2)
ENDIF



if( thinning > 1 ) then

  ierr=0
  call buukey(ksec1,ksec2,key,ksup,ierr)
  if(ierr /= 0) then
    call bexit(2)
  ENDIF

  if(.not.allocated(values1)) allocate(values1(kvals))

  ii=0
  do i=1,ksup(6),thinning
    ii=ii+1
    ikel=(i-1)*kel
    iikel=(ii-1)*kel
    do j=1,ksup(5)
      ij=j+ikel
      ijj=j+iikel
      values1(ijj)=values(ij)
    ENDDO
  ENDDO

  kk=0
  do  k=1,ksup(5)
    if(ktdexp(k) == 31001 .or. ktdexp(k) == 31002 .or. ktdexp(k) == 31000) then
      kk=kk+1
      kdata(kk)=my_nint(values1(k))
    ENDIF
  ENDDO

  kdlen=2
  if(kk /= 0) kdlen=kk

  ksec33=ksec3(3)
  ksec3(3)=ii
  ksup(6)=ii

  ierr=0
  call bucrekey(ktdexp,ksup,ksec1,key,values1,cvals,ierr)
  if(ierr /= 0) then
    print*,'bucrekey error ' ,ierr
    call bexit(2)
  ENDIF

  call bupkey(key,ksec1,ksec2,ierr)
  if(ierr /= 0) call bexit(2)

  ierr=0
  kbufl=iword*nbytpw
  call bufren(ksec0,ksec1,ksec2,ksec3,ksec4, &
   & ktdlen,ktdlst,kdlen,kdata,kel,kvals, &
   & values1,cvals,kbufl,kbuff,ierr) 
  if(ierr > 0 ) then
    print*,'bufren error ', ierr
    call bexit(2)
  ENDIF

  iword=kbufl
  ksec3(3)=ksec33
  ksup (6)=ksec33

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


do  ik=ist,iend
 
  call bubox(ik,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
   & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
 
!   call buprtbox(kbox,kapp,klen,kboxr,vals,cboxn,cboxu)

ENDDO
do ix=1,kbox
  if(kboxr(ix) == 010040 ) i_010040=ix
ENDDO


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

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat

rc = ODB_getsize(h, '@reo3', nrows_reo3, ncols_reo3,poolno=pool_number)
!   write(0,*) 'No. of columns in "reo3"-table: ',ncols_reo3
!   write(0,*) 'No. of rows    in "reo3"-table: ',nrows_reo3

rc = ODB_getsize(h, '@reo3_body', nrows_reo3_body, ncols_reo3_body,poolno=pool_number)
!   write(0,*) 'No. of columns in "reo3_body"-table: ',ncols_reo3_body
!   write(0,*) 'No. of rows    in "reo3_body"-table: ',nrows_reo3_body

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
sat_offset=nrows_sat
reo3_offset=nrows_reo3
reo3_body_offset=nrows_reo3_body
errstat_offset=nrows_errstat

    
if(ksec1(7) == 217 ) then
  number_of_levels=nint(vals(i_010040))
ENDIF

!-- Create poolno=pool_number


!   nrows_bufr_tables=1

!   if(.not.allocated(bufr_tables)) allocate(bufr_tables(nrows_bufr_tables, 0:ncols_bufr_tables))
!   bufr_tables=0


!   fill in bufr_tables

!   bufr_tables(1,1)=bcd_tables(1:bcd_len)    ! bcd_len in words

!-- hdr

if(ksec3(3) < thinning ) then
  number_of_subsets=1
else
  number_of_subsets=ksec3(3)/thinning
  if(ksec3(3)-number_of_subsets*thinning > 0) number_of_subsets=number_of_subsets+1
ENDIF

nrows_hdr =number_of_subsets   ! number of possitions or times = number of sub-sets

if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
hdr=0


nrows_body=number_of_variables*number_of_levels*number_of_subsets  ! redefine nrows_body to numbers
                                                                       ! of variables * number of levels

if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
body=0

nrows_errstat=number_of_variables*number_of_levels*number_of_subsets
if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
errstat=0

nrows_sat=number_of_subsets
if(.not. allocated(sat))  allocate(sat(nrows_sat, 0:ncols_sat))
sat=0

nrows_reo3=number_of_subsets
if(.not. allocated(reo3))  allocate(reo3(nrows_reo3, 0:ncols_reo3))
reo3=0

! reo3_body table aligned with body table
nrows_reo3_body=number_of_variables*number_of_levels*number_of_subsets
if(.not. allocated(reo3_body))  allocate(reo3_body(nrows_reo3_body, 0:ncols_reo3_body))
reo3_body=0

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


nrows_bufr=iword
if(.not.allocated(bufr)) allocate(bufr(nrows_bufr, 0:ncols_bufr))
bufr=0


!   Allocate memory for identifiers

if(.not. allocated(csgn)) allocate(csgn(ksec3(3)))
csgn=' '


!           6. Resolve bit map
!              ---------------



do i=1,ksec3(3),thinning   !  1 to number of subsets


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


    i_001211=0
    i_001007=0
    i_002019=0
    i_002172=0
    i_001034=0
    i_004001=0
    i_004002=0
    i_004003=0
    i_004004=0
    i_004005=0
    i_004006=0
    i_005001=0
    i_006001=0
    i_027001=0
    i_028001=0
    i_007022=0
    i_005043=0
    i_020010=0
    i_020016=0
    i_013040=0
    i_010001=0
    i_008043=0
    i_033054=0
    i_010040=0
    i_007004=0
    i_008090=0
    i_015008_apfirst=0
    i_015021=0
    i_015043_fixed=0

    f_001032=0
    f_007004=0
    f_015021=0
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
    f_033227=0
    f_033233=0

    f_033209=0
    f_033208=0
    f_033207=0
    f_033206=0
    f_033205=0
    f_033236=0
    f_033249=0
    f_033245=0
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
      if(kboxr(ix) == 001211) i_001211=ix
      if(kboxr(ix) == 001007) i_001007=ix
      if(kboxr(ix) == 002019) i_002019=ix
      if(kboxr(ix) == 002172) i_002172=ix
      if(kboxr(ix) == 001034) i_001034=ix
      if(kboxr(ix) == 004001) i_004001=ix
      if(kboxr(ix) == 004002) i_004002=ix
      if(kboxr(ix) == 004003) i_004003=ix
      if(kboxr(ix) == 004004) i_004004=ix
      if(kboxr(ix) == 004005) i_004005=ix
      if(kboxr(ix) == 004006) i_004006=ix
      if(kboxr(ix) == 005001) i_005001=ix
      if(kboxr(ix) == 006001) i_006001=ix
      if(kboxr(ix) == 027001 .and. i_027001 == 0) i_027001=ix
      if(kboxr(ix) == 028001 .and. i_028001 == 0) i_028001=ix 
      if(kboxr(ix) == 007022) i_007022=ix
      if(kboxr(ix) == 005043) i_005043=ix
      if(kboxr(ix) == 020010) i_020010=ix
      if(kboxr(ix) == 020016) i_020016=ix
      if(kboxr(ix) == 013040) i_013040=ix
      if(kboxr(ix) == 010001) i_010001=ix
      if(kboxr(ix) == 008043) i_008043=ix
      if(kboxr(ix) == 033054) i_033054=ix
      if(kboxr(ix) == 010040) i_010040=ix
      if(kboxr(ix) == 015008 .and. i_015008_apfirst == 0) i_015008_apfirst=ix
      if(kboxr(ix) == 015043 .and. i_015043_fixed == 0) i_015043_fixed=ix

!       verical coordinates



    ENDDO

    if(feedback) then

!      find indices for summary quality control
!      ----------------------------------------
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 64) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 033220) f_033220=ix
            if(kboxr(ix) == 033232) f_033232=ix
            if(kboxr(ix) == 033227) f_033227=ix
            if(kboxr(ix) == 033233) f_033233=ix
         end if
       ENDDO


!      find indices for feedback elements
!      ----------------------------------

       f_001032=0
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 65) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 015021.and.f_015021==0) f_015021=ix
            if(kboxr(ix) == 007004.and.f_007004==0) f_007004=ix
         end if
       ENDDO


!      find quality control indices
!      ----------------------------

       do ix=2,kapp

         i_operator=1+(ix-1)*klen
         if(kboxr(i_operator) == 222000) then
            k=(ix-1)*klen
            f_001032h=3+k
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_015021+k) == 033209 ) f_033209=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_015021+k) == 033208 ) f_033208=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_015021+k) == 033207 ) f_033207=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_015021+k) == 033206 ) f_033206=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_015021+k) == 033205 ) f_033205=ix

            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_015021+k) == 033236 ) f_033236=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_015021+k) == 033249 ) f_033249=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_015021+k) == 033245 ) f_033245=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_015021+k) == 033234 ) f_033234=ix

            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_015021+k) == 033250 ) f_033250=ix
            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_015021+k) == 033251 ) f_033251=ix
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

    B_index = 0

!     do iy=1,kbox 
!     do ix=1,size(B_list)
!       if(kboxr(iy) == B_list(ix)) then
!          if(B_index(ix) == 0) then
!             B_index(ix)=iy
!          else
!             exit
!          end if
!        end if
!     end do
!     end do

  ENDIF  ! (i == 1)

  if(i_001007 /= 0) then
    ibst=my_nint(vals(i_001007))
    write(csgn(i),'(i8)') ibst
  ENDIF


  if(i_004001 /= 0 .and. i_004002 /= 0 .and. i_004003 /= 0) then
    idate=my_nint(vals(i_004001))*10000+my_nint(vals(i_004002))*100+my_nint(vals(i_004003))
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(i_004004 /= 0 .and. i_004005 /= 0 .and. i_004006 /= 0) then
    itime=my_nint(vals(i_004004))*10000+my_nint(vals(i_004005))*100+my_nint(vals(i_004006))
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(i_005001 /= 0 ) then
    br=i_005001
  else
    print*,'Latitude is missing'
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
  else
    print*,'Longitude is missing'
    call bexit(2)
  ENDIF

  ival=0
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)



  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_ident)  = ibst
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  if(i_005001 /= 0 .and. i_006001 /= 0) then
    hdr(iobs,i_lat)     = vals(i_005001)        ! latitude
    hdr(iobs,i_lon)     = vals(i_006001)        ! longitude
  else
    print*,'Latitude/Longitude not found'
    call bexit(2)
  ENDIF
  hdr(iobs,i_stalt) = -nvind    ! station height
  hdr(iobs,i_numlev)  = number_of_levels! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF

!  hdr(iobs,i_sensor)= nvind
  hdr(iobs,i_satinst)=vals(i_002019)
  hdr(iobs,i_sensor)=hdr(iobs,i_satinst)

  if(feedback) then
!    Add summary quality control
     hdr(iobs,i_event1)=ishft(nint(vals(f_033220)),-1)
     hdr(iobs,i_blacklist)=ishft(nint(vals(f_033232)),-1)
     hdr(iobs,i_event2)=ishft(nint(vals(f_033227)),-1)
     hdr(iobs,i_status)=ishft(nint(vals(f_033233)),-1)
  end if

      
      

!     Set body table 

  number_of_ak_levels = vals(i_015043_fixed)

  if (number_of_ak_levels .gt. MAX_AK_LEVELS) then
     print*,'Number of averaging kernel levels (',number_of_ak_levels, &
            ') is greater than allowed maximum of ',MAX_AK_LEVELS
     call bexit(2)
  end if
 
  entry_number=0
  inc = 7 + (2 * number_of_ak_levels)  ! Assumes number of averaging kernel levels is the same
                                       ! for all profile layers within the BUFR subset
  start=i_010040 + 2 - inc  ! Add 2 to get to start of loop over levels

  if(feedback) then
     f_start=f_001032-1
     f_inc=2
  end if

  number_of_levels_1=nint(vals(i_010040))

!     Loop through all levels
!     ------------------------

  do k=1,number_of_levels_1

    start=start+inc

    if(feedback) then
       f_start=f_start+3
    end if


    B_index = 0
    i_007004=0
    i_008090=0
    i_015021=0
    i_015043=0


    do iy=start,start+inc-1
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          if(B_list(ix) == 007004 .and. i_007004 == 0 ) i_007004=B_index(ix)
          if(B_list(ix) == 008090 .and. i_008090 == 0 ) i_008090=B_index(ix)
          if(B_list(ix) == 015021 ) i_015021=B_index(ix)
          if(B_list(ix) == 015043 ) i_015043=B_index(ix)
        ENDIF
      ENDDO
    ENDDO

    if(feedback) then
       do iy=f_start,f_start+f_inc
          if(kboxr(iy) == 007004) f_007004=iy
          if(kboxr(iy) == 015021) f_015021=iy
       end do
    end if
      

!     Loop through variables
!     ----------------------

    do j=1,size(B_list)

      if(B_index(j) == 0) cycle


      select case( B_list(j))

      case( 015021)

!          Scaled integrated mass density
!          ------------------------------

        jobs=jobs+1
        entry_number=entry_number+1

        ! Set varno depending on chemical species
        select case ( nint(vals(i_008043)) )
        case(5)  ! Nitrogen dioxide
           val = g_grg1
        case(8)  ! Sulphur dioxide
           val = g_grg2
        case(4)  ! Carbon monoxide
           val = g_grg3
        case(7)  ! Formaldehyde
           val = g_grg4
        case(0)  ! Ozone
           val = g_grg5
        case default
           print*,''
           call bexit(2)
        end select

        body(jobs,j_varno)  = val
        body(jobs,j_vertco_type) = g_pressure

        br=i_015021
        ival=0
        irval=0

        skip=27
        width=2
        call sbyte(irval,ival,skip,width)
        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        body(jobs,j_press)=vals(i_007004)
        body(jobs,j_press_rl)=vals(i_007004+1)
        body(jobs,j_obsvalue)=vals(i_015021) * (10.0**vals(i_008090))
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

!          Height in aux_1
        body(jobs,j_aux_1)=-nvind
        body(jobs,j_nlayer)=k

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = vals(i_015021+klen) * (10.0**vals(i_008090+klen))
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind
        errstat(jobs, m_obs_ak_error   ) = vals(i_015021+2*klen) * (10.0**vals(i_008090+2*klen))

        if (number_of_ak_levels .ne. vals(i_015043)) then
           print*,'Number of averaging kernel levels differs between atmospheric layers'
           call bexit(2)
        end if

        reo3_body(jobs,idx_reo3_body%m_nak) = number_of_ak_levels
        iakpos = i_015043 + 1  ! Add 1 for delayed replication factor
        ! Loop over averaging kernel levels
        do iak = 1, number_of_ak_levels
           iakpos = iakpos + 1
           reo3_body(jobs,idx_reo3_body%m_pak(iak)) = vals(iakpos)  ! Pressure
           iakpos = iakpos + 1
           reo3_body(jobs,idx_reo3_body%m_wak(iak)) = vals(iakpos)  ! Averaging kernel value
           iappos = i_015008_apfirst + ((iak - 1) * iapinc)
           reo3_body(jobs,idx_reo3_body%m_apak(iak)) = vals(iappos) * (10.0**vals(iappos-1))   ! A priori value, 
                                                                                                       ! converted into mass mixing ratio
        end do


      if(feedback) then

!        departures
!        ----------

         body(jobs,j_obsvalue)=vals(f_015021)

         body(jobs,j_an_depar)= vals(f_015021+(f_obs_an -1)*klen)
         body(jobs,j_fg_depar)= vals(f_015021+(f_obs_fg -1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_015021+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_015021+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_015021+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_015021+(f_update(4,izz)-1)*klen)
         ENDDO


!        quality control
!        ---------------

         iqcv=0
         if(abs(vals(f_015021) - rvind) > eps)then
           iqc=nint(vals(f_015021+(f_033209 -1)*klen))
           call sbyte(iqcv,iqc,28,4)
           iqc=nint(vals(f_015021+(f_033208 -1)*klen))
           call sbyte(iqcv,iqc,24,4)
           iqc=nint(vals(f_015021+(f_033207 -1)*klen))
           call sbyte(iqcv,iqc,20,4)
           iqc=nint(vals(f_015021+(f_033206 -1)*klen))
           call sbyte(iqcv,iqc,16,4)
           iqc=nint(vals(f_015021+(f_033205 -1)*klen))
           call sbyte(iqcv,iqc,12,4)
           body(jobs,j_anflag)    =iqcv
           body(jobs,j_event1)    =ishft(nint(vals(f_015021+(f_033236 -1)*klen)),-1)
           body(jobs,j_blacklist) =ishft(nint(vals(f_015021+(f_033249 -1)*klen)),-1)
           body(jobs,j_event2)    =ishft(nint(vals(f_015021+(f_033245 -1)*klen)),-1)
         else
           body(jobs,j_anflag)    = 0
           body(jobs,j_event1)    = 0
           body(jobs,j_blacklist) = 0
           body(jobs,j_event2)    = 0
         end if


         if(abs(vals(f_015021)-rvind) > eps ) then
            iqcv=0
            iqc=ishft(nint(vals(f_015021+(f_033234 -1)*klen)),-1)
            call sbyte(iqcv,iqc,28,4)
            body(jobs,j_status)    =iqcv
         else
            body(jobs,j_status)    = 0
         end if

         if(abs(vals(f_015021+(f_033250 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_1)=vals(f_015021+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)= 0
         end if
         if(abs(vals(f_015021+(f_033251 -1)*klen)-rvind) > eps ) then
            body(jobs,j_fg_check_2)=vals(f_015021+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)= 0
         end if


!        first order statistics
!        ----------------------

         errstat(jobs, m_final_obs_error) = vals(f_015021+(f_final_obs_error -1)*klen)
         errstat(jobs, m_obs_error      ) = vals(f_015021+(f_obs_error -1)*klen)
         errstat(jobs, m_repres_error   ) = vals(f_015021+(f_repres_error -1)*klen)
         errstat(jobs, m_pers_error     ) = vals(f_015021+(f_pers_error -1)*klen)
         errstat(jobs, m_fg_error       ) = vals(f_015021+(f_fg_error -1)*klen)

      end if


      case default


      end select

    ENDDO   ! 1 to number of variables

  ENDDO   ! 1 to number of levels


!     Set reo3 table

  kobs=kobs+1
      
  reo3(kobs,idx_reo3%l_retrsource)      =vals(i_001211)
  reo3(kobs,idx_reo3%l_instrument_type) = vals(i_002019)
  reo3(kobs,idx_reo3%l_product_type)    = vals(i_002172)
  reo3(kobs,idx_reo3%l_lat_fovcorner_1) = vals(i_027001)
  reo3(kobs,idx_reo3%l_lat_fovcorner_2) = vals(i_027001+2)
  reo3(kobs,idx_reo3%l_lat_fovcorner_3) = vals(i_027001+4)
  reo3(kobs,idx_reo3%l_lat_fovcorner_4) = vals(i_027001+6)
  reo3(kobs,idx_reo3%l_lon_fovcorner_1) = vals(i_028001)
  reo3(kobs,idx_reo3%l_lon_fovcorner_2) = vals(i_028001+2)
  reo3(kobs,idx_reo3%l_lon_fovcorner_3) = vals(i_028001+4)
  reo3(kobs,idx_reo3%l_lon_fovcorner_4) = vals(i_028001+6)
  reo3(kobs,idx_reo3%l_solar_elevation) = vals(i_007022)
  reo3(kobs,idx_reo3%l_fov            ) = vals(i_005043)
  reo3(kobs,idx_reo3%l_cloud_cover    ) = vals(i_020010)
  reo3(kobs,idx_reo3%l_cloud_top_press) = vals(i_020016)
  reo3(kobs,idx_reo3%l_quality_retrieval)=vals(i_033054)
  reo3(kobs,idx_reo3%l_number_layers  ) = vals(i_010040)
  reo3(kobs,idx_reo3%l_reo3_body  ) = -nvind
  reo3(kobs,idx_reo3%l_snow_ice_indicator  ) = -nvind
  reo3(kobs,idx_reo3%l_surface_type_indicator ) = vals(i_013040)
  reo3(kobs,idx_reo3%l_methane_correction ) = -nvind
  reo3(kobs,idx_reo3%l_surface_height ) = vals(i_010001)

  if(i == 1 ) then
    length=number_of_variables*number_of_levels
    reo3_body_offset=reo3_body_offset
    reo3(kobs,idx_reo3%l_reo3_body    ) = reo3_body_offset
    reo3(kobs,idx_reo3%l_reo3_body+1  ) = length
  else
    length=number_of_variables*number_of_levels
    reo3_body_offset=reo3_body_offset+length
    reo3(kobs,idx_reo3%l_reo3_body    ) = reo3_body_offset
    reo3(kobs,idx_reo3%l_reo3_body+1    ) = length
  end if
      
       

!     Update body length

  if(i == 1) then
    body_offset=body_offset
    bufr_offset=bufr_offset
    sat_offset=sat_offset
    errstat_offset=errstat_offset

    if(feedback) then
       do izz=1,number_of_updates
          update_offset(izz)=update_offset(izz)
       end do
    end if

    length=number_of_variables*number_of_levels

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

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
    sat_offset=sat_offset+1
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

    hdr(iobs,i_sat  )=sat_offset
    hdr(iobs,i_sat+1)=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    if(feedback) then
       do izz=1,number_of_updates
          hdr(iobs,im_update(izz))=update_offset(izz)
          hdr(iobs,im_update(izz)+1)=length
       end do
    end if


  ENDIF


  sat(iobs,k_satid           ) = ibst
  sat(iobs,k_satinst         ) = vals(i_002019)
  sat(iobs,k_solar_zenith    ) = -nvind
  sat(iobs,k_solar_azimuth   ) = -nvind
  sat(iobs,k_zenith          ) = -nvind
  sat(iobs,k_azimuth         ) = -nvind

  if(i == 1 ) then
    reo3_offset=reo3_offset 
    sat(iobs,k_reo3           ) = reo3_offset
    sat(iobs,k_reo3+1         ) = 1
  else
    reo3_offset=reo3_offset+1
    sat(iobs,k_reo3           ) = reo3_offset
    sat(iobs,k_reo3+1         ) = 1
  ENDIF

!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype)
     isensor = hdr(iobs, i_sensor)
     isatid = sat(iobs, k_satid)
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

where( sat(1:nrows_sat,1:ncols_sat) == rvind)
  sat(1:nrows_sat,1:ncols_sat)=-nvind
ENDWHERE

rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
deallocate(sat)

where( reo3(1:nrows_reo3,1:ncols_reo3) == rvind)
  reo3(1:nrows_reo3,1:ncols_reo3)=-nvind
ENDWHERE

rc = ODB_put(h, '@reo3', reo3, nrows_reo3, poolno=pool_number)
deallocate(reo3)

where( reo3_body(1:nrows_reo3_body,1:ncols_reo3_body) == rvind)
  reo3_body(1:nrows_reo3_body,1:ncols_reo3_body)=-nvind
ENDWHERE

rc = ODB_put(h, '@reo3_body', reo3_body, nrows_reo3_body, poolno=pool_number)
deallocate(reo3_body)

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

   if(allocated(update)) deallocate(update)
end if

if(allocated(nrows_update)) deallocate(nrows_update)
if(allocated(ncols_update)) deallocate(ncols_update)
if(allocated(update_offset))deallocate(update_offset)
if(allocated(f_update)) deallocate(f_update)
if(allocated(csgn)) deallocate(csgn)
if(allocated(values1)) deallocate(values1)


IF (LHOOK) CALL DR_HOOK('BUFR2ODB_GCH5',1,ZHOOK_HANDLE)

end subroutine bufr2odb_gch5
