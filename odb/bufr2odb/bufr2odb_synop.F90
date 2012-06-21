subroutine bufr2odb_synop(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_synop*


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
REAL(KIND=JPRB), allocatable :: errstat(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_errstat, ncols_errstat


!   Local variable


REAL(KIND=JPRB), parameter         :: eps=1.0E-6_JPRB
INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy,jj,iz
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


INTEGER(KIND=JPIM)                                :: i_001012, i_001013, i_002001
INTEGER(KIND=JPIM)                                :: i_001011, i_001001, i_001002, i_001005
INTEGER(KIND=JPIM)                                :: i_004001, i_004002, i_004003
INTEGER(KIND=JPIM)                                :: i_004004, i_004005
INTEGER(KIND=JPIM)                                :: i_005001, i_006001, i_005002, i_006002
INTEGER(KIND=JPIM)                                :: i_010003, i_010004, i_010051, i_010061
INTEGER(KIND=JPIM)                                :: i_011011, i_011012, i_012004, i_012006
INTEGER(KIND=JPIM)                                :: i_013003
INTEGER(KIND=JPIM)                                :: i_007001, i_007004
INTEGER(KIND=JPIM)                                :: i_013019, i_013020, i_013021
INTEGER(KIND=JPIM)                                :: i_013022, i_013023, i_013013, i_010197

INTEGER(KIND=JPIM)                                :: i_008024h
INTEGER(KIND=JPIM)                                :: i_operator
INTEGER(KIND=JPIM)                                :: i_bias
    
INTEGER(KIND=JPIM)                                :: i_010063, i_020001, i_020003, i_020004, i_022042
INTEGER(KIND=JPIM)                                :: i_020005, i_020010, i_020011, i_020012, i_020013
INTEGER(KIND=JPIM)                                :: i_020012z



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM)                                :: number_of_variables

INTEGER(KIND=JPIM), dimension(28)                 :: B_index
INTEGER(KIND=JPIM), dimension(28)                 :: B_list=(/001012, 001013,                 &
 & 010004, 010051, 010061, 010003, &
 & 012004, 012006, 011011, 011012, &
 & 013003, 013019, 013020, 013021, &
 & 013022, 013023, 013013, 007004, &
 & 010063, 020001, 020003, 020004, &
 & 022042, 020005, 020010, 020011, &
 & 020012, 020013/) 
INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval,ksec17
INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start
INTEGER(KIND=JPIM)                                :: ippcode
INTEGER(KIND=JPIM)                                :: time_period

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------



IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SYNOP',0,ZHOOK_HANDLE)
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

number_of_variables=26

if(ksec1(7) == 21 .or. ksec1(7) == 22 .or. &
 & ksec1(7) == 23 .or. ksec1(7) == 11 .or. &
 & ksec1(7) == 13 .or. ksec1(7) ==  9 .or. &
 & ksec1(7) == 19                          ) number_of_variables=25 
       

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


    i_001012=0
    i_001013=0
    i_001001=0
    i_001002=0
    i_001005=0
    i_002001=0
    i_001011=0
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
    i_007004=0
    i_010003=0
    i_010004=0
    i_010051=0
    i_010061=0
    i_012004=0
    i_012006=0
    i_013003=0
    i_011011=0
    i_011012=0
    i_013019=0
    i_013020=0
    i_013021=0
    i_013022=0
    i_013023=0
    i_013013=0
    i_010197=0

    i_008024h=0
    i_operator=0
    i_bias=0

    i_010063=0
    i_020001=0
    i_020003=0
    i_020004=0
    i_020005=0
    i_020010=0
    i_020011=0
    i_020012=0
    i_020013=0
    i_022042=0
    

    do ix=1,kbox 
      if(kboxr(ix) == 002001) i_002001=ix
      if(kboxr(ix) == 001011) i_001011=ix
      if(kboxr(ix) == 001012) i_001012=ix
      if(kboxr(ix) == 001013) i_001013=ix
      if(kboxr(ix) == 001005) i_001005=ix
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
      if(kboxr(ix) == 012004) i_012004=ix
      if(kboxr(ix) == 012006) i_012006=ix
      if(kboxr(ix) == 011011) i_011011=ix
      if(kboxr(ix) == 011012) i_011012=ix
      if(kboxr(ix) == 013019) i_013019=ix
      if(kboxr(ix) == 013020) i_013020=ix
      if(kboxr(ix) == 013021) i_013021=ix
      if(kboxr(ix) == 013022) i_013022=ix
      if(kboxr(ix) == 013023) i_013023=ix
      if(kboxr(ix) == 013013) i_013013=ix
      if(kboxr(ix) == 010003) i_010003=ix
      if(kboxr(ix) == 010004) i_010004=ix
      if(kboxr(ix) == 010051) i_010051=ix
      if(kboxr(ix) == 010061) i_010061=ix
      if(kboxr(ix) == 010197) i_010197=ix
    
      if(kboxr(ix) == 010063) i_010063=ix
      if(kboxr(ix) == 020001) i_020001=ix
      if(kboxr(ix) == 020003) i_020003=ix
      if(kboxr(ix) == 020004) i_020004=ix
      if(kboxr(ix) == 020005) i_020005=ix
      if(kboxr(ix) == 020010) i_020010=ix
      if(kboxr(ix) == 020011) i_020011=ix
      if(kboxr(ix) == 020012 .and. i_020012 == 0) i_020012=ix
      if(kboxr(ix) == 020013) i_020013=ix
      if(kboxr(ix) == 022042) i_022042=ix

   

!          verical coordinates

      if(kboxr(ix) == 007001) i_007001=ix         ! Height or altitude
      if(kboxr(ix) == 007004) i_007004=ix         ! Pressure level of standard level for high level stations


    ENDDO

    do ix=2,kapp
      i_operator=1+(ix-1)*klen
      if(kboxr(i_operator) == 225000) then
         k=(ix-1)*klen
         i_008024h=4+k
         if(nint(vals(i_008024h)) == 40) i_bias=ix ! index to bias column
      end if
    ENDDO

    B_index = 0

    do iy=1,kbox 
      do ix=1,size(B_list)
        if(kboxr(iy) == B_list(ix)) B_index(ix)=iy
      ENDDO
    ENDDO

  ENDIF

  if(i_001001 /= 0) then
!        Check for missing block and station number
    if(abs(vals(i_001001)-rvind) < eps .or. abs(vals(i_001002)-rvind) < eps) then
      print*,'Missing block and station number found.'
      print*,'This observation is skipped.'
      deallocate(errstat)
      deallocate(body)
      deallocate(hdr)
      deallocate(bufr)
      IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SYNOP',1,ZHOOK_HANDLE)
      return
    elseif(vals(i_001001) > 99. .or. vals(i_001002) > 999.) then
      print*,'Block number greater than 99/999.'
      print*,'The observation is skipped.'
      deallocate(errstat)
      deallocate(body)
      deallocate(hdr)
      deallocate(bufr)
      IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SYNOP',1,ZHOOK_HANDLE)
      return
    ENDIF

    ibst=my_nint(vals(i_001001)*1000+vals(i_001002))
    write(csgn(i),'(i5.5)',iostat=ios) ibst
    if(ios /= 0 ) then
      print*,'Internal write error.'
      print*,'The observation is skipped.'
      deallocate(errstat)
      deallocate(body)
      deallocate(hdr)
      deallocate(bufr)
      IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SYNOP',1,ZHOOK_HANDLE)
      return
    ENDIF
  elseif(i_001011 /= 0) then
    ibst=my_nint(vals(i_001011))/1000
    csgn(i)=cvals(ibst)
  elseif(i_001005 /= 0) then
    if(abs(vals(i_001005)-rvind) < eps ) then
       print*,'Missing buoy  dentifier found.'
       print*,'This observation is skipped.'
       deallocate(errstat)
       deallocate(body)
       deallocate(hdr)
       deallocate(bufr)
       IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SYNOP',1,ZHOOK_HANDLE)
       return
    end if
    ibst=my_nint(vals(i_001005))
    write(csgn(i),'(i5.5)') ibst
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
  if(ktdlst(1) == 307007 ) then
    ksec17=5
    do k=1,ktdlen
      if(ktdlst(k) == 013022) ksec17=6
      if(ktdlst(k) == 013021) ksec17=7
      if(ktdlst(k) == 013020) ksec17=8
    ENDDO
  elseif(ktdlst(1) == 307005) then
    do k=1,ktdlen
      if(ktdlst(k) == 013022) ksec17=16
      if(ktdlst(k) == 013021) ksec17=17
      if(ktdlst(k) == 013020) ksec17=18
    ENDDO
  ENDIF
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
  hdr(iobs,i_varno_presence)=950          ! presence of variables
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
  if(i_010197 /= 0 ) then
    hdr(iobs,i_anemoht)=vals(i_010197)
  else
    hdr(iobs,i_anemoht)=-nvind
  ENDIF
  hdr(iobs,i_station_type)= vals(i_002001) ! type of station

  ippcode=0


  entry_number=0

  do j=1,size(B_list)

    if(B_index(j) == 0) cycle


    select case( B_list(j))

    case( 001013)

!          Ship speed

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_vs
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

      br=i_001013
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
      else
        body(jobs,j_press)=0.0_JPRB
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_001013)
      ippcode=0
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 001012)

!          Ship direction

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_ds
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

      br=i_001012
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
      else
        body(jobs,j_press)=0.0_JPRB
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_001012)
      ippcode=0
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind



    case( 011011)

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

      br=i_011011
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
      body(jobs,j_obsvalue)=vals(i_011011)
      body(jobs,j_ppcode)=ippcode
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


      br=i_011012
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
      body(jobs,j_obsvalue)=vals(i_011012)
      body(jobs,j_ppcode)=ippcode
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
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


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
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

    case( 012004)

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

      br=i_012004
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
      body(jobs,j_obsvalue)=vals(i_012004)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

  
    case( 012006)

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

      br=i_012006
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
      body(jobs,j_obsvalue)=vals(i_012006)
      body(jobs,j_ppcode)=ippcode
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
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

    case( 013019:013023)

!          Rain
!          ----

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_rr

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

      do k=1,5
        if(i_013019 /= 0)  then
          br=i_013019       ! over 1 hour
          time_period=1
        elseif(i_013020 /= 0) then
          br=i_013020       !      3
          time_period=3
        elseif(i_013021 /= 0) then
          br=i_013021       !      6
          time_period=6
        elseif(i_013022 /= 0) then
          br=i_013022       !     12
          time_period=12
        elseif(i_013023 /= 0) then
          br=i_013023       !     24
          time_period=24
        ENDIF
      ENDDO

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
      body(jobs,j_obsvalue)=vals(br)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

!          Rain time period
!          -----------------


      jobs=jobs+1
      entry_number=entry_number+1

      val= g_trtr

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
      body(jobs,j_obsvalue)=time_period
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

    case( 013013)

!          Snow depth
!          -----------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_sdepth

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

      br=i_013013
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
      body(jobs,j_obsvalue)=vals(i_013013)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

!          Snow fall reserved
!          ------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_sfall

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
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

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
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind
      if(i_bias /= 0) then
!        body(jobs,j_biascorr)=vals(i_010004+(i_bias-1)*kel)  ! add biascorrection
         body(jobs,j_biascorr)=vals(i_010004+(i_bias-1)*klen)  ! add biascorrection
      else
         body(jobs,j_biascorr)=-nvind
      end if

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

      if(i_007004 /= 0) then

!             High level station 

!             Pressure level to which pressure is reduced
!             -------------------------------------------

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

        br=i_007004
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
          body(jobs,j_press)=vals(i_010003)
          ippcode=nvind
          if(my_nint(vals(i_010003)) == my_nint( 500*9.8065_JPRB)) ippcode=4
          if(my_nint(vals(i_010003)) == my_nint(1000*9.8065_JPRB)) ippcode=5
          if(my_nint(vals(i_010003)) == my_nint(2000*9.8065_JPRB)) ippcode=6
          if(my_nint(vals(i_010003)) == my_nint(3000*9.8065_JPRB)) ippcode=7
          if(my_nint(vals(i_010003)) == my_nint(4000*9.8065_JPRB)) ippcode=8
        else
          body(jobs,j_press)=0.0_JPRB
          ippcode=0
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_007004)
        body(jobs,j_ppcode)=ippcode
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

!             Geopotential
!             -----------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_z

        body(jobs,j_varno)  = val
        if(i_007001 /= 0 ) then
          body(jobs,j_vertco_type) = g_pressure
          br=i_007001
        else
          body(jobs,j_vertco_type) = g_pressure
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

        br=i_010003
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
          body(jobs,j_press)=vals(i_007004)

          select case (my_nint(vals(i_007004)))
          case( 100000)
            ippcode=10
          case( 92500)
            ippcode=12
          case( 85000)
            ippcode=2
          case( 70000)
            ippcode=3
          case( 50000)
            ippcode=11
          case( 90000)
            ippcode=9
          case default
            ippcode=nvind
          end select

        else
          body(jobs,j_press)=vals(i_007001)
          ippcode=0
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_010003)
        body(jobs,j_ppcode)=ippcode
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

      ENDIF

      if(i_010051 /=0 ) then

!             MSL pressure
!             ------------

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
        if( br /= 0) then
          if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
          if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
          if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
          if(vals(br+klen) <= 23) ival= 3
        ENDIF

        call sbyte(irval,ival,skip,width)

        br=i_010051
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
          body(jobs,j_press)=0.0_JPRB   
          ippcode=0
        else
          body(jobs,j_press)=0.0_JPRB
          ippcode=0
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=vals(i_010051)
        body(jobs,j_ppcode)=ippcode
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind
        if(i_bias /= 0) then
!          body(jobs,j_biascorr)=vals(i_010051+(i_bias-1)*kel)
           body(jobs,j_biascorr)=vals(i_010051+(i_bias-1)*klen)
        else
           body(jobs,j_biascorr)=-nvind
        end if

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind


!             Geopotential
!             -----------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_z
   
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
        if( br /=0) then
          if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
          if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
          if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
          if(vals(br+klen) <= 23) ival= 3
        ENDIF

        call sbyte(irval,ival,skip,width)

        br=i_010003
        ival=0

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
        body(jobs,j_obsvalue)=-nvind
        body(jobs,j_ppcode)=ippcode
        body(jobs,j_an_depar)=-nvind
        body(jobs,j_fg_depar)=-nvind
        body(jobs,j_fg_check_1)=-nvind
        body(jobs,j_fg_check_2)=-nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind

      ENDIF


    case( 010061)

!          3 hour pressure change
!          ----------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_ptend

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF
            
      call sbyte(irval,ival,skip,width)

      br=i_010061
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_010061)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 010063)
!        Characteristics of pressure change
!        ----------------------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_cpt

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF
           
      call sbyte(irval,ival,skip,width)

      br=i_010063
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_010063)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind



    case( 020001)
!        Visibility
!        ----------


      jobs=jobs+1
      entry_number=entry_number+1

      val= g_vv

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020001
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020001)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020003)
!        Present weather
!        ---------------
      jobs=jobs+1
      entry_number=entry_number+1

      val= g_ww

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020003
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020003)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020004)
!        Past weather 1
!        --------------
      jobs=jobs+1
      entry_number=entry_number+1

      val= g_w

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020004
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020004)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020005)
!        Past weather 2
!        --------------
      jobs=jobs+1
      entry_number=entry_number+1

      val= g_w2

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020005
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020005)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020010)
!        Cloud cover total
!        -----------------
      jobs=jobs+1
      entry_number=entry_number+1

      val= g_n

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020010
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020010)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020011)
!        Cloud amount
!        ------------
      jobs=jobs+1
      entry_number=entry_number+1

      val= g_nn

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020011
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020011)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020013)
!        Height of base of cloud
!        -----------------------
      jobs=jobs+1
      entry_number=entry_number+1

      val= g_nh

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020013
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020013)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case( 020012)
!        Cloud type
!        ----------
      i_020012z=i_020012-1
      do iz=1,3
      i_020012z=i_020012z+1
      jobs=jobs+1
      entry_number=entry_number+1

      val=0
      if(iz == 1) val= g_cl
      if(iz == 2) val= g_cm
      if(iz == 3) val= g_ch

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_020012z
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_020012z)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

      end do

    case( 022042)
!        Sea water temperature
!        ---------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_tsts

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
      if(br /=0) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23) ival= 3
      ENDIF

      call sbyte(irval,ival,skip,width)

      br=i_022042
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
        body(jobs,j_press)=0
        ippcode=0
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(i_022042)
      body(jobs,j_ppcode)=ippcode
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


    case default


    end select

  ENDDO   ! 1 to number of variables


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    bufr_offset=bufr_offset
    errstat_offset=errstat_offset

    length=number_of_variables

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  else
    length=number_of_variables
    body_offset=body_offset+length
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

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

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)



IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SYNOP',1,ZHOOK_HANDLE)

end subroutine bufr2odb_synop
