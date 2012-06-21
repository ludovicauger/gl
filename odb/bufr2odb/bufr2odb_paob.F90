subroutine bufr2odb_paob(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_paob*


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


INTEGER(KIND=JPIM)                 :: i,ix,ii,iii,n,j,k,iy,ik
INTEGER(KIND=JPIM)                 :: narg
INTEGER(KIND=JPIM)                 :: ic
INTEGER(KIND=JPIM)                 :: ir
INTEGER(KIND=JPIM)                 :: iunit
INTEGER(KIND=JPIM)                 :: ierr
INTEGER(KIND=JPIM)                 :: ibst
INTEGER(KIND=JPIM)                 :: iword
INTEGER(KIND=JPIM)                 :: kel
INTEGER(KIND=JPIM)                 :: ist
INTEGER(KIND=JPIM)                 :: iend
INTEGER(KIND=JPIM)                 :: nbytpw
INTEGER(KIND=JPIM)                 :: iret
INTEGER(KIND=JPIM)                 :: idate
INTEGER(KIND=JPIM)                 :: itime


INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM), parameter                     :: number_of_variables=3

INTEGER(KIND=JPIM), dimension(17)                 :: B_header_idx
INTEGER(KIND=JPIM), dimension(17)                 :: B_header=(/001007, 004001, 004002, 004003, 004004, &
 & 004005, 004006, 005001, 006001, 005002, &
 & 006002, 010051, 012007, 007002, 007003, &
 & 007004, 010004/) 

INTEGER(KIND=JPIM)                                :: i_001007  , i_004001  , i_004002  , i_004003  , i_004004   
INTEGER(KIND=JPIM)                                :: i_004005  , i_004006  , i_005001  , i_006001  , i_005002   
INTEGER(KIND=JPIM)                                :: i_006002  , i_010051  , i_012007  , i_007002  , i_007003
INTEGER(KIND=JPIM)                                :: i_007004  , i_010004

INTEGER(KIND=JPIM), dimension( 2)                 :: B_index
INTEGER(KIND=JPIM), dimension( 2)                 :: B_list=(/ 010051, 012007 /)

INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval
INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start

character(len=256), dimension(:), allocatable :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout)    :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_PAOB',0,ZHOOK_HANDLE)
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

if(.not.allocated(csgn)) allocate(csgn(ksec3(3)))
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

    B_header_idx = 0

    i_001007=0
    i_004001=0
    i_004002=0
    i_004003=0
    i_004004=0
    i_004005=0
    i_004006=0
    i_005001=0
    i_006001=0
    i_005002=0
    i_006002=0
    i_010051=0
    i_012007=0
    i_007002=0
    i_007003=0
    i_007004=0
    i_010004=0


    do ix=1,size(B_header_idx)

      if(B_header(ix) == 001007) i_001007=ix
      if(B_header(ix) == 004001) i_004001=ix
      if(B_header(ix) == 004002) i_004002=ix
      if(B_header(ix) == 004003) i_004003=ix
      if(B_header(ix) == 004004) i_004004=ix
      if(B_header(ix) == 004005) i_004005=ix
      if(B_header(ix) == 004005) i_004006=ix
      if(B_header(ix) == 005001) i_005001=ix
      if(B_header(ix) == 006001) i_006001=ix
      if(B_header(ix) == 005002) i_005002=ix
      if(B_header(ix) == 006002) i_006002=ix
      if(B_header(ix) == 010051) i_010051=ix
      if(B_header(ix) == 012007) i_012007=ix
      if(B_header(ix) == 007002) i_007002=ix
      if(B_header(ix) == 007003) i_007003=ix
      if(B_header(ix) == 007004) i_007004=ix
      if(B_header(ix) == 010004) i_010004=ix


      do iy=1,kbox
        if(B_header(ix) == kboxr(iy)) then
          B_header_idx(ix)=iy
          exit
        ENDIF
      ENDDO
    ENDDO

    B_index = 0

    do ix=1,size(B_list)
      do iy=1,kbox
        if(kboxr(iy) == B_list(ix)) then
          B_index(ix)=iy
          exit
        ENDIF
      ENDDO
    ENDDO


  ENDIF




!     Create hdr
!     ---------

!     if(B_header_idx(i_001007)  /= 0) then
!        ibst=my_nint(vals(B_header_idx(i_001007)))         ! satellite identifier
  csgn(i)='PAOB'
!     else
  ibst=nvind                                      ! satellite identifier set to missing value
!     end if


  if(B_header_idx(i_004001) /= 0 .and. B_header_idx(i_004002) /= 0 .and. B_header_idx(i_004003) /= 0) then
    idate=my_nint(vals(B_header_idx(i_004001)))*10000+my_nint(vals(B_header_idx(i_004002)))*100 &
     & +my_nint(vals(B_header_idx(i_004003))) 
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(B_header_idx(i_004004) /= 0 .and. B_header_idx(i_004005) /= 0) then
    itime=my_nint(vals(B_header_idx(i_004004)))*10000+my_nint(vals(B_header_idx(i_004005)))*100
    if(B_header_idx(i_004006) /= 0 ) then
      itime=itime+int(vals(B_header_idx(i_004006)))
    ENDIF
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(B_header_idx(i_005001) /= 0 ) then
    br=B_header_idx(i_005001)
  elseif(B_header_idx(i_005002) /= 0 ) then
    br=B_header_idx(i_005002)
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

  if(B_header_idx(i_006001) /= 0 ) then
    br=B_header_idx(i_006001)
  elseif(B_header_idx(i_006002) /= 0 ) then
    br=B_header_idx(i_006002)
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



  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_ident)   = ibst            ! satellite ident
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  if(B_header_idx(i_005001) /= 0 .and. B_header_idx(i_006001) /= 0) then
    hdr(iobs,i_lat)     = vals(B_header_idx(i_005001))        ! latitude
    hdr(iobs,i_lon)     = vals(B_header_idx(i_006001))        ! longitude
  elseif(B_header_idx(i_005002) /= 0 .and. B_header_idx(i_006002) /= 0) then
    hdr(iobs,i_lat)     = vals(B_header_idx(i_005002))        ! latitude
    hdr(iobs,i_lon)     = vals(B_header_idx(i_006002))        ! longitude
  else
    print*,'Latitude/Longitude not found'
    call bexit(2)
  ENDIF
  hdr(iobs,i_varno_presence)=10         ! presence of variables
  hdr(iobs,i_numlev)  = 1               ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF


  entry_number=0

  do j=1,size(B_list)

    if(B_index(j) == 0) cycle


    select case( B_list(j))

    case( 010051)

!          Surface pressure msl
!          --------------------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_ps
      body(jobs,j_varno)  = val
      body(jobs,j_vertco_type) = g_gpheight

      ival=0
      irval=0

      skip=27
      width=2
      call sbyte(irval,ival,skip,width)
      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      body(jobs,j_press)=0.0_JPRB            ! height =0 sea surface
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=vals(B_header_idx(i_010051))   ! msl pressure
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind


!          add reserved geopotential

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_z
      body(jobs,j_varno)  = val
      body(jobs,j_vertco_type) = g_gpheight

      ival=0
      irval=0

      skip=27
      width=2
      call sbyte(irval,ival,skip,width)
      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      body(jobs,j_press)=0.0_JPRB            ! height =0 sea surface
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind     ! geopotential
      body(jobs,j_an_depar)=-nvind
      body(jobs,j_fg_depar)=-nvind
      body(jobs,j_fg_check_1)=-nvind
      body(jobs,j_fg_check_2)=-nvind

      errstat(jobs, m_final_obs_error) = -nvind
      errstat(jobs, m_obs_error      ) = -nvind
      errstat(jobs, m_repres_error   ) = -nvind
      errstat(jobs, m_pers_error     ) = -nvind
      errstat(jobs, m_fg_error       ) = -nvind

    case( 012007)

!          Virtual Temperature
!          -----------

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_vt

      body(jobs,j_varno)  = val
      if(B_header_idx(i_007004)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
      else
        print*,'Pressure layer not found'
        call bexit(2)
      ENDIF

      br=B_header_idx(i_012007)
      ival=0
      irval=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23) ival= 3


      skip=27
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(i_007004) /= 0) then
!             define pressure layer
        body(jobs,j_press)   =vals(B_header_idx(i_007004)  )
        body(jobs,j_press_rl)=vals(B_header_idx(i_007004)+1)
      ENDIF
      body(jobs,j_obsvalue)=vals(B_header_idx(i_012007))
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


ENDDO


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

where( body(1:nrows_body,1:ncols_body) == rvind)
  body(1:nrows_body,1:ncols_body)=-nvind
ENDWHERE

rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
deallocate(body)


rc = ODB_put(h, '@bufr', bufr, nrows_bufr, poolno=pool_number)
deallocate(bufr)

!   rc = ODB_put(h, '@bufr_tables', bufr_tables, nrows_bufr_tables, poolno=pool_number)
!    deallocate(bufr_tables)



return 
IF (LHOOK) CALL DR_HOOK('BUFR2ODB_PAOB',1,ZHOOK_HANDLE)

end subroutine bufr2odb_paob
