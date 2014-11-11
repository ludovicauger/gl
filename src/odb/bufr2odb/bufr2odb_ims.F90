subroutine bufr2odb_ims(h,message_number,thinning,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_ims*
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
REAL(KIND=JPRB), allocatable :: errstat(:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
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
INTEGER(KIND=JPIM)                 :: iqcv, iqc
INTEGER(KIND=JPIM)                 :: izz, iz, ios
integer(kind=jpim)                 :: kout, igroupid, isatid, &
                                    & ibufrtype,isubtype,iobstype,icodetype,&
                                    & isensor,ireportype,isatinst
integer(kind=jpim), save           :: j_total_nesdis=0
integer(kind=jpim), save           :: j_remaining_subset=0
INTEGER(KIND=JPIM)                 :: i_subset

CHARACTER(LEN=4)                   :: c_up_no

!-------------------------------------------------------------------------------------------------



INTEGER(KIND=JPIM)                                :: val
INTEGER(KIND=JPIM), parameter                     :: number_of_variables=2  ! snow_depth and binary snow cover

INTEGER(KIND=JPIM), dimension(11)                 :: B_header_idx
INTEGER(KIND=JPIM), dimension(11)                 :: B_header=(/004001, 004002, 004003, 004004, &
 & 004005, 004006, 005001, 006001, &
 & 007004, 007007, 020065/) 

INTEGER(KIND=JPIM)                                :: i_004001  , i_004002  , i_004003  , i_004004   
INTEGER(KIND=JPIM)                                :: i_004005  , i_004006  , i_005001  , i_006001  
INTEGER(KIND=JPIM)                                :: i_007004  , i_007007  , i_020065 

INTEGER(KIND=JPIM), dimension( 1)                 :: B_index
INTEGER(KIND=JPIM), dimension( 1)                 :: B_list=(/ 020065 /)

INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval
INTEGER(KIND=JPIM)                                :: body_offset, length, errstat_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start

character(len=256), dimension(:), allocatable     :: csgn

! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)   :: h
INTEGER(KIND=JPIM)              , intent(inout)   :: message_number
INTEGER(KIND=JPIM)              , intent(inout)   :: kerr
INTEGER(KIND=JPIM)              , intent(inout)      :: thinning

REAL(KIND=JPRB)                                   :: ZHOOK_HANDLE

LOGICAL                                            :: Lwrong_report, Lunknown_reportype, Lfirst_subset

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_IMS',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0

Lwrong_report = .false. ! we assume all reports are correct
Lunknown_reportype=.false.
Lfirst_subset=.true.

ibufrtype = nvind
isubtype = nvind
iobstype = nvind
icodetype = nvind
isensor = nvind
isatinst = nvind
isatid = nvind

ierr=0
ksec1(7)=0
iword=kbufl/nbytpw+1
call bus012(iword,kbuff,ksup,ksec0,ksec1,ksec2,ierr)
if(ierr /= 0) then
  print*,'bus012 : ierr=',ierr
  call bexit(2)
ENDIF

! Set partial expansion

kreq(1)=2
kreq(2)=0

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


body_offset=nrows_body
sequence_number=nrows_hdr
errstat_offset=nrows_errstat

!-- Create poolno=pool_number


!-- hdr

number_of_subsets=0
do i=1, ksec3(3)
  if (mod(j_total_nesdis+i-1,thinning) /= 0) cycle
  number_of_subsets=number_of_subsets+1
enddo

if (number_of_subsets .eq.0) then
  j_total_nesdis=j_total_nesdis+ksec3(3)
  j_remaining_subset=j_remaining_subset+ksec3(3)
  IF (LHOOK) CALL DR_HOOK('BUFR2ODB_IMS',1,ZHOOK_HANDLE)

else
  nrows_hdr =number_of_subsets  ! number of possitions or times = number of sub-sets

  if(.not. allocated(hdr))  allocate(hdr(nrows_hdr, 0:ncols_hdr))
  hdr=0

  nrows_body=number_of_variables*number_of_subsets  ! redefine nrows_body to numbers of variables

  if(.not. allocated(body)) allocate(body(nrows_body, 0:ncols_body))
  body=0

  nrows_errstat=number_of_variables*number_of_subsets
  if(.not. allocated(errstat)) allocate(errstat(nrows_errstat,0:ncols_errstat))
  errstat=-nvind

  if(.not.allocated(csgn)) allocate(csgn(ksec3(3)))
  csgn=' '


!           6. Resolve bit map
!              ---------------


  i_subset=0
  do i=1,ksec3(3)   !  1 to number of subsets

    i_subset = i_subset + 1
    

    ierr=0
    call bubox(i,ksup,kel,ktdexp,cnames,cunits,kvals,values, &
     & kbox,kapp,klen,kboxr,vals,cboxn,cboxu,ierr) 
    if(ierr /= 0) then
      print*,'bubox error'
      call bexit(2)
    ENDIF


    if (mod(j_total_nesdis+i-1,thinning) /= 0) cycle


    if( Lfirst_subset ) then

      B_header_idx = 0

      i_004001=0
      i_004002=0
      i_004003=0
      i_004004=0
      i_004005=0
      i_004006=0
      i_005001=0
      i_006001=0
      i_020065=0
      i_007004=0
      i_007007=0
 
      do ix=1,kbox
        if(kboxr(ix) ==001032) then
           ik=ix
          exit
        end if
      ENDDO


      do ix=1,size(B_header_idx)

        if(B_header(ix) == 004001) i_004001=ix
        if(B_header(ix) == 004002) i_004002=ix
        if(B_header(ix) == 004003) i_004003=ix
        if(B_header(ix) == 004004) i_004004=ix
        if(B_header(ix) == 004005) i_004005=ix
        if(B_header(ix) == 004006) i_004006=ix
        if(B_header(ix) == 005001) i_005001=ix
        if(B_header(ix) == 006001) i_006001=ix
        if(B_header(ix) == 007007) i_007007=ix
        if(B_header(ix) == 020065) i_020065=ix
        if(B_header(ix) == 007004) i_007004=ix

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




    iobs=iobs+1
    sequence_number=sequence_number+1 


!     Create hdr
!     ---------

    csgn(i)='IMS'
    ibst=nvind                                      ! satellite identifier set to missing value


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
    hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
    hdr(iobs,i_stalt) = vals(B_header_idx(i_007007))    ! station height
    if(B_header_idx(i_005001) /= 0 .and. B_header_idx(i_006001) /= 0) then
      hdr(iobs,i_lat)     = vals(B_header_idx(i_005001))        ! latitude
      hdr(iobs,i_lon)     = vals(B_header_idx(i_006001))        ! longitude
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


!*AF set obstype,codetype as we now what we want
     kout=0
     ibufrtype = hdr(iobs, i_bufrtype)
     isubtype = hdr(iobs, i_subtype)
     iobstype = -nvind
     icodetype = -nvind
     
!*AF     call buf2cmat_new(kout,ibufrtype, isubtype, iobstype, icodetype) 
     iobstype = 18
     icodetype = 18
     isensor = nvind
     isatid = nvind
!*AF set other MARS keys
     ireportype = -nvind
     igroupid = -nvind
     call map_reportype(igroupid, isatid, &
                      & ibufrtype,isubtype,iobstype,icodetype,isensor,ireportype,isatinst)
!*AF reportype/groupid
     ireportype = 40001
     igroupid = 41
     hdr(iobs,i_obstype) = iobstype
     hdr(iobs,i_codetype) = icodetype
     hdr(iobs,i_reportype) = ireportype
     hdr(iobs,i_groupid) = igroupid
     if (ireportype == -nvind) then

     if (.not. Lunknown_reportype) then
       open(unit=88, form='formatted', file='unknown_reportype',status='unknown', position='append')
     endif
     write(88,*) '***********************************************************'
     write(88,*) '*                                                         *'
     write(88,*) '*         ERROR! Your reportype is unknown!               *'
     write(88,*) '*         Bufrtype  = ', ibufrtype
     write(88,*) '*         Subtype   = ', isubtype
     write(88,*) '*         Obstype   = ', iobstype
     write(88,*) '*         Codetype  = ', icodetype
     write(88,*) '*         Sensor    = ', isensor
     write(88,*) '*         Satellite instrument = ', isatinst
     write(88,*) '*         Satellite identifier = ', isatid
     write(88,*) '*         YOUR DATA CANNOT BE USED IN IFS                 *'
     write(88,*) '*         To fix your problem:                            *'
     write(88,*) '*          - Remove this data from your bufr file         *'
     write(88,*) '*          - Add a new reportype in the ODB governance    *'
     write(88,*) '*            database                                     *'
     write(88,*) '*                                                         *'
     write(88,*) '*         PLEASE CONTACT THE ODB GOVERNANCE GROUP         *'
     write(88,*) '*                                                         *'
     write(88,*) '***********************************************************'
     Lunknown_reportype=.TRUE.
   endif

!*AF END 

  entry_number=0

  do j=1,size(B_list)

    if(B_index(j) == 0) cycle


    select case( B_list(j))

    case( 020065)

!          Binary snow cover
!          --------------------

      jobs=jobs+1
      entry_number=entry_number+1

      body(jobs,j_varno)  = g_binary_snow_cover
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
      body(jobs,j_obsvalue)=vals(B_header_idx(i_020065))/100.0_JPRB   ! binary snow cover

! Add snow depth variable (to be used in the surface analysis (when  binary snow cover is 0 only)

      entry_number=entry_number+1
      jobs=jobs+1

      body(jobs,j_varno)  = g_sdepth 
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
      if (vals(B_header_idx(i_020065)) .eq. 0) then ! if no snow then snow_depth is 0.0 else we do not know (set to missing)
        body(jobs,j_obsvalue)= 0.0_JPRB
      else
        body(jobs,j_obsvalue)= 0.05_JPRB ! 100 % binary snow cover corresponds to a minimum of 0.05m of snow depth 
      endif

    case default


    end select

  ENDDO   ! 1 to number of variables


!     Update body length

  if(Lfirst_subset) then
    body_offset=body_offset
    errstat_offset=errstat_offset

    length=number_of_variables

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length
         
    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    Lfirst_subset=.false.
  else
    length=number_of_variables
    body_offset=body_offset+length
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

  ENDIF


ENDDO


!   Write data into ODB
!   -------------------



where(hdr(1:nrows_hdr,1:ncols_hdr) == rvind)
  hdr(1:nrows_hdr,1:ncols_hdr)=-nvind
ENDWHERE

do i=1, nrows_hdr
  if (hdr(i, i_lat) < -90.0 .or. hdr(i, i_lat) > 90.0) then
    Lwrong_report=.true.
    write(0,*) 'WARNING ***: some latitudes are incorrect - iobs = ', i
  endif
  if (hdr(i, i_lon) < -180.0 .or. hdr(i, i_lon) > 180.0) then
    Lwrong_report=.true.
    write(0,*) 'WARNING ***: some longitudes are incorrect - iobs = ', i
  endif
enddo

if (Lwrong_report) then
  write(0,*) ' WARNING ********** Wrong report found in BUFR file: data will not be written to ODB!!! '
  deallocate(hdr)
  deallocate(errstat)
  deallocate(body)
else
  rc = ODB_put(h, '@hdr', hdr, nrows_hdr, poolno=pool_number)
  deallocate(hdr)

  where( body(1:nrows_body,1:ncols_body) == rvind)
    body(1:nrows_body,1:ncols_body)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@body', body, nrows_body, poolno=pool_number)
  deallocate(body)

  where( errstat(1:nrows_errstat,1:ncols_errstat) == rvind)
    errstat(1:nrows_errstat,1:ncols_errstat)=-nvind
  ENDWHERE

  rc = ODB_put(h, '@errstat', errstat, nrows_errstat, poolno=pool_number)
  deallocate(errstat)


endif

if(allocated(csgn)) deallocate(csgn)

if (Lunknown_reportype) close(88)

j_remaining_subset = ksec3(3) - i_subset

j_total_nesdis=j_total_nesdis+ ksec3(3)

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_IMS',1,ZHOOK_HANDLE)
endif
end subroutine bufr2odb_ims
