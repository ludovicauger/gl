subroutine bufr2odb_satob(h,message_number,kerr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK


!**** *bufr2odb_satob*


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

!          N. Bormann   15 Jan 2009    Modifications for QI for DB MODIS and AVHRR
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
REAL(KIND=JPRB), allocatable :: satob(:,:)
REAL(KIND=JPRB), allocatable :: errstat(:,:)
REAL(KIND=JPRB), allocatable :: update(:,:,:)

INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr
INTEGER(KIND=JPIM) :: nrows_body, ncols_body
INTEGER(KIND=JPIM) :: nrows_bufr_tables, ncols_bufr_tables
INTEGER(KIND=JPIM) :: nrows_bufr, ncols_bufr
INTEGER(KIND=JPIM) :: nrows_sat, ncols_sat 
INTEGER(KIND=JPIM) :: nrows_satob, ncols_satob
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
INTEGER(KIND=JPIM)                 :: ibst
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
INTEGER(KIND=JPIM)                 :: izz, iz
CHARACTER(LEN=4)                   :: c_up_no

!------------------------------------------------------------------------------------------------
! used for analysis variables

INTEGER(KIND=JPIM)                 :: i_operator
INTEGER(KIND=JPIM)                 :: f_001032, f_010004, f_011003, f_011004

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
INTEGER(KIND=JPIM)                 :: f_033223 ! variational analysis satob events (2)
INTEGER(KIND=JPIM)                 :: f_033233 ! analysis report status

! Used in quality control

INTEGER(KIND=JPIM)                 :: f_033209 ! variational analysis final flag
INTEGER(KIND=JPIM)                 :: f_033208 ! variational analysis first guess check flag
INTEGER(KIND=JPIM)                 :: f_033207 ! variational analysis departure flag
INTEGER(KIND=JPIM)                 :: f_033206 ! variational analysis qc flag
INTEGER(KIND=JPIM)                 :: f_033205 ! variational analysis blacklist flag
INTEGER(KIND=JPIM)                 :: f_033236 ! variational analysis datum event1
INTEGER(KIND=JPIM)                 :: f_033249 ! datum blacklist events
INTEGER(KIND=JPIM)                 :: f_033239 ! variational analysis satob datum events(2)
INTEGER(KIND=JPIM)                 :: f_033234 ! variational analysis datum status
INTEGER(KIND=JPIM)                 :: f_033250 ! probability gross error
INTEGER(KIND=JPIM)                 :: f_033251 ! range of possible values
INTEGER(KIND=JPIM)                 :: f_001032h


!----------------------------------------------------------------------------------------------


INTEGER(KIND=JPIM)                                :: val
#ifdef BOM
INTEGER(KIND=JPIM)                                :: number_of_variables = 5
#else
INTEGER(KIND=JPIM), parameter                     :: number_of_variables=5
#endif

INTEGER(KIND=JPIM), dimension(26)                 :: B_header_idx
INTEGER(KIND=JPIM), dimension(26)                 :: B_header=(/001007, 002023, 002252, 004001, 004002, &
 & 004003, 004004, 004005, 004006, 005001, &
 & 006001, 005002, 006002, 011001, 011002, &
 & 012001, 007002, 007003, 007004, 010004, &
 & 002221, 002222, 007024, 012193, 002197, 001031/) 

#ifdef BOM
! ht_assgn_mthd 002231
INTEGER(KIND=JPIM), dimension( 6) :: B_index
INTEGER(KIND=JPIM), dimension( 6) :: B_list=(/ 002231, 002163, 010004, 012001, 011001, 011002/)
#else 
INTEGER(KIND=JPIM), dimension( 4)                 :: B_index
INTEGER(KIND=JPIM), dimension( 4)                 :: B_list=(/ 010004, 012001, 011001, 011002/)
#endif

INTEGER(KIND=JPIM)                                :: br
INTEGER(KIND=JPIM)                                :: ival,skip,width,irval
INTEGER(KIND=JPIM)                                :: body_offset, bufr_offset, length
INTEGER(KIND=JPIM)                                :: sat_offset, satob_offset, errstat_offset
INTEGER(KIND=JPIM)                                :: sat_length, satob_length

INTEGER(KIND=JPIM), dimension(:), allocatable     :: update_offset

INTEGER(KIND=JPIM)                                :: iobs, jobs, ibufr
INTEGER(KIND=JPIM)                                :: number_of_subsets
INTEGER(KIND=JPIM)                                :: sequence_number, entry_number
INTEGER(KIND=JPIM)                                :: total_bufr_size
INTEGER(KIND=JPIM)                                :: offset,start

character(len=256), dimension(:), allocatable :: csgn

INTEGER(KIND=JPIM)                                :: ID_FREQ

INTEGER(KIND=JPIM)                                :: idataproc
INTEGER(KIND=JPIM)                                :: IKTDEXL,offset_subset,kk


! subroutine arguments

INTEGER(KIND=JPIM)              , intent(inout)    :: h
INTEGER(KIND=JPIM)              , intent(inout)    :: message_number
INTEGER(KIND=JPIM)              , intent(inout) :: kerr
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#ifdef BOM
! QI gen_cntr_id, pct_conf, ht_assgn_mthd
Integer :: i_001031, i_033007, i_002231, i_010004, inc

! BoM 4 u/v and 10 T/ht_assgn_mthd
Integer, Dimension(2) :: ISTART = (/ 26, 67 /), &
                         NLEVS  = (/  4, 10 /), &
                         NVARS  = (/  4,  2 /)
Integer :: ILEV
#endif

! External function

REAL(KIND=JPRB) :: DATASTREAM

!--------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SATOB',0,ZHOOK_HANDLE)
nbytpw=jbpw/8

iobs=0
jobs=0
ibufr=0

#ifdef BOM
number_of_variables = SUM(NVARS*NLEVS)
#endif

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
do i=1,ktdexl
if(ktdexp(i) == 002020) ktdexp(i)=002196
if(ktdexp(i) == 002028) ktdexp(i)=002221
if(ktdexp(i) == 002029) ktdexp(i)=002222
if(ktdexp(i) == 002152) ktdexp(i)=002252
if(ktdexp(i) == 002153) ktdexp(i)=002197
if(ktdexp(i) == 002154) ktdexp(i)=002198
if(ktdexp(i) == 012071) ktdexp(i)=012193
if(ktdexp(i) == 002163) ktdexp(i)=002231
if(ktdexp(i) == 002164) ktdexp(i)=002232
if(ktdexp(i) == 033035) ktdexp(i)=033252
if(ktdexp(i) == 033036) ktdexp(i)=033253
end do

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

rc = ODB_getsize(h, '@sat', nrows_sat, ncols_sat,poolno=pool_number)
!   write(0,*) 'No. of columns in "sat"-table: ',ncols_sat
!   write(0,*) 'No. of rows    in "sat"-table: ',nrows_sat


rc = ODB_getsize(h, '@satob', nrows_satob, ncols_satob,poolno=pool_number)
!   write(0,*) 'No. of columns in "satob"-table: ',ncols_satob
!   write(0,*) 'No. of rows    in "satob"-table: ',nrows_satob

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
sat_offset =nrows_sat
satob_offset=nrows_satob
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

nrows_sat=number_of_subsets   ! number of subsets

if(.not. allocated(sat)) allocate(sat(nrows_sat, 0:ncols_sat))
sat=0


nrows_satob=number_of_subsets

if(.not. allocated(satob)) allocate(satob(nrows_satob, 0:ncols_satob))
    !-- initialize @satob carefully
satob(1:nrows_satob,0) = 0
satob(1:nrows_satob,1:ncols_satob) = -nvind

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

#ifdef BOM
    i_001031 = 0
    i_002231 = 0
    i_033007 = 0
#endif

    f_001032=0
    f_010004=0
    f_011003=0
    f_011004=0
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
    f_033223=0
    f_033233=0

    f_033209=0
    f_033208=0
    f_033207=0
    f_033206=0
    f_033205=0
    f_033236=0
    f_033249=0
    f_033239=0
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

#ifdef BOM
    Do ix = 1, kbox
      If (kboxr(ix) == 002231 .OR. kboxr(ix) == 2163) Then
        i_002231 = ix
        Exit
      End If
    End Do

    Do ix = 1, kbox
      If (kboxr(ix) == 033007) Then
        i_033007 = ix
        Exit
      End If
    End Do

    Do ix = 1, kbox
      If (kboxr(ix) == 001031) Then
        i_001031 = ix
        If (int(vals(ix)) == 1) Then ! local BOM obs
          ISTART(1) = 34
          ISTART(2) = 74
        End If
        Exit
      End If
    End Do
#endif

    B_header_idx = 0

    do ix=1,size(B_header_idx)
      do iy=1,kbox
        if(B_header(ix) == kboxr(iy)) then
          B_header_idx(ix)=iy
          exit
        ENDIF
      ENDDO
    ENDDO

#ifdef BOM
    If (B_header_idx(21) == 0) Then
      Do ix = 1, ISTART(1)
        If (kboxr(ix) == 002028) B_header_idx(21) = ix
        If (kboxr(ix) == 002029) B_header_idx(22) = ix
        If (kboxr(ix) == 012071) B_header_idx(24) = ix
        If (kboxr(ix) == 002153) B_header_idx(25) = ix
      End Do
    End If
#endif

    if(feedback) then

!      find indices for summary quality control
!      ----------------------------------------
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 64) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 033220) f_033220=ix
            if(kboxr(ix) == 033232) f_033232=ix
            if(kboxr(ix) == 033223) f_033223=ix
            if(kboxr(ix) == 033233) f_033233=ix
         end if
       ENDDO


!      find indices for feedback elements
!      ----------------------------------

       f_001032=0
       do ix=ik,kbox
         if(kboxr(ix) == 001032 .and. nint(vals(ix)) == 65) f_001032=ix
         if(f_001032 /= 0) then
            if(kboxr(ix) == 007004) f_010004=ix
            if(kboxr(ix) == 011003) f_011003=ix
            if(kboxr(ix) == 011004) f_011004=ix
         end if
       ENDDO


!      find quality control indices
!      ----------------------------

       do ix=2,kapp

         i_operator=1+(ix-1)*klen
         if(kboxr(i_operator) == 222000) then
            k=(ix-1)*klen
            f_001032h=3+k
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_011003+k) == 033209 ) f_033209=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_011003+k) == 033208 ) f_033208=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_011003+k) == 033207 ) f_033207=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_011003+k) == 033206 ) f_033206=ix
            if(nint(vals(f_001032h)) == 66 .and. kboxr(f_011003+k) == 033205 ) f_033205=ix

            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_011003+k) == 033236 ) f_033236=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_011003+k) == 033249 ) f_033249=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_011003+k) == 033239 ) f_033239=ix
            if(nint(vals(f_001032h)) == 67 .and. kboxr(f_011003+k) == 033234 ) f_033234=ix

            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_011003+k) == 033250 ) f_033250=ix
            if(nint(vals(f_001032h)) == 65 .and. kboxr(f_011003+k) == 033251 ) f_033251=ix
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

  if(B_header_idx(1)  /= 0) then

      ibst = my_nint(vals(B_header_idx(1))) ! satellite identifier
#ifdef BOM
      idataproc = vals(i_001031)
#else
      idataproc = vals(2+klen)
#endif


         IF(ibst.eq.783 .or. ibst.eq.784 ) THEN        
            IF(idataproc .eq. 98) THEN
! skew the satid number to 773/774 for CIMSS MODIS WINDS (MCIDAS)
               ibst=ibst-10          
            ENDIF         
         ENDIF            

    write(csgn(i),'(i3.3)') ibst
  else
    print*,'Satellite identifier not found'
    call bexit(2)
  ENDIF


  if(B_header_idx(4) /= 0 .and. B_header_idx(5) /= 0 .and. B_header_idx(6) /= 0) then
    idate=my_nint(vals(B_header_idx(4)))*10000+my_nint(vals(B_header_idx(5)))*100+my_nint(vals(B_header_idx(6)))
  else
    print*,'Date not complete.'
    call bexit(2)
  ENDIF

  if(B_header_idx(7) /= 0 .and. B_header_idx(8) /= 0) then
    itime=my_nint(vals(B_header_idx(7)))*10000+my_nint(vals(B_header_idx(8)))*100
    if(B_header_idx(9) /= 0 ) then
      itime=itime+int(vals(B_header_idx(9)))
    ENDIF
  else
    print*,'Time not complete'
    call bexit(2)
  ENDIF


!     qc latitude

  if(B_header_idx(10) /= 0 ) then
    br=B_header_idx(10)
  elseif(B_header_idx(12) /= 0 ) then
    br=B_header_idx(12)
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF
  ival=0
  irval=0
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23)                             ival=3
  skip=27
  width=2
  call sbyte(irval,ival,skip,width)

!     qc longitude

  if(B_header_idx(11) /= 0 ) then
    br=B_header_idx(11)
  elseif(B_header_idx(13) /= 0 ) then
    br=B_header_idx(13)
  else
    print*,'Latitude/Longitude is missing'
    call bexit(2)
  ENDIF

  ival=0
  if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
  if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
  if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
  if(vals(br+klen) <= 23)                             ival= 3
  skip=21
  width=2
  call sbyte(irval,ival,skip,width)




  hdr(iobs,i_subtype) = ksec1(7)        ! subtype
  hdr(iobs,i_bufrtype)= ksec1(6)        ! bufr_type
  hdr(iobs,i_date)    = idate           ! date
  hdr(iobs,i_time)    = itime           ! time
  hdr(iobs,i_rdbflag) = irval           ! reports flags
  hdr(iobs,i_statid)  = transfer(csgn(i),str_real8)
  hdr(iobs,i_ident)   = ibst            ! satellite ident
  if(B_header_idx(10) /= 0 .and. B_header_idx(11) /= 0) then
    hdr(iobs,i_lat)     = vals(B_header_idx(10))        ! latitude
    hdr(iobs,i_lon)     = vals(B_header_idx(11))        ! longitude
  elseif(B_header_idx(12) /= 0 .and. B_header_idx(13) /= 0) then
    hdr(iobs,i_lat)     = vals(B_header_idx(12))        ! latitude
    hdr(iobs,i_lon)     = vals(B_header_idx(13))        ! longitude
  else
    print*,'Latitude/Longitude not found'
    call bexit(2)
  ENDIF
  hdr(iobs,i_varno_presence)=12         ! presence of variables
  hdr(iobs,i_numlev)  = 1               ! Number of distinct pressure levels
  hdr(iobs,i_seqno )  = sequence_number ! sequence number
  if(ksec3(3) > 1 ) then
    hdr(iobs,i_subsetno)= i
  else
    hdr(iobs,i_subsetno)= 0
  ENDIF
  hdr(iobs,i_satinst)=nvind
#ifdef BOM
! BOM 84 = local amv, 85 = jma, 86 = noaa, 87 = eumetsat
  if(ksec1(7) >= 84 .and. ibst >=200 .and. ibst <=299) then
    hdr(iobs,i_satinst)=998                     ! goes HD winds
  elseif(ksec1(7) >= 84 .and. ibst == 783) then
    hdr(iobs,i_satinst)=997                     ! terra satellite modis winds
  elseif(ksec1(7) >= 84 .and. ibst >=0 .and. ibst <=99) then
    hdr(iobs,i_satinst)=996                     ! Eumetsat HD winds
  elseif(ksec1(7) >= 84 .and. ibst == 784) then
    hdr(iobs,i_satinst)=995                     ! aqua satellite modis winds
  ENDIF
#else
  if(ksec1(7) == 87 .and. ibst >=200 .and. ibst <=299) then
    hdr(iobs,i_satinst)=998                     ! goes HD winds
  elseif(ksec1(7) == 87 .and. ibst == 783) then
    hdr(iobs,i_satinst)=997                     ! terra satellite modis winds
  elseif(ksec1(7) == 87 .and. ibst >=0 .and. ibst <=99) then
    hdr(iobs,i_satinst)=996                     ! Eumetsat HD winds
  elseif(ksec1(7) == 87 .and. ibst == 784) then
    hdr(iobs,i_satinst)=995                     ! aqua satellite modis winds
  ENDIF
#endif

  if(feedback) then
!    Add summary quality control
     hdr(iobs,i_event1)=ishft(nint(vals(f_033220)),-1)
     hdr(iobs,i_blacklist)=ishft(nint(vals(f_033232)),-1)
     hdr(iobs,i_event2)=ishft(nint(vals(f_033223)),-1)
     hdr(iobs,i_status)=ishft(nint(vals(f_033233)),-1)
  end if


  entry_number=0

#ifdef BOM
! loop through all level types
  Do ILEV = 1, SIZE(NLEVS)

    If (ILEV == 1) Then      ! 4 winds
      inc = 10
    Else If (ILEV == 2) Then ! 10 T/ht_assgn_mthd
      inc = 3
    End If

    start = ISTART(ILEV) + 6 - inc

!   loop through all levels
    Do k = 1, NLEVS(ILEV)

      start = start + inc
      iy = start
#endif

  do j=1,size(B_list)

    if(B_index(j) == 0) then
      if(B_list(j) == 012001) then

!          Coldest cluster Temperature 
!          ---------------------------

        jobs=jobs+1
        entry_number=entry_number+1

        val= g_t

        body(jobs,j_varno)  = val
        if(B_header_idx(17) /= 0 ) then
          body(jobs,j_vertco_type) = g_gpheight
          br=B_header_idx(17)
        elseif(B_header_idx(19)  /= 0) then
          body(jobs,j_vertco_type) = g_pressure
          br=B_header_idx(19)
        elseif(B_header_idx(20) /= 0) then
          body(jobs,j_vertco_type) = g_pressure
          br=B_header_idx(20)
        ENDIF

        ival=0
        irval=0
        skip=27
        width=2
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23)                             ival=3

        call sbyte(irval,ival,skip,width)

!       Temperature ( 012001)

        br=B_header_idx(16)
        ival=0


        skip=12
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number
        if(B_header_idx(17) /= 0) then
          body(jobs,j_press)=vals(B_header_idx(17))
        elseif(B_header_idx(19) /= 0) then
          body(jobs,j_press)=vals(B_header_idx(19))
        elseif(B_header_idx(20) /= 0) then
          body(jobs,j_press)=vals(B_header_idx(20))
        ENDIF
        body(jobs,j_press_rl)=-nvind
        body(jobs,j_obsvalue)=-nvind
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
          do izz=1,number_of_updates
             update(jobs, m_update(1,izz),izz)= -NVIND    ! initial
             update(jobs, m_update(2,izz),izz)= -NVIND    ! hires
             update(jobs, m_update(3,izz),izz)= -NVIND    ! lores
             update(jobs, m_update(4,izz),izz)= -NVIND    ! final
          end do
        end if

      ENDIF

      cycle

    ENDIF


    select case( B_list(j))

#ifdef BOM
      ! ht_assgn_mthd
      Case (2231, 2163)

        If (ILEV == 1) Cycle

        i_010004 = iy + 1

        jobs = jobs+1
        entry_number = entry_number+1

        val = g_ht_assgn_mthd
        body(jobs,j_varno)  = val
        print *, 'ttl debug ht_assgn_mthd = ', g_ht_assgn_mthd, g_dd

        body(jobs,j_vertco_type) = g_pressure

        ival=0
        irval=0
        skip=27
        width=2
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23)                             ival=3

        call sbyte(irval,ival,skip,width)

        br = iy
        ival=0
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23)                             ival=3

        skip=12
        width=2
        call sbyte(irval,ival,skip,width)

        body(jobs,j_rdbflag)=irval
        body(jobs,j_entryno)=entry_number

        If (abs(vals(i_010004)-rvind) < eps) Then
          body(jobs,j_press) = nvind
        Else
          body(jobs,j_press) = vals(i_010004)
        End If
        body(jobs,j_press_rl) = -nvind
        body(jobs,j_obsvalue) = vals(iy)
        body(jobs,j_an_depar) = -nvind
        body(jobs,j_fg_depar) = -nvind
        body(jobs,j_fg_check_1) = -nvind
        body(jobs,j_fg_check_2) = -nvind

        errstat(jobs, m_final_obs_error) = -nvind
        errstat(jobs, m_obs_error      ) = -nvind
        errstat(jobs, m_repres_error   ) = -nvind
        errstat(jobs, m_pers_error     ) = -nvind
        errstat(jobs, m_fg_error       ) = -nvind
#endif

    case( 011001)

!          Wind direction
!          --------------

#ifdef BOM
      If (ILEV == 2) Cycle
#endif

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_dd
      body(jobs,j_varno)  = val
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)


      br=B_header_idx(14)
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
#ifdef BOM
      body(jobs,j_obsvalue) = vals(iy+8)
#else
      body(jobs,j_obsvalue)=vals(B_header_idx(14))
#endif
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
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      br=B_header_idx(15)
      ival=0
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
#ifdef BOM
      body(jobs,j_obsvalue) = vals(iy+9)
#else
      body(jobs,j_obsvalue)=vals(B_header_idx(15))
#endif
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

      val= g_u

      body(jobs,j_varno)  = val
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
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

         body(jobs,j_obsvalue)=vals(f_011003)

         body(jobs,j_an_depar)= vals(f_011003+(f_obs_an -1)*klen)
         body(jobs,j_fg_depar)= vals(f_011003+(f_obs_fg -1)*klen)

         do izz=1,number_of_updates
            update(jobs, m_update(1,izz),izz)= vals(f_011003+(f_update(1,izz)-1)*klen)
            update(jobs, m_update(2,izz),izz)= vals(f_011003+(f_update(2,izz)-1)*klen)
            update(jobs, m_update(3,izz),izz)= vals(f_011003+(f_update(3,izz)-1)*klen)
            update(jobs, m_update(4,izz),izz)= vals(f_011003+(f_update(4,izz)-1)*klen)
         ENDDO


!        quality control
!        ---------------

         iqcv=0
         if(vals(f_011003) /= rvind) then
           iqc=nint(vals(f_011003+(f_033209 -1)*klen))
           call sbyte(iqcv,iqc,28,4)
           iqc=nint(vals(f_011003+(f_033208 -1)*klen))
           call sbyte(iqcv,iqc,24,4)
           iqc=nint(vals(f_011003+(f_033207 -1)*klen))
           call sbyte(iqcv,iqc,20,4)
           iqc=nint(vals(f_011003+(f_033206 -1)*klen))
           call sbyte(iqcv,iqc,16,4)
           iqc=nint(vals(f_011003+(f_033205 -1)*klen))
           call sbyte(iqcv,iqc,12,4)
           body(jobs,j_anflag)    =iqcv
           body(jobs,j_event1)    =ishft(nint(vals(f_011003+(f_033236 -1)*klen)),-1)
           body(jobs,j_blacklist) =ishft(nint(vals(f_011003+(f_033249 -1)*klen)),-1)
           body(jobs,j_event2)    =ishft(nint(vals(f_011003+(f_033239 -1)*klen)),-1)
           iqcv=0
           iqc=ishft(nint(vals(f_011003+(f_033234 -1)*klen)),-1)
           call sbyte(iqcv,iqc,28,4)
           body(jobs,j_status)    =iqcv
         else
           body(jobs,j_status)    = -nvind
           body(jobs,j_anflag)    = -nvind
           body(jobs,j_event1)    = -nvind
           body(jobs,j_blacklist) = -nvind
           body(jobs,j_event2)    = -nvind
         end if


         if(vals(f_011003+(f_033250 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_1)=vals(f_011003+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(vals(f_011003+(f_033251 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_2)=vals(f_011003+(f_033251 -1)*klen)
         else
            body(jobs,j_fg_check_2)=-nvind
         end if


!        first order statistics
!        ----------------------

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
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue)=-nvind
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

         body(jobs,j_obsvalue)=vals(f_011004)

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

         iqcv=0
         if(abs(vals(f_011004)-rvind) > eps ) then
           iqc=nint(vals(f_011004+(f_033209 -1)*klen))
           call sbyte(iqcv,iqc,28,4)
           iqc=nint(vals(f_011004+(f_033208 -1)*klen))
           call sbyte(iqcv,iqc,24,4)
           iqc=nint(vals(f_011004+(f_033207 -1)*klen))
           call sbyte(iqcv,iqc,20,4)
           iqc=nint(vals(f_011004+(f_033206 -1)*klen))
           call sbyte(iqcv,iqc,16,4)
           iqc=nint(vals(f_011004+(f_033205 -1)*klen))
           call sbyte(iqcv,iqc,12,4)
           body(jobs,j_anflag)    =iqcv
           body(jobs,j_event1)    =ishft(nint(vals(f_011004+(f_033236 -1)*klen)),-1)
           body(jobs,j_blacklist) =ishft(nint(vals(f_011004+(f_033249 -1)*klen)),-1)
           body(jobs,j_event2)    =ishft(nint(vals(f_011004+(f_033239 -1)*klen)),-1)
           iqcv=0
           iqc=ishft(nint(vals(f_011004+(f_033234 -1)*klen)),-1)
           call sbyte(iqcv,iqc,28,4)
           body(jobs,j_status)    =iqcv
         else
           body(jobs,j_status)    = -nvind
           body(jobs,j_anflag)    = -nvind
           body(jobs,j_event1)    = -nvind
           body(jobs,j_blacklist) = -nvind
           body(jobs,j_event2)    = -nvind
         end if


         if(vals(f_011004+(f_033250 -1)*klen) /= rvind) then
            body(jobs,j_fg_check_1)=vals(f_011004+(f_033250 -1)*klen)
         else
            body(jobs,j_fg_check_1)=-nvind
         end if
         if(vals(f_011004+(f_033251 -1)*klen) /= rvind) then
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


    case( 012001)

!          Temperature
!          -----------

#ifdef BOM
      If (ILEV == 1) Cycle
      i_010004 = iy + 1
#endif

      jobs=jobs+1
      entry_number=entry_number+1

      val= g_t

      body(jobs,j_varno)  = val
#ifdef BOM
      body(jobs,j_vertco_type) = g_pressure
      br = i_010004
#else
      if(B_header_idx(17) /= 0 ) then
        body(jobs,j_vertco_type) = g_gpheight
        br=B_header_idx(17)
      elseif(B_header_idx(19)  /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(19)
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_vertco_type) = g_pressure
        br=B_header_idx(20)
      ENDIF
#endif

      ival=0
      irval=0
      skip=27
      width=2
      if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
      if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
      if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
      if(vals(br+klen) <= 23)                             ival=3

      call sbyte(irval,ival,skip,width)

#ifdef BOM
      br = iy + 2
#else
      br=B_header_idx(16)
#endif
      ival=0
      if(ksec1(7) == 82) then
        if(vals(br+klen) >  69 .and. vals(br+klen) <= 100)  ival=0
        if(vals(br+klen) >  46 .and. vals(br+klen) <=  69)  ival=1
        if(vals(br+klen) >  23 .and. vals(br+klen) <=  46)  ival=2
        if(vals(br+klen) <= 23)                             ival=3
      ENDIF


      skip=12
      width=2
      call sbyte(irval,ival,skip,width)

      body(jobs,j_rdbflag)=irval
      body(jobs,j_entryno)=entry_number
#ifdef BOM
      body(jobs,j_press) = vals(i_010004)
      body(jobs,j_press_rl)=-nvind
      body(jobs,j_obsvalue) = vals(iy+2)
#else
      if(B_header_idx(17) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(17))
      elseif(B_header_idx(19) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(19))
      elseif(B_header_idx(20) /= 0) then
        body(jobs,j_press)=vals(B_header_idx(20))
      ENDIF
      body(jobs,j_press_rl)=-nvind
      if(ksec1(7) == 87) then
        body(jobs,j_obsvalue)=-nvind
      else
        body(jobs,j_obsvalue)=vals(B_header_idx(16))
      ENDIF
#endif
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

#ifdef BOM
    End Do    ! k over NLEVS
  End Do      ! ILEV over SIZE(NLEVS) = 2
#endif


!     Update body length

  if(i == 1) then
    body_offset=body_offset
    bufr_offset=bufr_offset
    satob_offset=satob_offset
    sat_offset=sat_offset
    errstat_offset=errstat_offset

    length=number_of_variables

    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)=length
         
    hdr(iobs,i_sat   )=sat_offset
    hdr(iobs,i_sat+1 )=1
 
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
    sat_offset=sat_offset+1
    errstat_offset=errstat_offset+length

    hdr(iobs,i_body  )=body_offset
    hdr(iobs,i_body+1)= length        !  length


    hdr(iobs,i_bufr  )=bufr_offset
    hdr(iobs,i_bufr+1)=iword

    hdr(iobs,i_sat   )=sat_offset
    hdr(iobs,i_sat+1 )=1

    hdr(iobs,i_errstat  )=errstat_offset
    hdr(iobs,i_errstat+1)=length

    if(feedback) then
       do izz=1,number_of_updates
          hdr(iobs,im_update(izz))=update_offset(izz)
          hdr(iobs,im_update(izz)+1)=length
       end do
    end if

  ENDIF



  sat(iobs,k_satid              ) = ibst
  if( B_header_idx(26) /= 0 ) then
    sat(iobs,k_gen_centre         ) = vals(B_header_idx(26))
    sat(iobs,k_gen_subcentre      ) = ksec1(16)
  else
    sat(iobs,k_gen_centre         ) = nvind
    sat(iobs,k_gen_subcentre      ) = nvind
  end if
  sat(iobs,k_datastream         ) = datastream(hdr(iobs,i_bufrtype),&
   &   hdr(iobs,i_subtype),sat(iobs,k_gen_centre),sat(iobs,k_gen_subcentre),&
   &   sat(iobs,k_satid))

  if(i == 1 ) then
    sat(iobs,k_satob           ) = satob_offset
    sat(iobs,k_satob+1         ) = 1
  else
    satob_offset=satob_offset+1
    sat(iobs,k_satob           ) = satob_offset
    sat(iobs,k_satob+1         ) = 1

  ENDIF


  if(B_header_idx(2) /= 0 ) then
    satob(iobs,idx_satob%l_comp_method   ) = vals(B_header_idx(2))
    if(ksec1(15) > 6) then
!Bufr code table 002023 changed for version of master table > 6
!IFS expect old code values
       if(satob(iobs,idx_satob%l_comp_method   ) == 3) then
          satob(iobs,idx_satob%l_comp_method   ) =0
       elseif(satob(iobs,idx_satob%l_comp_method   ) == 7) then
          satob(iobs,idx_satob%l_comp_method   ) =3
       end if
    end if

! map comp. method=8 (reserved value) to 1 = IR as 3.9um IR winds are meant by NOAA/NESDIS
! satobfreq.F90 is changed:channel number will be added to the computational method 
! this remapping from 8 --> 1 is only temporarily!! It should be done during acquisition.
       IF( (ibst.eq.254. .or. ibst.eq.256.).and. &
      (satob(iobs,idx_satob%l_comp_method   ).eq.8.) ) THEN
         satob(iobs,idx_satob%l_comp_method   )=1.
      ENDIF

! update of the computational Method for satellites with more than one channel per band (computational Method)
      if(ksec1(7) == 87 ) then
        CALL SATOBFREQ(ibst,vals(B_header_idx(25)),ID_FREQ)
        satob(iobs,idx_satob%l_comp_method   )=satob(iobs,idx_satob%l_comp_method   )+ &
        ID_FREQ*100
      endif
  else
    satob(iobs,idx_satob%l_comp_method   ) =  nvind
  ENDIF
! make computation method also available in the header 
  hdr(iobs,i_sensor) = satob(iobs,idx_satob%l_comp_method   )

  if(B_header_idx(3) /= 0 ) then
    satob(iobs,idx_satob%l_instdata      ) = vals(B_header_idx(3))
  else
    satob(iobs,idx_satob%l_instdata      ) =   nvind
  ENDIF
      

#ifdef BOM
  if(ksec1(7) >= 84 ) then
      satob(iobs,idx_satob%l_dataproc      ) =  idataproc
#else
  if(ksec1(7) == 87 ) then
      satob(iobs,idx_satob%l_dataproc      ) =  vals(2+klen) ! Identification of originating/generating centre
#endif
! for each centre the order of QI values is different, but should be harmonized here to put the following
! QI_1: FG-QI
! QI_2: rff
! QI_3: noFG-QI
! if not available set to nvind
      satob(iobs,idx_satob%l_QI_1          ) =  nvind
      satob(iobs,idx_satob%l_QI_2          ) =  nvind
      satob(iobs,idx_satob%l_QI_3          ) =  nvind
#ifdef BOM
      If (satob(iobs,idx_satob%l_dataproc) == 1) Then ! local AMV
         satob(iobs,idx_satob%l_QI_1) = vals(B_header_idx(14)+3*klen)
         satob(iobs,idx_satob%l_QI_2) = vals(B_header_idx(14)+2*klen)
         satob(iobs,idx_satob%l_QI_3) = vals(B_header_idx(14)+1*klen)
      Else
        satob(iobs,idx_satob%l_QI_1) = vals(i_033007)
        satob(iobs,idx_satob%l_QI_2) = vals(i_033007+1)
        satob(iobs,idx_satob%l_QI_3) = vals(i_033007+2)
      End If
#else
      if(satob(iobs,idx_satob%l_dataproc) == 254) then !EUMETSAT 
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = nvind
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+4*klen)
      endif 
      if(satob(iobs,idx_satob%l_dataproc) == 160) then !NOAA/NESDIS
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+3*klen)
         satob(iobs,idx_satob%l_QI_2          ) = vals(B_header_idx(14)+2*klen)
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+1*klen)
      endif 
      if(satob(iobs,idx_satob%l_dataproc) ==  98) then !CIMSS/WISCONSIN BUFRised at ECMWF
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = vals(B_header_idx(14)+2*klen)
         satob(iobs,idx_satob%l_QI_3          ) = nvind
      endif 
      if(satob(iobs,idx_satob%l_dataproc) ==  173) then !CIMSS/WISCONSIN
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = vals(B_header_idx(14)+2*klen)
         satob(iobs,idx_satob%l_QI_3          ) = nvind
      endif
      if(satob(iobs,idx_satob%l_dataproc) ==  34) then !JMA
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = nvind
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+4*klen)
      endif 
      if(satob(iobs,idx_satob%l_dataproc) ==  39) then !CMA
         satob(iobs,idx_satob%l_QI_1          ) = vals(B_header_idx(14)+1*klen)
         satob(iobs,idx_satob%l_QI_2          ) = nvind
         satob(iobs,idx_satob%l_QI_3          ) = vals(B_header_idx(14)+4*klen)
      endif 
#endif
      satob(iobs,idx_satob%l_segment_size_x) = vals(B_header_idx(21))
      satob(iobs,idx_satob%l_segment_size_y) = vals(B_header_idx(22))
      satob(iobs,idx_satob%l_zenith        ) = vals(B_header_idx(23))
      satob(iobs,idx_satob%l_tb            ) = vals(B_header_idx(24))
      satob(iobs,idx_satob%l_chan_freq     ) = vals(B_header_idx(25))
#ifdef BOM
      satob(iobs,idx_satob%l_ht_assgn_mthd ) = vals(i_002231)
      satob(iobs,idx_satob%l_p_best        ) = vals(B_header_idx(19))
      satob(iobs,idx_satob%l_dd_best       ) = vals(B_header_idx(14))
      satob(iobs,idx_satob%l_ff_best       ) = vals(B_header_idx(15))
#endif
  else
      satob(iobs,idx_satob%l_dataproc      ) =  nvind
      satob(iobs,idx_satob%l_QI_1          ) =  nvind
      satob(iobs,idx_satob%l_QI_2          ) =  nvind
      satob(iobs,idx_satob%l_QI_3          ) =  nvind
      satob(iobs,idx_satob%l_segment_size_x) =  -nvind
      satob(iobs,idx_satob%l_segment_size_y) =  -nvind
      satob(iobs,idx_satob%l_zenith        ) =  -nvind
      satob(iobs,idx_satob%l_tb            ) =  -nvind
      satob(iobs,idx_satob%l_chan_freq     ) =  -nvind
#ifdef BOM
      satob(iobs,idx_satob%l_p_best        ) =  -nvind
      satob(iobs,idx_satob%l_dd_best       ) =  -nvind
      satob(iobs,idx_satob%l_ff_best       ) =  -nvind
#endif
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

where( sat(1:nrows_sat,1:ncols_sat) == rvind)
  sat(1:nrows_sat,1:ncols_sat)=-nvind
ENDWHERE

rc = ODB_put(h, '@sat', sat, nrows_sat, poolno=pool_number)
deallocate(sat)

where( satob(1:nrows_satob,1:ncols_satob) == rvind)
  satob(1:nrows_satob,1:ncols_satob)=-nvind
ENDWHERE

rc = ODB_put(h, '@satob', satob, nrows_satob, poolno=pool_number)
deallocate(satob)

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


IF (LHOOK) CALL DR_HOOK('BUFR2ODB_SATOB',1,ZHOOK_HANDLE)

end subroutine bufr2odb_satob
