       PROGRAM fbnew2old
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
!
!**** *fbnew2old*
!
!
!     Purpose.
!     --------
!
! 
!
!
!**   Interface.
!     ----------
!
!
!     Method.
!     -------
!
!
!
!
!
!     Externals.
!     ----------
!
!
!
!     Reference.
!     ----------
!
!
!
!     Author.
!     -------
!
!          M. Dragosavac    *ECMWF*       June 2002
!
!
!     Modifications.
!     --------------
!
!          NONE.
!          (at last one) R. El Khatib 17-Apr-2010 : dynamic allocations for Bufr arrays
!---------------------------------------------------------------------------

 USE bufr_module
 USE bufr_module1

!-- For multiprozezzing
 USE odb_module
 USE mpl_module
 USE YOMHOOK, ONLY : LHOOK, DR_HOOK

    implicit none


! Local variables

    INTEGER(KIND=JPIM)                 :: j,i,k,kk,ik,iv,ivv, ijk
    INTEGER(KIND=JPIM)                 :: iret
    INTEGER(KIND=JPIM)                 :: narg
    INTEGER(KIND=JPIM)                 :: iunit,iunit1,iunit2,iunit3,iunit4,iunit5
    INTEGER(KIND=JPIM)                 :: ierr
    INTEGER(KIND=JPIM)                 :: ilen
    INTEGER(KIND=JPIM)                 :: ioffset,ioff

    INTEGER(KIND=JPIM)                 :: n
    INTEGER(KIND=JPIM)                 :: nbytpw
    INTEGER(KIND=JPIM)                 :: iword, idx, jj, len
    INTEGER(KIND=JPIM)                 :: kel1, kel2, kel3,kel4
    INTEGER(KIND=JPIM)                 :: ik222000, i224000, i225000, ik225000
    INTEGER(KIND=JPIM)                 :: i222000, ik224000, ipt, ikk, kel
    INTEGER(KIND=JPIM)                 :: isubs, ipt_lst, no_of_variables, isubs1
    INTEGER(KIND=JPIM)                 :: kdleng, kpmiss, kprus, kokey
    INTEGER(KIND=JPIM)                 :: i008023, i008024, i006001

    character(len=256), dimension(20) :: carg
    character(len=10)                 :: copen
    character(len=256)                :: file
    character(len=256)                :: output_file, input_file
    character(len=4)                  :: quality
    logical  :: summary, qc, fos, dep, LL_error

    INTEGER(KIND=JPIM)                           :: number_to_pack

    INTEGER(KIND=JPIM)                           :: rdbtype

!--- For message passing
    INTEGER(KIND=JPIM)                           :: rc, myproc, nproc, isendreq, itag
    character(len=20)                   :: CL_myproc
    logical, allocatable                :: LLdone(:)
    INTEGER(KIND=JPIM), parameter                :: EOM = -1 ! End of messaging
    INTEGER(KIND=JPIM), allocatable              :: imailbox(:)
    INTEGER(KIND=JPIM)                           :: imblen, imbptr, ilast_subtype
    INTEGER(KIND=JPIM)                           :: imp_type

    REAL(KIND=JPRB)                    :: ZHOOK_HANDLE

    IF (LHOOK) CALL DR_HOOK('FBNEW2OLD',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------------------------

!   Allocate Bufr arrays

 call bufr_alloc
 call bufr1_alloc

!   Get program arguments

 rc = ODB_init(myproc=myproc, nproc=nproc)

#if defined(NECSX) && defined(BOM)
 imp_type = JP_BLOCKING_STANDARD
#else
 imp_type = JP_NON_BLOCKING_STANDARD
#endif

 if (myproc == 1) then
   allocate(LLdone(2:nproc))
   LLdone(:) = .FALSE.
 endif

 itag = 0

 imbptr = 0
 if (nproc > 1) then
   imblen = max((MPL_MBX_SIZE/4)/(nproc-1), jbufl)
   allocate(imailbox(imblen))
 else
   imblen = 0
 endif

 ilast_subtype = -1

 file=' '
 output_file=' '
 input_file=' '

 narg=MPL_iargc()
 LL_error = (narg < 2)

 narg = min(narg,size(carg))
 do  j=1,narg
   call MPL_getarg(j,carg(j))
 end do

 copen='UNKNOWN'

 j = 1
 do while (j <= narg)
   if(carg(j) == '-o' .AND. j < narg) then
      output_file=carg(j+1)
      j = j + 1
   elseif(carg(j) == '-i' .AND. j < narg) then
      input_file=carg(j+1)
      j = j + 1
   else
      if (myproc == 1) write(0,*) '***Error: Unrecognized arg#',j,' "'//trim(carg(j))//'"'
      LL_error = .TRUE.
   end if
   j = j + 1
 end do

  if (LL_error) then
    CALL usage()
    CALL ODB_abort('fbnew2old', 'Invalid command line args')
  endif

!  Open output file
!  ----------------


if (myproc == 1) then
 iret=0
 call pbopen(iunit ,trim(output_file),'w',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid output file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
endif

write(CL_myproc,*) myproc
CL_myproc = trim(adjustl(CL_myproc))

 iret=0
 call pbopen(iunit1,trim(input_file)//'.'//trim(CL_myproc)//'.main','r',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid input file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
 iret=0
 call pbopen(iunit2,trim(input_file)//'.'//trim(CL_myproc)//'.qc','r',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid input file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
 iret=0
 call pbopen(iunit3,trim(input_file)//'.'//trim(CL_myproc)//'.fos','r',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid input file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if
 iret=0
 call pbopen(iunit4,trim(input_file)//'.'//trim(CL_myproc)//'.dep','r',iret)
 if(iret == -1) then
    print*,'Open failed'
    call bexit(2)
 elseif(iret == -2) then
    print*,'Invalid input file name'
    call bexit(2)
 elseif(iret == -3) then
    print*,'Invalid open mode specified'
    call bexit(2)
 end if


!   ************* Main task ****************

    do while(iret == 0)

     
!   Read in main bufr data
!   **********************

      call pbbufr(iunit1,kbuff,jbyte,kbufl,iret)
      if(iret == -1) then
         exit
      elseif(iret == -2) then
         print*,'File handling problem'
         call bexit(2)
      elseif(iret == -3) then
         print*,'The size of kbuff is not sufficient for a product'
         call bexit(2) 
      end if

      n=n+1

      nbytpw=jbpw/8

      iword=kbufl/nbytpw+1
      call bus012(iword,kbuff,ksup1,ksec01,ksec11,ksec21,ierr)
      if(ierr /= 0) then
          print*,'bus012 : ierr=',ierr
          call bexit(2)
      end if

      if (ilast_subtype /= ksec11(7)) then
        print*,'processing subtype ---------------------',ksec11(7)
        ilast_subtype = ksec11(7)
      endif

 
      kel1=kelem
      if(ksup1(6) > 1) then
         kel1=jwork/ksup1(6)
         if(kel1 > kelem) kel1=kelem
      end if

      ierr=0
      call bufrex(iword,kbuff,ksup1,ksec01 ,ksec11,ksec21 ,ksec31 , &
                  ksec41,kel1,cnames1,cunits1,kvals1,values1,cvals1,ierr)

      if(ierr /= 0)  then
         print*,'bufrex : error=',ierr
         print*,'subtype milan main ----',ksec11(7)
         call bexit(2)
      end if


      call busel(ktdlen1,ktdlst1,ktdexl1,ktdexp1,ierr)
      if(ierr.ne.0) call bexit(2)

      kdleng=0
      do k=1,ktdexl1
        if(ktdexp1(k) == 031001 .or. ktdexp1(k) == 031002) then 
           kdleng=kdleng+1
           kdata(kdleng)=values1(k)
        end if
      end do

!     Read in and expand qc data
!     **************************

      call pbbufr(iunit2,kbuff,jbyte,kbufl,iret)
      if(iret == -1) then
         exit
      elseif(iret == -2) then
         print*,'File handling problem'
         call bexit(2)
      elseif(iret == -3) then
         print*,'The size of kbuff is not sufficient for a product'
         call bexit(2)
      end if

      iword=kbufl/nbytpw+1
      call bus012(iword,kbuff,ksup2,ksec02,ksec12,ksec22,ierr)
      if(ierr /= 0) then
          print*,'bus012 : ierr=',ierr
          call bexit(2)
      end if



      kel2=kelem
      if(ksup2(6) > 1) then
         kel2=jwork/ksup2(6)
         if(kel2 > kelem) kel2=kelem
      end if

      ierr=0
      call bufrex(iword,kbuff,ksup2,ksec02 ,ksec12,ksec22 ,ksec32 , &
                  ksec42,kel2,cnames2,cunits2,kvals2,values2,cvals2,ierr)

      if(ierr /= 0)  then
         print*,'bufrex : error=',ierr
         print*,'subtype milan qc ----',ksec12(7)
         call bexit(2)
      end if

      call busel(ktdlen2,ktdlst2,ktdexl2,ktdexp2,ierr)
      if(ierr.ne.0) call bexit(2)

      do k=1,ktdexl2
        if(ktdexp2(k) == 031001 .or. ktdexp2(k) == 031002) then 
           kdleng=kdleng+1
           kdata(kdleng)=values2(k)
        end if
      end do


!     Read in and expand fos data
!     ***************************

      call pbbufr(iunit3,kbuff,jbyte,kbufl,iret)
      if(iret == -1) then
         exit
      elseif(iret == -2) then
         print*,'File handling problem'
         call bexit(2)
      elseif(iret == -3) then
         print*,'The size of kbuff is not sufficient for a product'
         call bexit(2)
      end if

      iword=kbufl/nbytpw+1
      call bus012(iword,kbuff,ksup3,ksec03,ksec13,ksec23,ierr)
      if(ierr /= 0) then
          print*,'bus012 : ierr=',ierr
          call bexit(2)
      end if



      kel3=kelem
      if(ksup3(6) > 1) then
         kel3=jwork/ksup3(6)
         if(kel3 > kelem) kel3=kelem
      end if

      ierr=0
      call bufrex(iword,kbuff,ksup3,ksec03 ,ksec13,ksec23 ,ksec33 , &
                  ksec43,kel3,cnames3,cunits3,kvals3,values3,cvals3,ierr)

      if(ierr /= 0)  then
         print*,'bufrex : error=',ierr
         print*,'subtype milan fos------ ',ksec13(7)
         call bexit(2)
      end if

      call busel(ktdlen3,ktdlst3,ktdexl3,ktdexp3,ierr)
      if(ierr.ne.0) call bexit(2)

      ik=0
      do k=1,ktdexl3
        if(ksec13(7) == 206 .or. ksec13(7) == 57 .or.  &
           ksec13(7) == 250 .or. ksec13(7) == 240) then
        if(ktdexp3(k) == 031031) then
           ik=k
           exit
        end if
        else
        if(ktdexp3(k) == 224000) then
           ik=k
           exit
        end if
        end if
      end do
      do k=ik,ktdexl3
        if(ktdexp3(k) == 031001 .or. ktdexp3(k) == 031002) then 
           kdleng=kdleng+1
           kdata(kdleng)=values3(k)
        end if
      end do

!     Read in and expand dep data
!     ***************************

      call pbbufr(iunit4,kbuff,jbyte,kbufl,iret)
      if(iret == -1) then
         exit
      elseif(iret == -2) then
         print*,'File handling problem'
         call bexit(2)
      elseif(iret == -3) then
         print*,'The size of kbuff is not sufficient for a product'
         call bexit(2)
      end if

      iword=kbufl/nbytpw+1
      call bus012(iword,kbuff,ksup4,ksec04,ksec14,ksec24,ierr)
      if(ierr /= 0) then
          print*,'bus012 : ierr=',ierr
          call bexit(2)
      end if



      kel4=kelem
      if(ksup4(6) > 1) then
         kel4=jwork/ksup4(6)
         if(kel4 > kelem) kel4=kelem
      end if

      ierr=0
      call bufrex(iword,kbuff,ksup4,ksec04 ,ksec14,ksec24 ,ksec34 , &
                  ksec44,kel4,cnames4,cunits4,kvals4,values4,cvals4,ierr)

      if(ierr /= 0)  then
         print*,'bufrex : error=',ierr
         print*,'subtype milan dep------ ',ksec14(7)
         call bexit(2)
      end if


      call busel(ktdlen4,ktdlst4,ktdexl4,ktdexp4,ierr)
      if(ierr.ne.0) call bexit(2)

      ik=0
      do k=1,ktdexl4
        if(ksec14(7) == 206 .or. ksec14(7) == 57 .or. ksec14(7) == 250 .or. &
           ksec14(7) == 49 .or. ksec14(7) == 59 .or. ksec14(7) == 129  .or. &
           ksec14(7) == 240) then
           if(ktdexp4(k) == 031031) then
              ik=k
              exit
           end if
        else
           if(ktdexp4(k) == 225000) then
              ik=k
              exit
           end if
        end if
      end do

      do k=ik,ktdexl4
        if(ktdexp4(k) == 031001 .or. ktdexp4(k) == 031002) then 
           kdleng=kdleng+1
           kdata(kdleng)=values4(k)
        end if
      end do


      no_of_variables=0
      values=0


      do k=1,ktdexl2
      if(ktdexp2(k) == 031031 ) then
         no_of_variables=no_of_variables+1
      end if
      end do

      do k=1,ktdexl2
      if(ktdexp2(k) == 006001 .or. ktdexp2(k) ==006002 ) then
         i006001=k
         exit
      end if
      end do


!     Move main
!     ---------

!     Move main data

      ktdlst=0


      ksec0=ksec01
      ksec1=ksec11
      ksec2=ksec21
      ksec3=ksec31

      ktdlen=ktdlen1
      ktdlst(1:ktdlen)=ktdlst1(1:ktdlen1)

      select case (ksec11(7))
             case (    65 )
                number_to_pack=80
             case ( 82:83 )
                number_to_pack=200
             case (     87 )
                number_to_pack=200
             case (     89,189 )
                number_to_pack=200
             case (142:145 )
                number_to_pack=100
             case (    137 )
                number_to_pack=125
             case (    139 )
                number_to_pack=30
             case (    122 )
                number_to_pack=125
             case ( 54:55  )
                number_to_pack=100
             case ( 49,59,129 )
                number_to_pack=100
             case ( 57     )
                number_to_pack=20
             case ( 240    )
                number_to_pack=25
             case (    206 )
                number_to_pack=1
             case (    127 )
                number_to_pack=200
             case (    156 ) 
                number_to_pack=125
             case (    164 )
                number_to_pack=200
             case (    250 )
                number_to_pack=1
             case default
                number_to_pack=1
      end select

       kel = kvals/number_to_pack
       if(kel > kelem) kel=kelem

!----------------------------------------------------------------------------------------

      i=0
      jj=0
      do isubs=1, ksup1(6)       ! number of subsets

      i=i+1

      ipt_lst=ktdlen1
      
      ipt=0                         ! index to values array

      ik=(isubs-1)*kel1             !
      iv=(i-1)*kel

      do j=1,ksup1(5)
       ipt=ipt+1
       ikk=j+ik                     ! index to values1,2,3,4
       ivv=ipt+iv                   ! index to merged
       values(ivv)=values1(ikk)

       if(cunits1(j)(1:3) == 'CCI') then
          jj=jj+1
          idx=values1(ikk)/1000
          len=nint(values1(ikk))-idx*1000
          cvals(jj)=cvals1(idx)
          values(ivv)=jj*1000+len
       end if

      end do


!     Move qc 
!     _______

!     find begining of qc ( drop date time position) in expanded and unexpanded lists

!     Expanded list

      do k=1,ktdexl2
        if(ktdexp2(k) == 222000) then
           i222000=k
           exit
        end if
      end do

!     Unexpanded list

      do k=1,ktdlen2
        if(ktdlst2(k) == 222000) then
           ik222000=k
           exit
        end if
      end do

!     Update list of descriptors

      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=235000


      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=ktdexp2(1)
      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=ktdexp2(2)

      if(ktdlst2(i006001+1) == 007001 ) then
         i006001=i006001+1
      end if

!     analysis variables
!     ------------------

      do k=i006001+1,ik222000-1
       ipt_lst=ipt_lst+1
       ktdlst(ipt_lst)=ktdlst2(k)
      end do
     

!     quality control
!     ---------------

      do k=ik222000,ktdlen2
       ipt_lst=ipt_lst+1
       ktdlst(ipt_lst)=ktdlst2(k)
      end do
      

!     transfer data
!     -------------

      ik=(isubs-1)*kel2

      ipt=ipt+1
      ivv=ipt+iv
      values(ivv)=0.0_JPRB     ! 235000

      ipt=ipt+1
      ikk=1+ik
      ivv=ipt+iv
      values(ivv)=values2(ikk)  ! 001031

      ipt=ipt+1
      ikk=2+ik
      ivv=ipt+iv
      values(ivv)=values2(ikk)  ! 001032

!     Data analysis variables
!     -----------------------

      do k=i006001+1,i222000-1
       ipt=ipt+1
       ikk=k+ik
       ivv=ipt+iv 
       values(ivv)=values2(ikk)
      end do


!     Data for qc
!     -----------

      do k=i222000,ksup2(5)
       ipt=ipt+1
       ikk=k+ik
       ivv=ipt+iv
       values(ivv)=values2(ikk)
      end do


!     Move fos
!     --------


!     fined begining of "FOR" ( drop date time position)

      do k=1,ktdexl3
        if(ktdexp3(k) == 224000) then
           i224000=k
           exit
        end if
      end do

      do k=1,ktdexl3
        if(ktdexp3(k) == 008023) then
           i008023=k
           exit
        end if
      end do


      do k=1,ktdlen3
        if(ktdlst3(k) == 224000) then
           ik224000=k
           exit
        end if
      end do

!     Update list of descriptors

      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=ktdlst3(ik224000)
      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=237000

      ioff=4
      if(ktdlst3(ik224000+4) /= 001031) ioff=5

      do k=ik224000+ioff,ktdlen3
       ipt_lst=ipt_lst+1
       ktdlst(ipt_lst)=ktdlst3(k)
      end do
      
      ipt=ipt+1       ! 224000
      ivv=ipt+iv
      values(ivv)=0.0_JPRB

      ipt=ipt+1       ! 237000
      ivv=ipt+iv
      values(ivv)=0.0_JPRB


      ik=(isubs-1)*kel3

      do k=i008023-2,ksup3(5)
       ipt=ipt+1
       ikk=k+ik
       ivv=ipt+iv
       values(ivv)=values3(ikk)
      end do

!     Move departures
!     ---------------

!     fined begining of "DEP" ( drop date time position)

      do k=1,ktdexl4
        if(ktdexp4(k) == 225000) then
           i225000=k
           exit
        end if
      end do

      do k=1,ktdexl4
        if(ktdexp4(k) == 008024) then
           i008024=k
           exit
        end if
      end do

      do k=1,ktdlen4
        if(ktdlst4(k) == 225000) then
           ik225000=k
           exit
        end if
      end do



!     Update list of descriptors


      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=ktdlst4(ik225000)
      ipt_lst=ipt_lst+1
      ktdlst(ipt_lst)=237000


      ioff=4
      if(ktdlst4(ik225000+4) /= 001031) ioff=5

      do k=ik225000+ioff,ktdlen4
       ipt_lst=ipt_lst+1
       ktdlst(ipt_lst)=ktdlst4(k)
      end do

      ktdlen=ipt_lst


      ipt=ipt+1       ! 225000
      ivv=ipt+iv
      values(ivv)=0.0_JPRB

      ipt=ipt+1       ! 237000
      ivv=ipt+iv
      values(ivv)=0.0_JPRB


      ik=(isubs-1)*kel4

      do k=i008024-2,ksup4(5)
       ipt=ipt+1
       ikk=k+ik
       ivv=ipt+iv
       values(ivv)=values4(ikk)
      end do



!     Pack data into bufr

!     get delayed replication


      if( i == number_to_pack .or. isubs == ksup1(6)) then

         ksec3(3)=i
         if(isubs > 1) then
            ksec3(4)=192       !  compress
         else
            ksec3(4)=128
         end if

         ksec1(5)=128          !  section 2 included in bufr message

!        Create RDB key
!        --------------

         k=0
         call buxdes(k,ksec1,ktdlen,ktdlst,kdleng,kdata,kel,ktdexl,ktdexp,cname,cunit,ierr)
         if(ierr /= 0) then
            print*,'BUXDES : error. Aborting'
            call bexit(2)
         end if

!        do ijk=1,kdleng
!        print*,ijk,kdata(ijk)
!        end do

!        do ijk=1,ktdlen
!        print*,ijk,ktdlst(ijk)
!        end do
!        do ijk=1,ktdexl
!        print*,ijk,ktdexp(ijk),values(ijk)
!        end do


         select case (ksec1(6))

                case  (  0)
                   rdbtype=1
                case  (  1)
                   rdbtype=1
                case  (  3)
                   rdbtype=2
                case  (  5)
                   rdbtype=3
                case  (  2)
                    rdbtype=5
                   if(ksec1(7) >= 91 .and. ksec1(7) <= 97) rdbtype=4
                case  ( 31)
                   rdbtype=6
                case  (  4)
                   rdbtype=7
                case  ( 12)
                   rdbtype=12
                case  (  7)
                   rdbtype=8
                case  (  8)
                   rdbtype=9
                case  (253)
                   rdbtype=10
                case default
                   print*,'Unknown bufr type ',ksec1(6)
                   call bexit(2)
          end select

         key(1)=52
         key(2)=rdbtype               ! RDB type
         key(3)=ksec1(7)        ! bufr subtype

         call bucrkey(kel,ktdexp,ksup1,ksec1,ksec3,key,values,cvals,ierr)
         if(ierr.ne.0) then
            print*,'error in bucrekey.'
            call bexit(2)
         end if


!        Pack new rdb key
!        ----------------


         call bupkey(key,ksec1,ksec2,ierr)
         if(ierr.ne.0) call bexit(2)


         kpmiss=0
         kprus=0
         kokey=0
         call buprq(KPMISS, KPRUS, KOKEY)
         ierr=0
         kbufl=jbufl
         call bufren( ksec0,ksec1,ksec2,ksec3,ksec4, &
                      ktdlen,ktdlst,kdleng,kdata,kel, &
                      kvals,values,cvals,kbufl,kbufr,ierr)
         if(ierr > 0) then
            print*,'bufren error ', ierr
            print*,'subtype milan ---------------> ',ksec1(7)
            call bexit(2)
         elseif(ierr < 0) then
            print*,'Encoding return_code=',ierr
            k=5
         end if

!        Write data onto output file
!        ---------------------------

         if (myproc == 1) then
           ilen=kbufl*4
           call pbwrite(iunit,kbufr,ilen,ierr)
           if (nproc > 1) call recvdata()
         else
           if (imbptr > 0 .and. imblen - imbptr < kbufl) then ! flush previous send-buffer
             itag = mod(itag, 10000) + 1
             CALL mpl_send(imailbox(1:imbptr), KDEST=1, KTAG=itag, &
                  & KMP_TYPE=imp_type, KREQUEST=ISENDREQ)
             if (imp_type == JP_NON_BLOCKING_STANDARD) CALL mpl_wait(imailbox, KREQUEST=ISENDREQ)
             imbptr = 0
           endif
           imailbox(imbptr+1:imbptr+kbufl) = kbufr(1:kbufl)
           imbptr = imbptr + kbufl
         endif

         i=0
         jj=0
         values=0

      end if
      
      end do

  end do   ! while

  !-- outstanding message(s)
  if (myproc == 1) then
    if (nproc > 1) call recvrest() ! using direct recv(s) and detection of EOM
    call pbclose(iunit,ierr)
  else
    if (imbptr > 0) then ! flush previous send-buffer
      itag = mod(itag, 10000) + 1
      CALL mpl_send(imailbox(1:imbptr), KDEST=1, KTAG=itag, &
           & KMP_TYPE=imp_type, KREQUEST=ISENDREQ)
      if (imp_type == JP_NON_BLOCKING_STANDARD) CALL mpl_wait(imailbox, KREQUEST=ISENDREQ)
      imbptr = 0
    endif
    itag = mod(itag, 10000) + 1
    imailbox(1) = EOM ! End of message
    CALL mpl_send(imailbox(1:1), KDEST=1, KTAG=itag, &
         & KMP_TYPE=imp_type, KREQUEST=ISENDREQ)
    if (imp_type == JP_NON_BLOCKING_STANDARD) CALL mpl_wait(imailbox, KREQUEST=ISENDREQ)
  endif

 if (allocated(LLdone))    deallocate(LLdone)
 if (allocated(imailbox))  deallocate(imailbox)

  rc = ODB_end()

  IF (LHOOK) CALL DR_HOOK('FBNEW2OLD',1,ZHOOK_HANDLE)
CONTAINS

SUBROUTINE usage()
implicit none
if (myproc == 1) then
  write(0,*)'Usage -- fbnew2old -i inputfile -o outputfile '
else
  call codb_sleep(20)
endif
END SUBROUTINE usage

subroutine recvdata()
implicit none
INTEGER(KIND=JPIM) :: jroc
logical LLarrived
REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('RECVDATA',0,ZHOOK_HANDLE)
do jroc=2,nproc
  if (.not.LLdone(jroc)) then
    LLarrived = .FALSE.
    CALL mpl_probe(KSOURCE=jroc, LDWAIT=.FALSE., LDFLAG=LLarrived) ! Non-blocking PROBE
    if (LLarrived) then
      imbptr = 0
      imailbox(1) = 0
      CALL mpl_recv(imailbox, KSOURCE=jroc, KOUNT=imbptr)
      LLdone(jroc) = (imbptr == 1 .AND. imailbox(1) == EOM) ! Don't expect more data from this PE
      if (.not.LLdone(jroc)) then
        ilen=imbptr*4
        call pbwrite(iunit,imailbox,ilen,ierr)
      else
        write(0,*)'recvdata(): EOM from PE#',jroc
      endif ! if (.not.LLdone(jroc)) then ... else ...
    endif ! if (LLarrived)
  endif ! if (.not.LLdone(jroc))
enddo ! do jroc=2,nproc
IF (LHOOK) CALL DR_HOOK('RECVDATA',1,ZHOOK_HANDLE)
end subroutine recvdata

subroutine recvrest()
implicit none
INTEGER(KIND=JPIM) :: jroc
REAL(KIND=JPRB)                    :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('RECVREST',0,ZHOOK_HANDLE)
do jroc=2,nproc
  do while (.not.LLdone(jroc))
    imbptr = 0
    imailbox(1) = 0
    CALL mpl_recv(imailbox, KSOURCE=jroc, KOUNT=imbptr)
    LLdone(jroc) = (imbptr == 1 .AND. imailbox(1) == EOM) ! Don't expect more data from this PE
    if (.not.LLdone(jroc)) then
      ilen=imbptr*4
      call pbwrite(iunit,imailbox,ilen,ierr)
    else
      write(0,*)'recvrest(): EOM from PE#',jroc
    endif ! if (.not.LLdone(jroc)) then ... else ...
  enddo ! do while (.not.LLdone(jroc))
enddo ! do jroc=2,nproc
IF (LHOOK) CALL DR_HOOK('RECVREST',1,ZHOOK_HANDLE)
end subroutine recvrest

 end program fbnew2old
