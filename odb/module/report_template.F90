module report_template
  implicit none

  type rtemplate
    integer :: nrow
    integer, pointer ::  varno(:) => NULL()
  end type rtemplate

contains
 function report_entryo(t,ivarno,ippcode)
   implicit none
   integer          :: report_entryo,ivarno,ippcode
   type (rtemplate) :: t

   integer jvarno,i
   ! define msl (i.e., varno=110;ppcode=0) as varno=109
   jvarno=ivarno ; if(ivarno==110 .and. ippcode==0) jvarno=109

   report_entryo=0
   do i=1,t%nrow
     if (jvarno==t%varno(i)) then
        report_entryo=i
        exit
     endif
   enddo
 end function report_entryo

 subroutine default_varno_ppcode(t,irow,varno,ppcode)
   implicit none
   type (rtemplate) :: t
   integer          :: irow,varno,ppcode

   if (irow<=0 .or. irow>t%nrow) then
      write(*,*)"Invalid report entry: ",irow,t%nrow
      call abort()
   endif

   varno=t%varno(irow) ; ppcode=0
   if (varno==110) ppcode=1
   if (varno==109) varno =110
 end subroutine default_varno_ppcode

 subroutine create_template(ireportype,t,nrow)
   ! define msl (i.e., varno=110;ppcode=0) as varno=109
   implicit none
   integer          :: ireportype,nrow
   type (rtemplate) :: t

   nrow=0
   if (associated(t%varno )) deallocate(t%varno )
   select case (ireportype)
     case (16001,16002,16003) ! SYNOP
       nrow=24 ; allocate(t%varno(nrow))
       t%varno( 1)= 110
       t%varno( 2)= 109
       t%varno( 3)=   1
       t%varno( 4)=  30
       t%varno( 5)=  39
       t%varno( 6)=  40
       t%varno( 7)=  58
       t%varno( 8)= 111
       t%varno( 9)= 112
       t%varno(10)=  41
       t%varno(11)=  42
       t%varno(12)=  80
       t%varno(13)=  79
       t%varno(14)= 130
       t%varno(15)=  62
       t%varno(16)=  61
       t%varno(17)=  60
       t%varno(18)= 160
       t%varno(19)=  91
       t%varno(20)=  67
       t%varno(21)=  65
       t%varno(22)=  64
       t%varno(23)=  63
       t%varno(24)=  66

     case (16004) ! METAR
       nrow= 8 ; allocate(t%varno(nrow))
       t%varno( 1)= 110
       t%varno( 2)=  39
       t%varno( 3)=  40
       t%varno( 4)=  58 
       t%varno( 5)= 111
       t%varno( 6)= 112
       t%varno( 7)=  41
       t%varno( 8)=  42

     case (16005,16006,16007,16008,16009,16010,16049,16050,16051,16052,16053,16054,&
        &  16055,16056,16057,16060,16061) ! DRIBU, SHIP and a range of new reportypes
       nrow=25 ; allocate(t%varno(nrow))
       t%varno( 1)=  83
       t%varno( 2)=  82
       t%varno( 3)= 110
       t%varno( 4)= 109
       t%varno( 5)=   1
       t%varno( 6)=  30
       t%varno( 7)=  39
       t%varno( 8)=  40
       t%varno( 9)=  58
       t%varno(10)= 111
       t%varno(11)= 112
       t%varno(12)=  41
       t%varno(13)=  42
       t%varno(14)= 130
       t%varno(15)=  62
       t%varno(16)=  61
       t%varno(17)=  60
       t%varno(18)=  12
       t%varno(19)= 160
       t%varno(20)=  91
       t%varno(21)=  67
       t%varno(22)=  65
       t%varno(23)=  64
       t%varno(24)=  63
       t%varno(25)=  66

     case (16012) ! Ground-Based GPS
       nrow= 1 ; allocate(t%varno(nrow))
       t%varno( 1)= 128
   end select
   t%nrow=nrow

 end subroutine create_template

end module report_template

