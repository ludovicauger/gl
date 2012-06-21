 subroutine odb2bufr_qc_101(output_unit,error)
#include "tsmbkind.h"
!
!
!**** *odb2bufr_qc_101*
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
!          M. Dragosavac    *ECMWF*       
!
!
!     Modifications.
!     --------------
!
!          NONE.
!---------------------------------------------------------------------------
 USE odb_module
 USE bufr_module
 USE odbaccess_module
 USE odb2bufr_varindex_module

      implicit none

 INTEGER_M , intent(inout)    :: output_unit
 INTEGER_M , intent(inout)    :: error

!---------------------------------------------------------------------------
    INTEGER_M                  :: year,iyear
    INTEGER_M                  :: month
    INTEGER_M                  :: day
    INTEGER_M                  :: hour
    INTEGER_M                  :: minute
    INTEGER_M                  :: second
    INTEGER_M                  :: no_elements
    REAL_B                    :: latitude
    REAL_B                    :: longitude
    REAL_B                    :: statalt
    INTEGER_M                  :: reminder
    INTEGER_M                  :: datum
    INTEGER_M                  :: time
    INTEGER_M, parameter      :: template_len=36
    INTEGER_M, dimension(template_len)  :: template
    INTEGER_M, dimension(template_len)  :: templateidx
    INTEGER_M                  :: iptsub
    INTEGER_M                  :: kel
    INTEGER_M                  :: kdleng
    INTEGER_M                  :: station_o
    character(len=8)        :: yident
    INTEGER_M                  :: first
    INTEGER_M                  :: ival
    INTEGER_M                  :: number_of_variables
    INTEGER_M                  :: number_of_levels, max_number_of_levels
    INTEGER_M                  :: temp, flag
    INTEGER_M                  :: o2b_f008001

    INTEGER_M                  :: i_001001, i_001002, i_001011, i_004001, i_004002
    INTEGER_M                  :: i_004003, i_004004, i_004005, i_005001, i_006001
    INTEGER_M                  :: i_007001, i_031002, i_007004, i_008001, i_011003, i_011004
    INTEGER_M                  :: i_010195, i_012001, i_013193, i_013001, i_031001
    INTEGER_M                  :: i_222000, i_236000, i_031031, i_001031
    INTEGER_M                  :: i_001032, i_033yyy, i_033210
    INTEGER_M                  :: i_033211
    INTEGER_M                  :: i_033yyyold, i_007004old, i_008001old, i_011003old
    INTEGER_M                  :: i_011004old, i_010195old, i_012001old, i_013193old, i_013001old

    INTEGER_M                  :: i_033209, i_033208, i_033207, i_033206
    INTEGER_M                  :: i_033205, i_033236, i_033243, i_033249
    INTEGER_M                  :: i_033234, i_033250, i_033251, i_237000



!   Local variable


    INTEGER_M                  :: i,j , jj, ij, isubtype, iii, k
    INTEGER_M                  :: iret
    INTEGER_M                  :: iunit
    INTEGER_M                  :: ierr
    INTEGER_M                  :: ilen
    INTEGER_M                  :: ioffset
    INTEGER_M                  :: n
    INTEGER_M                  :: jbodyold
    INTEGER_M                  :: qcv
    INTEGER_M                  :: iqcv
    REAL_B                    :: qc_val
    INTEGER_M                  :: rdbtype, ios


    INTEGER_M, parameter     :: number_of_qc=11
    INTEGER_M, dimension(number_of_qc) :: qc_var=(/033209, 033208, 033207, 033206, 033205, &
                                                 033236, 033249, 033243, 033234,         &
                                                 033250, 033251/)
    INTEGER_M, dimension(number_of_qc) :: f033xxx
    INTEGER_M                  :: isubs
    INTEGER_M,parameter        :: subsets_to_pack=1

!-------------------------------------------------------------------------------
! subroutine interface

    interface

         subroutine get_templateidx(ksubtype,ktdlen,ktdlst,kdlen,kdata,ktemplate, ktemplateidx)
#include "tsmbkind.h"
implicit none
             INTEGER_M              , intent(inout):: ksubtype
             INTEGER_M              , intent(inout):: ktdlen
             INTEGER_M, dimension(:), intent(inout):: ktdlst
             INTEGER_M              , intent(inout):: kdlen
             INTEGER_M, dimension(:), intent(inout):: kdata
             INTEGER_M, dimension(:), intent(inout):: ktemplate
             INTEGER_M, dimension(:), intent(inout):: ktemplateidx
         end subroutine get_templateidx

   end interface

   interface
         subroutine create_bitmap(sidx,no_elements,no_subsets,kelem, bitmap)
#include "tsmbkind.h"
implicit none
              INTEGER_M,  intent(inout)  :: sidx
              INTEGER_M,  intent(inout)  :: no_elements
              INTEGER_M,  intent(inout)  :: no_subsets
              INTEGER_M,  intent(inout)  :: kelem
              REAL_B , dimension(:),intent(inout) :: bitmap
         end subroutine create_bitmap
   end interface

!--------------------------------------------------------------------------------
      number_of_variables=8

      jbody       =  1
      jbufr       =  0
      bufr_offset = -1



      do jhdr=1,nrows_hdr


      ktdlst=0
      template=0
      templateidx=0

      number_of_levels=hdr(jhdr,i_numlev)

      kdleng=13
      kdata(1)=number_of_levels
      kdata(2)=number_of_levels*number_of_variables   ! for bit map
      do i=1,number_of_qc
      kdata(i+2)=kdata(2)      ! for each qc application
      end do


!     Create content of section 3

      n=1
      ktdlst( n)=001031
      n=n+1
      ktdlst( n)=001032
      if(subtype == 101 ) then
         n=n+1
         ktdlst( n)=001001
         n=n+1
         ktdlst( n)=001002
      elseif(subtype == 102.or.subtype==103.or.subtype==106 ) then
         n=n+1
         ktdlst( n)=001011
      end if
      n=n+1
      ktdlst( n)=004001
      n=n+1
      ktdlst( n)=004002
      n=n+1
      ktdlst( n)=004003
      n=n+1
      ktdlst( n)=004004
      n=n+1
      ktdlst( n)=004005
      n=n+1
      ktdlst( n)=005001
      n=n+1
      ktdlst( n)=006001
      n=n+1
      ktdlst( n)=007001
      n=n+1
      ktdlst( n)=112000
      n=n+1
      ktdlst( n)=031001
      n=n+1
      ktdlst( n)=007004
      n=n+1
      ktdlst( n)=008001
      n=n+1
      ktdlst( n)=011003
      n=n+1
      ktdlst( n)=011004
      n=n+1
      ktdlst( n)=010195
      n=n+1
      ktdlst( n)=012001
      n=n+1
      ktdlst( n)=013193
      n=n+1
      ktdlst( n)=201135
      n=n+1
      ktdlst( n)=202130
      n=n+1
      ktdlst( n)=013001
      n=n+1
      ktdlst( n)=202000
      n=n+1
      ktdlst( n)=201000
      n=n+1
      ktdlst( n)=222000
      n=n+1
      ktdlst( n)=236000
      n=n+1
      ktdlst( n)=101000
      n=n+1
      ktdlst( n)=031002
      n=n+1
      ktdlst( n)=031031
      n=n+1
      ktdlst( n)=001031
      n=n+1
      ktdlst( n)=001032
      n=n+1
      ktdlst( n)=101000
      n=n+1
      ktdlst( n)=031002
      n=n+1
      ktdlst( n)=qc_var(1)

      do i=2,number_of_qc
         n=n+1
         ktdlst( n)=222000
         n=n+1
         ktdlst( n)=237000
         n=n+1
         ktdlst( n)=001031
         n=n+1
         ktdlst( n)=001032
         n=n+1
         ktdlst( n)=101000
          n=n+1
         ktdlst( n)=031002
         n=n+1
         ktdlst( n)=qc_var(i)
      end do

      ktdlen=n


      n=1
      template(n)=001031
      n=n+1
      template(n)=001032
      if(subtype == 101 ) then
         n=n+1
         template(n)=001001
         n=n+1
         template(n)=001002
      elseif(subtype == 102.or.subtype==103.or.subtype==106 ) then
         n=n+1
         template(n)=001011
      end if
      n=n+1
      template(n)=004001
      n=n+1
      template(n)=004002
      n=n+1
      template(n)=004003
      n=n+1
      template(n)=004004
      n=n+1
      template(n)=004005
      n=n+1
      template(n)=005001
      n=n+1
      template(n)=006001
      n=n+1
      template(n)=007001
      n=n+1
      template(n)=031001
      n=n+1
      template(n)=007004
      n=n+1
      template(n)=008001
      n=n+1
      template(n)=011003
      n=n+1
      template(n)=011004
      n=n+1
      template(n)=010195
      n=n+1
      template(n)=012001
      n=n+1
      template(n)=013193
      n=n+1
      template(n)=013001
      n=n+1
      template(n)=222000
      n=n+1
      template(n)=236000
      n=n+1 
      template(n)=031002
      n=n+1
      template(n)=031031
      n=n+1
      template(n)=qc_var(1)

      do i=2,number_of_qc
         n=n+1
         template(n)=qc_var(i)
      end do


      call get_templateidx(subtype,ktdlen,ktdlst,kdleng,kdata,template,templateidx)

      n=1
      i_001031=templateidx(n)
      n=n+1
      i_001032=templateidx(n)
      if(subtype == 101 ) then
         n=n+1
         i_001001=templateidx(n)
         n=n+1
         i_001002=templateidx(n)
      elseif(subtype == 102.or.subtype==103.or.subtype==106 ) then
         n=n+1
         i_001011=templateidx(n)
      end if
      n=n+1
      i_004001=templateidx(n)
      n=n+1
      i_004002=templateidx(n)
      n=n+1
      i_004003=templateidx(n)
      n=n+1
      i_004004=templateidx(n)
      n=n+1
      i_004005=templateidx(n)
      n=n+1
      i_005001=templateidx(n)
      n=n+1
      i_006001=templateidx(n)
      n=n+1
      i_007001=templateidx(n)
      n=n+1
      i_031001=templateidx(n)
      n=n+1
      i_007004=templateidx(n)
      n=n+1
      i_008001=templateidx(n)
      n=n+1
      i_011003=templateidx(n)
      n=n+1
      i_011004=templateidx(n)
      n=n+1
      i_010195=templateidx(n)
      n=n+1
      i_012001=templateidx(n)
      n=n+1
      i_013193=templateidx(n)
      n=n+1
      i_013001=templateidx(n)
      n=n+1
      i_222000=templateidx(n)
      n=n+1
      i_236000=templateidx(n)
      n=n+1
      i_031002=templateidx(n)
      n=n+1
      i_031031=templateidx(n)
      n=n+1
      i_033209=templateidx(n)
      n=n+1
      i_033208=templateidx(n)
      n=n+1
      i_033207=templateidx(n)
      n=n+1
      i_033206=templateidx(n)
      n=n+1
      i_033205=templateidx(n)
      n=n+1
      i_033236=templateidx(n)
      n=n+1
      i_033249=templateidx(n)
      n=n+1
      i_033243=templateidx(n)
      n=n+1
      i_033234=templateidx(n)
      n=n+1
      i_033250=templateidx(n)
      n=n+1
      i_033251=templateidx(n)

      f033xxx( 1)=i_033209
      f033xxx( 2)=i_033208
      f033xxx( 3)=i_033207
      f033xxx( 4)=i_033206
      f033xxx( 5)=i_033205
      f033xxx( 6)=i_033236
      f033xxx( 7)=i_033249
      f033xxx( 8)=i_033243
      f033xxx( 9)=i_033234
      f033xxx(10)=i_033250
      f033xxx(11)=i_033251



      kel=40000
      first=1
      values=rvind
      isubs=0

      i_007004old=i_007004
      i_008001old=i_008001
      i_011003old=i_011003
      i_011004old=i_011004
      i_010195old=i_010195
      i_012001old=i_012001
      i_013193old=i_013193
      i_013001old=i_013001
      i_033yyyold=i_033yyy



        isubs=isubs+1

        if (hdr(jhdr,1) /= bufr_offset) then ! Need next BUFR-message ?

          if (jbufr > 0) then
!            ilen=bufrlen(jbufr)*4
!            call pbwrite(iunit,tmpbufr,ilen,ierr)
          end if

          jbufr = jbufr + 1
          tmpbufr(1:bufrlen(jbufr)) = bufr(bufroff(jbufr)+1:bufroff(jbufr)+bufrlen(jbufr),1)
          bufr_offset = hdr(jhdr,1)
        endif
!----------------------
!       Create bufr message containing analysis variables and departures




         iptsub=(isubs-1)*kel

 
         isubtype=hdr(jhdr,i_subtype)

         datum  =nint(hdr(jhdr,i_date))
         year=datum/10000
         reminder=datum - year*10000
         month=reminder/100
         day=reminder - month*100

         time   =nint(hdr(jhdr,i_time))
         hour=time/10000
         reminder=time - hour*10000
         minute=reminder/100
         second=reminder - minute*100

         yident=transfer(hdr(jhdr,i_statid),yident)
         if( subtype == 101 ) then
            read(yident,'(i8)',iostat=ios) station_o
             if(ios /= 0) then
               print*,'Internal read error ',ios
               print*,'Statid =',yident , ' Subtype =',isubtype
               print*,'station_o set to zero'
               station_o=0
             end if
         end if

         latitude=hdr(jhdr,i_lat)
         longitude=hdr(jhdr,i_lon)
          
         statalt=hdr(jhdr,i_stalt)
 
         if(first == 1 ) then
!           Create bufr section 0
!           ------------------------

            ksec0(  1)=0        ! total lenght of section 0
            ksec0(  2)=0        ! total length of bufr message
            ksec0(  3)=3        ! bufr edition number

!           Create content of section 1

            ksec1(  1)=18       ! length of section 1 in bytes
            ksec1(  2)=3        ! bufr edition number
            ksec1(  3)=98       ! Originating centre
            ksec1(  4)=1        ! Update sequence number
            ksec1(  5)=0        ! Presence of section 2
            ksec1(  6)=bufrtype
            ksec1(  7)=isubtype
            ksec1(  8)=1        ! Version numbeer of local tables used
            if(year > 2000) then
               iyear=year-2000
            else
               iyear=year-1900
            end if
            ksec1(  9)=iyear     ! Year
            ksec1( 10)=month
            ksec1( 11)=day
            ksec1( 12)=hour
            ksec1( 13)=minute
            ksec1( 14)=0        ! bufr master table
            ksec1( 15)=6        ! version number of master tables used
            ksec1( 16)=0        ! Originating subcentre
            ksec1( 17)=0
            ksec1( 18)=0


            first=0
         end if

         number_of_variables=8


         i_007004=i_007004old
         i_008001=i_008001old
         i_011003=i_011003old
         i_011004=i_011004old
         i_010195=i_010195old
         i_012001=i_012001old
         i_013193=i_013193old
         i_013001=i_013001old
         i_033yyy=i_033yyyold



         values(i_001031+iptsub)=98.0_JPRB
         values(i_001032+iptsub)=65.0_JPRB
         if(subtype == 102.or.subtype==103.or.subtype==106 ) then
            ival=jhdr*1000+9
            cvals(jhdr)=yident
            values(i_001011+iptsub)=float(ival)
         else
            values(i_001001+iptsub)=station_o/1000
            values(i_001002+iptsub)=station_o - nint(values(i_001001+iptsub))*1000
         end if
         values(i_004001+iptsub)=year
         values(i_004002+iptsub)=month
         values(i_004003+iptsub)=day
         values(i_004004+iptsub)=hour
         values(i_004005+iptsub)=minute
         values(i_005001+iptsub)=latitude
         values(i_006001+iptsub)=longitude
         values(i_007001+iptsub)=statalt
         values(i_031001+iptsub)=number_of_levels

         do i=1,number_of_qc

          if(i == 1) then
             jbodyold=jbody
          else
             jbody=jbodyold
          end if


         i_007004=i_007004old
         i_008001=i_008001old
         i_011003=i_011003old
         i_011004=i_011004old
         i_010195=i_010195old
         i_012001=i_012001old
         i_013193=i_013193old
         i_013001=i_013001old
!        i_033yyy=i_033yyyold
         i_033yyy=f033xxx(i)

         if(i /= 1) then
            i_222000=i_033yyy-5
            i_237000=i_033yyy-4
         end if


         values(i_222000+iptsub)=_ZERO_
         if(i == 1) then
            values(i_236000+iptsub)=_ZERO_
            values(i_236000+1+iptsub)=number_of_levels*number_of_variables   ! replication for bit map
         else
            values(i_237000+iptsub)=_ZERO_
            values(i_237000+1+iptsub)=number_of_levels*number_of_variables   ! replication for bit map
         end if

         
         values(i_033yyy-1+iptsub)=number_of_levels*number_of_variables   
         values(i_033yyy-3+iptsub)=98.0_JPRB

         if(i >=1 .and. i <= 5) values(i_033yyy-2+iptsub)=66.0_JPRB                 ! generating application
         if(i >=6 .and. i <= 9) values(i_033yyy-2+iptsub)=67.0_JPRB
         if(i >=10 .and.  i <=11) values(i_033yyy-2+iptsub)=65.0_JPRB

         
         k=0
         do while (body(jbody,1) == bufr_offset)
           
           select case ( i )
                  case ( 1 )
!                      033209
                       iqcv=nint(body(jbody,j_anflag))
                       call gbyte(iqcv,qcv,28,4)
                       qc_val=qcv
                  case ( 2 )
!                      033208
                       qc_val=0
                       iqcv=nint(body(jbody,j_anflag))
                       call gbyte(iqcv,qcv,24,4)
                       qc_val=qcv
                  case ( 3 )
!                      033207
                       qc_val=0
                       iqcv=nint(body(jbody,j_anflag))
                       call gbyte(iqcv,qcv,20,4)
                       qc_val=qcv
                  case ( 4 )
!                      033206
                       qc_val=0
                       iqcv=nint(body(jbody,j_anflag))
                       call gbyte(iqcv,qcv,16,4)
                       qc_val=qcv
                  case ( 5 )
!                      033205
                       qc_val=0
                       iqcv=nint(body(jbody,j_anflag))
                       call gbyte(iqcv,qcv,12,4)
                       qc_val=qcv
                  case ( 6 )
!                      033236 event1
                       qc_val=rvind
                       if(body(jbody,j_event1) /= rvind ) then
                          qcv=body(jbody,j_event1)
                          qc_val=ishft(qcv,1)
                       end if
                  case ( 7 )
!                      033249 blacklist
                       qc_val=rvind
                       if(body(jbody,j_blacklist) /= rvind) then
                         qcv=nint(body(jbody,j_blacklist))
                         qc_val=ishft(qcv,1)  ! to make right most bit as in bufr
                       end if
                  case ( 8 )
!                      033243 event2
                       qc_val=rvind
                       if(body(jbody,j_event2) /= rvind) then
                          qcv=nint(body(jbody,j_event2))
                          qc_val=ishft(qcv,1)
                       end if
                  case ( 9 )
!                      033234  status
                       qc_val=rvind
                       if(body(jbody,j_status) /= rvind) then
                          iqcv=nint(body(jbody,j_status))
                          call gbyte(iqcv,qcv,28,4)
                          qc_val=ishft(qcv,1) ! to make right most bit as in bufr
                       end if
                  case ( 10 )
!                      033250 fg_check1
                       qc_val=rvind
                       if(body(jbody,j_fg_check_1) /= rvind ) then
                          qcv=nint(body(jbody,j_fg_check_1))
                          qc_val=body(jbody,j_fg_check_1)
                       end if
                  case ( 11 )
!                      033251 fg_check2
                       qc_val=rvind
                       if(body(jbody,j_fg_check_2) /= rvind ) then
                         qcv=nint(body(jbody,j_fg_check_2))
                         qc_val=qcv
                       end if
                  case default
           end select

           k=k+1 
           if( k > number_of_variables+1) then
              k=1
              i_011003=i_011003+8
              i_011004=i_011004+8
              i_010195=i_010195+8
              i_007004=i_007004+8 
              i_008001=i_008001+8 
              i_012001=i_012001+8
              i_013193=i_013193+8
              i_013001=i_013001+8
              i_033yyy=i_033yyy+8
           end if

           select case ( nint(body(jbody,j_varno)))



               case (    3,41 )
!                            U - wind component
                 if(i== 1) then
                    values(i_011003+iptsub)=body(jbody,j_obsvalue)
                    values(i_033yyy+2+iptsub)=qc_val
                 else
                    values(i_033yyy+2+iptsub)=qc_val
                 end if

               case (    4,42 )
!                            V - wind component
                 if(i== 1) then
                    values(i_011004+iptsub)=body(jbody,j_obsvalue)
                    values(i_033yyy+3+iptsub)=qc_val
                 else
                    values(i_033yyy+3+iptsub)=qc_val
                 end if

               case (    1 )
!                             geopotential
                 if(i== 1) then
                    if(body(jbody,j_obsvalue) /= rvind) then
                       values(i_010195+iptsub)=body(jbody,j_obsvalue)/9.80665_JPRB
                    else
                       values(i_010195+iptsub)=rvind
                    end if
                    values(i_033yyy+4+iptsub)=qc_val
                 else
                    values(i_033yyy+4+iptsub)=qc_val
                 end if
               

                 if(i== 1) then
                    flag=nint(body(jbody,j_level))
                    temp=o2b_f008001(body(jbody,j_press),flag)
                    values(i_008001+iptsub)=temp
                 else
                    values(i_033yyy+1+iptsub)=rvind
                 end if

                 if(i== 1) then
                    if(temp == 64 .and.body(jbody,j_press) == rvind) then
                       values(i_007004+iptsub)=101325.0_JPRB
                    else
                       values(i_007004+iptsub)=body(jbody,j_press)
                    end if
                    values(i_033yyy+iptsub)=rvind
                 else
                    values(i_033yyy+iptsub)=rvind
                 end if

               case (    2,39 )
!                            Temperature 
                 if(i== 1) then
                    values(i_012001+iptsub)=body(jbody,j_obsvalue)
                    values(i_033yyy+5+iptsub)=qc_val
                 else
                    values(i_033yyy+5+iptsub)=qc_val
                 end if


               case (   29,58 ) 
!                            Upper air relative humidity

                 if(i== 1) then
                    if(body(jbody,j_obsvalue) /= rvind) then
                       values(i_013193+iptsub)=body(jbody,j_obsvalue)*100.0_JPRB
                    else
                       values(i_013193+iptsub)=rvind
                    end if
                    values(i_033yyy+6+iptsub)=qc_val
                 else
                    values(i_033yyy+6+iptsub)=qc_val
                 end if


               case (    7 )
!                            Specific humididty


                 if(i== 1) then
                    values(i_013001+iptsub)=body(jbody,j_obsvalue)
                    values(i_033yyy+7+iptsub)=qc_val
                 else
                    values(i_033yyy+7+iptsub)=qc_val
                 end if

               case default


           end select


         jbody = jbody + 1
         if(jbody > nrows_body ) exit

         enddo ! do while (body ...

         end do ! for number of qc

      if( isubs == subsets_to_pack .or. jhdr == nrows_hdr) then


!        Set bitmap
!        -----------
         no_elements=number_of_levels*number_of_variables
         kdleng=13
         kdata(1)=number_of_levels
         kdata(2)=no_elements
         do i=1,number_of_qc
            kdata(2+i)= kdata(2)
         end do

         call create_bitmap(i_031031,no_elements,isubs,kel, values)


!        Back into BUFR format
!        ---------------------
         ksec3(3)=isubs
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
                   rdbtype=253
                case default
                   print*,'Unknown bufr type ',ksec1(6)
                   call bexit(2)
          end select

         key=0
         key(:)=0
         key(1)=52
         key(2)=rdbtype               ! RDB type
         key(3)=ksec1(7)        ! bufr subtype

         call bucrkey(kel,ktdexp,ksup,ksec1,ksec3,key,values,cvals,ierr)
         if(ierr.ne.0) then
            print*,'error in bucrekey.'
            call bexit(2)
         end if


!        Pack new rdb key
!        ----------------


         call bupkey(key,ksec1,ksec2,ierr)
         if(ierr.ne.0) call bexit(2)


         ierr=0
         kbufl=jbufl
         call bufren( ksec0,ksec1,ksec2,ksec3,ksec4, &
                  ktdlen,ktdlst,kdleng,kdata,kel, &
                  kvals,values,cvals,kbufl,kbufr,ierr)
         if(ierr > 0) then
            call bexit(2)
         elseif(ierr < 0) then
            print*,'Encoding return_code=',ierr
            print*,'block=',values(1),' index=',values(2)
         end if

!        Write data onto output file
!        ---------------------------

         ilen=kbufl*4
         call pbwrite(output_unit,kbufr,ilen,ierr)

         isubs=0
         first=1
      end if

      enddo ! do jhdr=1,nrows_hdr


    return

 end subroutine odb2bufr_qc_101
