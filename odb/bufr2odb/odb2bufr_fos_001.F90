 subroutine odb2bufr_fos_001(output_unit,error)
#include "tsmbkind.h"
!
!
!**** *odb2bufr_fos_001*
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
    INTEGER_M, parameter      :: template_len=40
    INTEGER_M, dimension(template_len)  :: template
    INTEGER_M, dimension(template_len)  :: templateidx
    INTEGER_M                  :: iptsub
    INTEGER_M                  :: kel
    INTEGER_M                  :: kdleng
    INTEGER_M                  :: station_o
    character(len=8)        :: yident
    INTEGER_M                  :: first
    INTEGER_M                  :: ival
    INTEGER_M                  :: i_001001, i_001002, i_004001, i_004002
    INTEGER_M                  :: i_004003, i_004004, i_004005, i_005001
    INTEGER_M                  :: i_006001, i_007001, i_007004, i_011192
    INTEGER_M                  :: i_011193, i_010195, i_012004, i_013192
    INTEGER_M                  :: i_224000, i_236000, i_031031, i_001031
    INTEGER_M                  :: i_001032, i_008023
    INTEGER_M                  :: i_033211, i_001005, i_001011, i_001006
    INTEGER_M                  :: i_012001, i_013003, i_011003, i_011004
    INTEGER_M                  :: i_224255, i_237000
    INTEGER_M                  :: i_224000old, i_008023old,i_224255old,i_237000old

!   Local variable


    INTEGER_M                  :: i,j , jj, ij, isubtype, iii, k, station_type
    INTEGER_M                  :: iret
    INTEGER_M                  :: iunit
    INTEGER_M                  :: ierr
    INTEGER_M                  :: ilen
    INTEGER_M                  :: ioffset
    INTEGER_M                  :: n
    INTEGER_M                  :: jbodyold
    INTEGER_M                  :: rdbtype

    INTEGER_M, parameter     :: number_of_fos=5
    INTEGER_M, dimension(number_of_fos) :: fos=(/35, 33, 34, 36, 32/)

    INTEGER_M                  :: isubs
    INTEGER_M,parameter        :: subsets_to_pack=250

    INTEGER_M                  :: status, event1,rejected,not_analysis_varno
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

      jbody       =  1
      jbufr       =  0
      bufr_offset = -1
      isubs=0


!     Create content of section 2



!     Create content of section 3

      n=1
      ktdlst( n)=001031
      n=n+1
      ktdlst( n)=001032
      if(subtype >=9 .and. subtype <=14 ) then
         n=n+1
         ktdlst( n)=001011
      elseif(subtype == 19) then
         n=n+1
         ktdlst( n)=001011
      else
         n=n+1
         ktdlst( n)=001001
         n=n+1
         ktdlst( n)=001002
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
      ktdlst( n)=007004
      n=n+1
      ktdlst( n)=011192
      n=n+1
      ktdlst( n)=011193
      n=n+1
      ktdlst( n)=010195
      n=n+1
      ktdlst( n)=012004
      n=n+1
      ktdlst( n)=013192
      n=n+1
      ktdlst( n)=224000
      n=n+1
      ktdlst( n)=236000
      n=n+1
      ktdlst( n)=101006
      n=n+1
      ktdlst( n)=031031
      n=n+1
      ktdlst( n)=001031
      n=n+1
      ktdlst( n)=001032
      n=n+1
      ktdlst( n)=008023
      n=n+1
      ktdlst( n)=101006
      n=n+1
      ktdlst( n)=224255
      do i=2,number_of_fos
         n=n+1
         ktdlst( n)=224000
         n=n+1
         ktdlst( n)=237000
         n=n+1
         ktdlst( n)=001031
         n=n+1
         ktdlst( n)=001032
         n=n+1
         ktdlst( n)=008023
         n=n+1
         ktdlst( n)=101006
         n=n+1
         ktdlst( n)=224255
      end do


      ktdlen=n


      n=1
      template(n)=001031
      n=n+1
      template(n)=001032
      if(subtype >=9 .and. subtype <=14 ) then
         n=n+1
         template( n)=001011
      elseif(subtype == 19) then
         n=n+1
         template( n)=001011
      else
         n=n+1
         template( n)=001001
         n=n+1
         template( n)=001002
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
      template(n)=007004
      n=n+1
      template(n)=011192
      n=n+1
      template(n)=011193
      n=n+1
      template(n)=010195
      n=n+1
      template(n)=012004
      n=n+1
      template(n)=013192
      n=n+1
      template(n)=224000
      n=n+1
      template(n)=236000
      n=n+1
      template(n)=031031
      n=n+1
      template(n)=008023
      n=n+1
      template(n)=224255
      n=n+1
      template(n)=237000

      call get_templateidx(subtype,ktdlen,ktdlst,kdleng,kdata,template,templateidx)


      n=1
      i_001031=templateidx(n)
      n=n+1
      i_001032=templateidx(n)
      if(subtype >=9 .and. subtype <=14 ) then
         n=n+1
         i_001011=templateidx(n)
      elseif(subtype == 19) then
         n=n+1
         i_001011=templateidx(n)
      else
         n=n+1
         i_001001=templateidx(n)
         n=n+1
         i_001002=templateidx(n)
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
      i_007004=templateidx(n)
      n=n+1
      i_011192=templateidx(n)
      n=n+1
      i_011193=templateidx(n)
      n=n+1
      i_010195=templateidx(n)
      n=n+1
      i_012004=templateidx(n)
      n=n+1
      i_013192=templateidx(n)
      n=n+1
      i_224000=templateidx(n)
      n=n+1
      i_236000=templateidx(n)
      n=n+1
      i_031031=templateidx(n)
      n=n+1
      i_008023=templateidx(n)
      n=n+1
      i_224255=templateidx(n)
      n=n+1
      i_237000=templateidx(n)

      kel=200
      isubs=0
      first=1
      values=rvind
      i_224000old=i_224000
      i_008023old=i_008023
      i_224255old=i_224255
      i_237000old=i_237000

      do jhdr=1,nrows_hdr

      i_224000=i_224000old
      i_224255=i_224255old
      i_008023=i_008023old
      i_237000=i_237000old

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
         station_type=hdr(jhdr,i_station_type)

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
         if( subtype >= 1 .and. subtype <=8 ) then
             read(yident,'(i8)') station_o
         elseif(subtype >=16 .and. subtype <= 18) then
             read(yident,'(i8)') station_o
         elseif(subtype >= 21 .and. subtype <=23 ) then
             read(yident,'(i8)') station_o
         end if

         latitude=hdr(jhdr,i_lat)
         longitude=hdr(jhdr,i_lon)

         statalt  =hdr(jhdr,i_stalt)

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
            if(isubtype >= 5 .and. isubtype <=8 ) then
               ksec1(  7)=3
               if( station_type == 1)  ksec1(  7)=1
            elseif(isubtype >= 16 .and.  isubtype <=18) then
               ksec1(  7)=3
               if( station_type == 1)  ksec1(  7)=1
            else
               ksec1(  7)=isubtype
            end if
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



         values(i_001031+iptsub)=98.0_JPRB
         values(i_001032+iptsub)=65.0_JPRB
         if( subtype >= 1 .and. subtype <=8) then
            values(i_001001+iptsub)=station_o/1000
            values(i_001002+iptsub)=station_o - (station_o/1000)*1000
         elseif(subtype >=14 .and. subtype <=18) then
            values(i_001001+iptsub)=station_o/1000
            values(i_001002+iptsub)=station_o - (station_o/1000)*1000
         elseif(subtype >= 9 .and. subtype <=14) then
             ival=jhdr*1000+9
             cvals(jhdr)=yident
             values(i_001011+iptsub)=float(ival)
         elseif(subtype == 19) then
             ival=jhdr*1000+9
             cvals(jhdr)=yident
             values(i_001011+iptsub)=float(ival)
         end if
         values(i_004001+iptsub)=year
         values(i_004002+iptsub)=month
         values(i_004003+iptsub)=day
         values(i_004004+iptsub)=hour
         values(i_004005+iptsub)=minute
         values(i_005001+iptsub)=latitude
         values(i_006001+iptsub)=longitude
         values(i_007001+iptsub)=statalt

         
         do i= 1, number_of_fos

          if(i == 1) then
             jbodyold=jbody
          else
             jbody=jbodyold
          end if

         values(i_224000+iptsub)=_ZERO_
         if(i == 1) then
            values(i_236000+iptsub)=_ZERO_
         else
            values(i_237000+iptsub)=_ZERO_
         end if
         values(i_008023-2+iptsub)=98.0_JPRB
         values(i_008023-1+iptsub)=65.0_JPRB    ! 4Dvar
         values(i_008023  +iptsub)=fos(i)

         do while (body(jbody,1) == bufr_offset)

           select case ( nint(body(jbody,j_varno)))

               case (  110 )
!                            Pressure
                 if(i == 1) then
                    if(body(jbody,j_obsvalue) /= rvind) then
                       status=nint(body(jbody,j_status))
                       event1=nint(body(jbody,j_event1))
                       call gbyte(status,rejected,28,1)
                       call gbyte(event1,not_analysis_varno,15,1)
                       if( rejected == 1 .and. not_analysis_varno == 1) then
                       else
                          values(i_007004+iptsub)=body(jbody,j_obsvalue)
                          if(body(jbody,j_ppcode) == _ONE_) then
                             values(i_224255+iptsub)= errstat(jbody,errstatidx(i))
                          end if
                       end if
                    end if
                 else
                    status=nint(body(jbody,j_status))
                    event1=nint(body(jbody,j_event1))
                    call gbyte(status,rejected,28,1)
                    call gbyte(event1,not_analysis_varno,15,1)
                    if( rejected == 1 .and. not_analysis_varno == 1) then
                    else
                       values(i_224255+iptsub)= errstat(jbody,errstatidx(i))
                    end if
                 end if
               case (   41 )
!                            u wind component 10 m
                 if(i == 1) then
                    values(i_011192+iptsub)=body(jbody,j_obsvalue)
                    values(i_224255+1+iptsub)= errstat(jbody,errstatidx(i))
                    if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)
                 else
                    values(i_224255+1+iptsub)= errstat(jbody,errstatidx(i))
                 end if


               case (   42 )
!                            v wind component 10 m
                 if(i == 1) then
                    values(i_011193+iptsub)=body(jbody,j_obsvalue)
                    values(i_224255+2+iptsub)= errstat(jbody,errstatidx(i))
                    if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)
                 else
                    values(i_224255+2+iptsub)= errstat(jbody,errstatidx(i))
                 end if

               case (    1 )
!                            Height
                 if(i == 1) then
                    values(i_010195+iptsub)=rvind
                    if(body(jbody,j_obsvalue) /= rvind) then
                       values(i_010195+iptsub)=body(jbody,j_obsvalue)/9.8065_JPRB
                    end if
                    values(i_224255+3+iptsub)=rvind
                    if(errstat(jbody,errstatidx(i)) /= rvind) then
                       values(i_224255+3+iptsub)= errstat(jbody,errstatidx(i))/9.8065_JPRB
                    end if
                    if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)
                 else
                    values(i_224255+3+iptsub)=rvind
                    if(errstat(jbody,errstatidx(i)) /= rvind) then
                       values(i_224255+3+iptsub)= errstat(jbody,errstatidx(i))/9.8065_JPRB
                    end if
                 end if

               case (   39 )
!                            Temperature 2 m
                 if(i == 1) then
                    values(i_012004+iptsub)=body(jbody,j_obsvalue)
                    values(i_224255+4+iptsub)= errstat(jbody,errstatidx(i))
                    if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)
                 else
                    values(i_224255+4+iptsub)= errstat(jbody,errstatidx(i))
                 end if



               case (   58 )
!                             Relative humidity 2 m
                 if(i == 1) then
                    values(i_013192+iptsub)=rvind
                    if(body(jbody,j_obsvalue) /= rvind) then
                       values(i_013192+iptsub)=body(jbody,j_obsvalue)*100
                    end if
                    values(i_224255+5+iptsub)=rvind
                    if(errstat(jbody,errstatidx(i)) /= rvind) then
                       values(i_224255+5+iptsub)=  errstat(jbody,errstatidx(i))*100.0_JPRB
                    end if
                    if(values(i_007004+iptsub)==rvind) values(i_007004+iptsub)=body(jbody,j_press)
                 else
                    values(i_224255+5+iptsub)=rvind
                    if(errstat(jbody,errstatidx(i)) /= rvind) then
                       values(i_224255+5+iptsub)=  errstat(jbody,errstatidx(i))*100.0_JPRB
                    end if
                 end if

               case default

                  if(body(jbody,j_vertco_type) == _ONE_) then
!                 values(i_007004+iptsub)=body(jbody,j_press)
                  elseif(body(jbody,j_vertco_type) == _TWO_) then
                   values(i_010195+iptsub)=rvind
                   if(body(jbody,j_press) /= rvind) then
                     values(i_010195+iptsub)=body(jbody,j_press)/9.8065_JPRB
                   end if
                  end if

           end select


         jbody = jbody + 1
         if(jbody > nrows_body) then
            exit
         end if

         enddo ! do while (body ...

         if(i /=1 ) then
            i_237000=i_237000+11
         end if
         i_224000=i_237000-1
         i_008023=i_237000+3
         i_224255=i_237000+4

         end do ! for fos number

      if(isubs == subsets_to_pack .or. jhdr==nrows_hdr ) then

!        Set bitmap
!        -----------
         no_elements=6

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

!           Create RDB key
!           --------------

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
                      if(ksec1(6) >= 91 .and. ksec1(6) <= 97) rdbtype=4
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
                      print*,'Unknown subtype ',ksec1(6)
                      call bexit(2)
             end select
            key(:)=0
            key(1)=52
            key(2)=rdbtype               ! RDB type
            key(3)=ksec1(7)        ! bufr subtype

            call bucrkey(kel,ktdexp,ksup,ksec1,ksec3,key,values,cvals,ierr)
            if(ierr.ne.0) then
               print*,'error in bucrekey.'
               call bexit(2)
            end if

!           Pack new rdb key
!           ----------------


            call bupkey(key,ksec1,ksec2,ierr)
            if(ierr.ne.0) call bexit(2)



         ierr=0
         kdleng=3
         kbufl=jbufl
         call bufren( ksec0,ksec1,ksec2,ksec3,ksec4, &
                     ktdlen,ktdlst,kdleng,kdata,kel, &
                     kvals,values,cvals,kbufl,kbufr,ierr)
         if(ierr > 0) then
            call bexit(2)
         elseif(ierr < 0) then
            print*,'Encoding return_code=',ierr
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

 end subroutine odb2bufr_fos_001
