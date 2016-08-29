! Force input data into the format as required by the obs_preproc/ in.F90 routines of IFS
! This will lead to the loss of any geophysical observable that is not allowed in these routines
! Hans Hersbach ECMWF 2013

module report_template
  implicit none

  type rtemplate
    integer :: nrow   ! Number of rows in one level or report
    integer, pointer ::  varno(:) => NULL()
    integer, pointer ::  ppcod(:) => NULL()
  end type rtemplate

contains

 function report_entryo(t,ivarno,ippcod)
   implicit none
   integer          :: report_entryo,ivarno,ippcod
   type (rtemplate) :: t

   integer jvarno,i

   report_entryo=0
   do i=1,t%nrow
     if (ivarno/=t%varno(i)) cycle
     if (ippcod/=t%ppcod(i)) cycle
     report_entryo=i
     exit
   enddo
 end function report_entryo

 subroutine create_template(ireportype,t,nrow,lmlev)
   ! define msl (i.e., varno=110;ppcode=0) as varno=110
   implicit none
   integer          :: ireportype,nrow
   type (rtemplate) :: t
   logical          :: lmlev

   nrow=0
   lmlev=.false.
   if (associated(t%varno )) deallocate(t%varno )
   if (associated(t%ppcod )) deallocate(t%ppcod )
   select case (ireportype)

     case (5018,5006,5007,5008,5009,5010,5011,5012,5070,5022,5023) ! RESAT
       nrow= 1 ; allocate(t%varno(nrow),t%ppcod(nrow))
       lmlev=.true.
       t%ppcod( :)=   0
       t%varno( 1)= 206 ! Ozone Dobson
 
     case (8001,8002,8003,8004,8005,8006,8007,8008,8009,8010,&
        &  8011,8012,8013,8014,8015,8016,8017,8018,8019,8020,&
        &  8021,8022,8023,8024,8025,8026,8027,8028,8029,8030,&
        &  8031,8032,8033,8034,8035,8036,8037,8038,8039,8040,&
        &  8041,8042,8043,8044                              ) ! SATOB
       nrow= 5 ; allocate(t%varno(nrow),t%ppcod(nrow))
       lmlev=.false.
       t%ppcod( :)=   0
       t%varno( 1)=   2 ! Temperature K
       t%varno( 2)=   3 ! Wind Component (u) ms−1
       t%varno( 3)=   4 ! Wind Component (v) ms−1
       t%varno( 4)= 111 ! Wind Direction (degree)
       t%varno( 5)= 112 ! Wind Speed (m/s)

     case (16001,16002,16003) ! SYNOP
       nrow=24 ; allocate(t%varno(nrow),t%ppcod(nrow))
       t%ppcod( :)=   0
       t%varno( 1)= 110 ; t%ppcod( 1)= 1 ! Surface pressure
       t%varno( 2)= 110                  ! Mean sea level pressure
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
       nrow= 8 ; allocate(t%varno(nrow),t%ppcod(nrow))
       t%ppcod( :)=   0
       t%varno( 1)= 110 ; t%ppcod( 1)= 1 ! Surface pressure
       t%varno( 2)=  39
       t%varno( 3)=  40
       t%varno( 4)=  58 
       t%varno( 5)= 111
       t%varno( 6)= 112
       t%varno( 7)=  41
       t%varno( 8)=  42

     case (16005,16006,16007,16008,16009,16010,16049,16050,16051,16052,16053,16054,&
        &  16055,16056,16057,16060,16061) ! DRIBU, SHIP and a range of new reportypes
       nrow=25 ; allocate(t%varno(nrow),t%ppcod(nrow))
       t%ppcod( :)=   0
       t%varno( 1)=  83
       t%varno( 2)=  82
       t%varno( 3)= 110 ; t%ppcod( 3)= 1 ! Surface pressure
       t%varno( 4)= 110                  ! Mean sea level pressure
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
       nrow= 6 ; allocate(t%varno(nrow),t%ppcod(nrow))
       lmlev=.true.
       t%ppcod( :)=   0
       t%varno( 1)=   1
       t%varno( 2)=   2
       t%varno( 3)=   3
       t%varno( 4)=   4
       t%varno( 5)= 111
       t%varno( 6)= 112
       t%varno( 6)=  29

     case (16013,16014,16015,16016,16017,16018) ! PILOT
       nrow= 5 ; allocate(t%varno(nrow),t%ppcod(nrow))
       lmlev=.true.
       t%ppcod( :)=   0
       t%varno( 1)=   1 ! Geopotential (Z) m2s−2
       t%varno( 2)=   3 ! Wind Component (u) ms−1
       t%varno( 3)=   4 ! Wind Component (v) ms−1
       t%varno( 4)= 111 ! Wind Direction (degree)
       t%varno( 5)= 112 ! Wind Speed (m/s)

     case (16019,16020,16021,16022,16023,16024) ! TEMP
       nrow= 9 ; allocate(t%varno(nrow),t%ppcod(nrow))
       lmlev=.true.
       t%ppcod( :)=   0
       t%varno( 1)=   1 ! Geopotential (Z) m2s−2
       t%varno( 2)=   2 ! Temperature K
       t%varno( 3)=  59 ! Dew Point K
       t%varno( 4)=   3 ! Wind Component (u) ms−1
       t%varno( 5)=   4 ! Wind Component (v) ms−1
       t%varno( 6)=   7 ! Specific Humidity (Q) kgkg−1
       t%varno( 7)=  29 ! Relative Humidity (RH) numeric
       t%varno( 8)= 111 ! Wind Direction (degree)
       t%varno( 9)= 112 ! Wind Speed (m/s)

     case (16026,16027,16028,16029,16030) ! AIREP
       nrow= 5 ; allocate(t%varno(nrow),t%ppcod(nrow))
       lmlev=.true.
       t%ppcod( :)=   0
       t%varno( 1)=   2 ! Temperature K
       t%varno( 2)=   3 ! Wind Component (u) ms−1
       t%varno( 3)=   4 ! Wind Component (v) ms−1
       t%varno( 4)= 111 ! Wind Direction (degree)
       t%varno( 5)= 112 ! Wind Speed (m/s)

   end select
   t%nrow=nrow

 end subroutine create_template

end module report_template

