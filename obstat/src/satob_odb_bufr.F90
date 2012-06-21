subroutine satob_odb_bufr(ldodbtobufr,ksatidodb,kinstrodb,kctypeodb, &
                                      ksatidbufr,kinstrbufr,kctypebufr)

! Convert between odb and bufr like satob satellite and instrument 
! description

! If ldodbtobufr=.t. : convert from odb to bufr like descriptor

implicit none

logical, intent (in)    :: ldodbtobufr
integer, intent (inout) :: ksatidodb,kinstrodb,kctypeodb
integer, intent (inout) :: ksatidbufr,kinstrbufr,kctypebufr


if (ldodbtobufr) then

  select case (kinstrodb)
  case ( 02 ) 
    ksatidbufr= 52
    kinstrbufr=  1
    kctypebufr= 82
  case ( 04 ) 
    ksatidbufr= 52
    kinstrbufr=  2
    kctypebufr= 82
  case ( 06 ) 
    ksatidbufr= 52
    kinstrbufr=  3
    kctypebufr= 82
  case ( 08 ) 
    ksatidbufr= 52
    kinstrbufr=  0
    kctypebufr= 87
  case ( 10 ) 
    ksatidbufr= 52
    kinstrbufr=  1
    kctypebufr= 87
  case ( 12 ) 
    ksatidbufr= 52
    kinstrbufr=  2
    kctypebufr= 87
  case ( 14 ) 
    ksatidbufr= 52
    kinstrbufr=  5
    kctypebufr= 87
  case ( 16 ) 
    ksatidbufr= 54
    kinstrbufr=  1
    kctypebufr= 82
  case ( 18 ) 
    ksatidbufr= 54
    kinstrbufr=  2
    kctypebufr= 82
  case ( 20 ) 
    ksatidbufr= 54
    kinstrbufr=  3
    kctypebufr= 82
  case ( 22 ) 
    ksatidbufr= 54
    kinstrbufr=  0
    kctypebufr= 87
  case ( 24 ) 
    ksatidbufr= 54
    kinstrbufr=  1
    kctypebufr= 87
  case ( 26 ) 
    ksatidbufr= 54
    kinstrbufr=  2
    kctypebufr= 87
  case ( 28 ) 
    ksatidbufr= 54
    kinstrbufr=  5
    kctypebufr= 87
  case ( 30 ) 
    ksatidbufr=105
    kinstrbufr=  1
    kctypebufr= 83
  case ( 32 ) 
    ksatidbufr=125
    kinstrbufr=  3
    kctypebufr= 83
  case ( 34 ) 
    ksatidbufr=145
    kinstrbufr=  2
    kctypebufr= 83
  case ( 36 ) 
    ksatidbufr=252
    kinstrbufr=  1
    kctypebufr= 82
    !! also kctypebufr=83 !!
  case ( 38 ) 
    ksatidbufr=254
    kinstrbufr=  1
    kctypebufr= 82
    !! also kctypebufr=83 !!
  case ( 40 ) 
    ksatidbufr=272
    kinstrbufr=  3
    kctypebufr= 82
  case ( 42 ) 
    ksatidbufr=274
    kinstrbufr=  3
    kctypebufr= 82
  case ( 44 ) 
    ksatidbufr=420
    kinstrbufr=  1
    kctypebufr= 83
  case default
   write(6,*) 'satob_odb_bufr: kinstrodb ',kinstrodb
   write(6,*) 'satob_odb_bufr: satellite id/instrument code unknown'
   !!call abor1('satob_odb_bufr: satellite id/instrument code unknown')
  end select

else


  ksatidodb=ksatidbufr
  select case (ksatidbufr)
  case ( 052 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb =  2
        kctypeodb = 88
      case ( 2 ) 
        kinstrodb =  4
        kctypeodb = 88
      case ( 3 ) 
        kinstrodb =  6
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case ( 87 ) 
      select case (kinstrbufr)
      case ( 0 ) 
        kinstrodb =  8
        kctypeodb = 90
      case ( 1 ) 
        kinstrodb = 10
        kctypeodb = 90
      case ( 2 ) 
        kinstrodb = 12
        kctypeodb = 90
      case ( 5 ) 
        kinstrodb = 14
        kctypeodb = 90
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 054 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 16
        kctypeodb = 88
      case ( 2 ) 
        kinstrodb = 18
        kctypeodb = 88
      case ( 3 ) 
        kinstrodb = 20
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case ( 87 ) 
      select case (kinstrbufr)
      case ( 0 ) 
        kinstrodb = 22
        kctypeodb = 90
      case ( 1 ) 
        kinstrodb = 24
        kctypeodb = 90
      case ( 2 ) 
        kinstrodb = 26
        kctypeodb = 90
      case ( 5 ) 
        kinstrodb = 28
        kctypeodb = 90
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 105 ) 
    select case (kctypebufr)
    case ( 83 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 30
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 125 ) 
    select case (kctypebufr)
    case ( 83 ) 
      select case (kinstrbufr)
      case ( 3 ) 
        kinstrodb = 32
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 145 ) 
    select case (kctypebufr)
    case ( 83 ) 
      select case (kinstrbufr)
      case ( 2 ) 
        kinstrodb = 34
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 252 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 36
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case ( 83 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 36   ! One-to-one relationship lagging here
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 254 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 38
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case ( 83 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 38   ! One-to-one relationship lagging here
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 272 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 3 ) 
        kinstrodb = 40
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 274 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 3 ) 
        kinstrodb = 42
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case ( 420 ) 
    select case (kctypebufr)
    case ( 82 ) 
      select case (kinstrbufr)
      case ( 1 ) 
        kinstrodb = 44
        kctypeodb = 88
      case default
        call abor1('satob_odb_bufr: satellite instr/code/instrtype mix unknown')
      end select
    case default
      call abor1('satob_odb_bufr: satellite instr/codetype mix unknown')
    end select
  case default
   call abor1('satob_odb_bufr: satellite id code unknown')
  end select

endif

end
