program TestEE_CFI_Datatypes
  !  #[ documentation
  ! a little program for testing the basic ee_cfi_datatypes module.
  !
  ! Modifications:
  !   13-Oct-2008 J. de Kloe  added some tests for SetIntAd
  !   21-Apr-2009 J. de Kloe  added invalid input test for the routine
  !                           Convert_XML_to_KVT_DateTime
  !   16-May-2011 J. de Kloe  added some DateTime increment/differencing tests
  !   09-Jun-2015 J. de Kloe  adapt to changed missing_datetime handling
  !   10-Jun-2015 J. de Kloe  add a test for the end-of-mission code
  !
  !  #]
  !  #[ modules used
  use ParKind1, only:    ! For compatability with ECMWF-IFS build.
  use EE_CFI_Datatypes
  use Logging, only: CheckIfFatalErrorOccurred, GetFatalError
  use ErrorHandler, only: get_error_text
  !  #]
  !  #[ variables
  implicit none

  type(DateTimeType) :: DateTime, DateTime2
  character(len=maxlen_DateTime_XML) :: DateTime_XML
  character(len=maxlen_DateTime_KVT) :: DateTime_KVT
  character(len=19) :: datetimestring
  real(r8_) :: duration, time_increment

  integer :: error_flag
  integer(IntAd)              :: val_IntAd
  character(len=maxlen_IntAd) :: txt_IntAd
  !  #]
  print *,"Starting test program"
  !  #[ tests for the IntAd type
  ! some tests to demonstrate the correct working of the
  ! SetIntAd conversion function.
  ! Added because we had some trouble with double '-' signs
  ! when the minval_IntAd value was used, due to the fact
  ! that abs(minval_IntAd)==minval_IntAd on many (all?) compilers

  val_IntAd = minval_IntAd ! -9223372036854775808_i8_
  call SetIntAd(val_IntAd,txt_IntAd,error_flag)
  print *,"val_IntAd            = ["//txt_IntAd//"]"

  call SetIntAd_or_missing(val_IntAd,txt_IntAd,error_flag)
  print *,"val_IntAd_or_missing = ["//txt_IntAd//"]"

  val_IntAd = maxval_IntAd ! +9223372036854775807_i8_
!  val_IntAd = missing_indicator_IntAd ! = maxval_IntAd
  call SetIntAd(val_IntAd,txt_IntAd,error_flag)
  print *,"val_IntAd            = ["//txt_IntAd//"]"

  call SetIntAd_or_missing(val_IntAd,txt_IntAd,error_flag)
  print *,"val_IntAd_or_missing = ["//txt_IntAd//"]"

  val_IntAd = -923372036854775808_i8_
  call SetIntAd(val_IntAd,txt_IntAd,error_flag)
  print *,"val_IntAd            = ["//txt_IntAd//"]"

  call SetIntAd_or_missing(val_IntAd,txt_IntAd,error_flag)
  print *,"val_IntAd_or_missing = ["//txt_IntAd//"]"
  !  #]
  !  #[ print some maxlen values
  print *,"maxlen_IntAl  = ",maxlen_IntAl
  print *,"maxlen_FAdoxy = ",maxlen_FAdoxy
  !  #]
  !  #[ tests for the DateTime type
  call InitDateTime(DateTime)

  ! first print the missing datetime
  print *,"---"
  call PrintDateTime(DateTime)
  DateTime_XML = Construct_XML_DateTime(DateTime)
  print *,"DateTime_XML = ",DateTime_XML
  DateTime_KVT = Construct_KVT_DateTime(DateTime)
  print *,"DateTime_KVT = ",DateTime_KVT

  ! fill the DateTime with some test numbers
  print *,"---"
  DateTime%daycount     = 367 ! 1 year and 1 day after 1-1-2000 (=leapyear!)
  DateTime%seconds      = 15*60*60+32*60+49 ! 15:32:49
  DateTime%microseconds = 123456
  call PrintDateTime(DateTime)
  DateTime_XML = Construct_XML_DateTime(DateTime)
  print *,"DateTime_XML = ",DateTime_XML
  DateTime_KVT = Construct_KVT_DateTime(DateTime)
  print *,"DateTime_KVT = ",DateTime_KVT

  ! check KVT <=> DateTime conversion (should be reversible)
  print *,"---"
  DateTime_KVT = "31-MAY-2011 09:03:45.976543"
  print *,"DateTime_KVT = ",DateTime_KVT
  DateTime = Convert_KVT_to_Num_DateTime(DateTime_KVT)
  DateTime_KVT = "BLABLABLA"
  print *,"conversion to DateTime:"
  call PrintDateTime(DateTime)
  print *,"conversion back to DateTime_KVT:"
  DateTime_KVT = Construct_KVT_DateTime(DateTime)
  print *,"DateTime_KVT = ",DateTime_KVT

  ! check KVT <=> XML conversion (should be irreversible)
  print *,"---"
  DateTime_KVT = "13-AUG-2037 21:58:12.516392"
  print *,"DateTime_KVT = ",DateTime_KVT
  DateTime_XML = Convert_KVT_to_XML_DateTime(DateTime_KVT)
  print *,"converted to XML:"
  print *,"DateTime_XML = ",DateTime_XML
  DateTime_KVT = Convert_XML_to_KVT_DateTime(DateTime_XML,'dummy')
  if (CheckIfFatalErrorOccurred()) then
     error_flag = GetFatalError()
     print *,'ERROR reported by Convert_XML_to_KVT_DateTime: ',&
          get_error_text(error_flag,'Test_EE_CFI_Datatypes')
  end if
  print *,"converted back to KVT:"
  print *,"DateTime_KVT = ",DateTime_KVT

 ! check response of KVT <=> XML conversion on the end-of-mission input
  print *,"---"
  DateTime_XML="UTC=9999-12-31T23:59:59.000000"
  print *,"DateTime_XML = ",DateTime_XML  
  DateTime_KVT = Convert_XML_to_KVT_DateTime(DateTime_XML,'dummy')
  if (CheckIfFatalErrorOccurred()) then
     error_flag = GetFatalError()
     print *,'ERROR reported by Convert_XML_to_KVT_DateTime: ',&
          get_error_text(error_flag,'Test_EE_CFI_Datatypes')
  end if
  print *,"converted to KVT:"
  print *,"DateTime_KVT = ",DateTime_KVT

  ! check response of KVT <=> XML conversion on invalid input
  print *,"---"
  DateTime_XML="UTC=9999-99-99T99:99:99.999999"
  print *,"DateTime_XML = ",DateTime_XML  
  DateTime_KVT = Convert_XML_to_KVT_DateTime(DateTime_XML,'dummy')
  if (CheckIfFatalErrorOccurred()) then
     error_flag = GetFatalError()
     print *,'ERROR reported by Convert_XML_to_KVT_DateTime: ',&
          get_error_text(error_flag,'Test_EE_CFI_Datatypes')
  end if
  print *,"converted to KVT:"
  print *,"DateTime_KVT = ",DateTime_KVT

  ! check get_averaged_datetime()
  print *,"---2---"
  DateTime_KVT = "12-MAY-2011 09:03:45.123555"
  print *,"DateTime(1)   = ",DateTime_KVT
  DateTime = Convert_KVT_to_Num_DateTime(DateTime_KVT)
  DateTime_KVT = "12-MAY-2011 09:05:45.123777"
  print *,"DateTime(2)   = ",DateTime_KVT
  DateTime2 = Convert_KVT_to_Num_DateTime(DateTime_KVT)
  DateTime = get_averaged_datetime(DateTime,DateTime2)
  DateTime_KVT = Construct_KVT_DateTime(DateTime)
  print *,"DateTime(avg) = ",DateTime_KVT
  print *,"---"
  DateTime_KVT = "11-MAY-2011 23:56:48.100000"
  print *,"DateTime(1)   = ",DateTime_KVT
  DateTime = Convert_KVT_to_Num_DateTime(DateTime_KVT)
  DateTime_KVT = "12-MAY-2011 00:03:02.900000"
  print *,"DateTime(2)   = ",DateTime_KVT
  DateTime2 = Convert_KVT_to_Num_DateTime(DateTime_KVT)
  DateTime = get_averaged_datetime(DateTime,DateTime2)
  DateTime_KVT = Construct_KVT_DateTime(DateTime)
  print *,"DateTime(avg) = ",DateTime_KVT
  print *,"---"

  ! test cases for rounding upwards/downwards by DateTime2String()
  print *,'Tests for DateTime2String() needed by FH xml:'
  
  call SetDateTime(DateTime, 2015,10,7,11,12,0.123456_r8_)
  ! round to whole seconds, as required by xml in fixed header
  datetimestring = DateTime2String(DateTime,sep_date='-',sep_time=':')
  print *,"datetimestring 1: "//trim(datetimestring)
  datetimestring = DateTime2String(DateTime,sep_date='-',sep_time=':', &
                                   round_floor=.true.)
  print *,"datetimestring 2: "//trim(datetimestring)
  datetimestring = DateTime2String(DateTime,sep_date='-',sep_time=':', &
                                   round_ceil=.true.)
  print *,"datetimestring 3: "//trim(datetimestring)

  ! now set microseconds to exactly zero and test again
  DateTime%microseconds = 0
  datetimestring = DateTime2String(DateTime,sep_date='-',sep_time=':')
  print *,"datetimestring 4: "//trim(datetimestring)
  datetimestring = DateTime2String(DateTime,sep_date='-',sep_time=':', &
                                   round_floor=.true.)
  print *,"datetimestring 5: "//trim(datetimestring)
  datetimestring = DateTime2String(DateTime,sep_date='-',sep_time=':', &
                                   round_ceil=.true.)
  print *,"datetimestring 6: "//trim(datetimestring)
  print *,"---"
  !  #]

  !  #[ DateTime increment/differencing tests
  call SetDateTime(DateTime,2011,4,6,12,18,21.0_r8_)
  DateTime2 = DateTime
  time_increment = 123.999_r8_ ! seconds

  print *,"before:"
  call PrintDateTime(DateTime)

  call IncrementDateTime(DateTime2,time_increment)

  print *,"REALACC(12)"
  print *,"after incrementing by: ",time_increment," seconds"
  print *,"ENDREALACC"

  call PrintDateTime(DateTime2)

  duration = get_time_difference(DateTime,DateTime2)

  print *,"REALACC(12)"
  print *,"calculated difference: ",duration," [s]"
  print *,"ENDREALACC"
  !  #]

  print *,"Done with test program"
end program TestEE_CFI_Datatypes
