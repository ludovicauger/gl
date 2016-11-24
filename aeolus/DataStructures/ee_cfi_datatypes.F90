module EE_CFI_Datatypes
  !  #[ Documentation
  !
  ! a module to contain type definitions for the datatypes
  ! used in the ee_cfi file definitions
  !
  !  Written by:  J. de Kloe, KNMI
  !  Created:     29-Sep-2005
  !
  !  Modifications:
  !  28-Nov-2005 P. Poli    Fixed bug in Convert_KVT_to_XML_DateTime
  !  29-Nov-2005 P. Poli    Added routine Convert_DateTime_to_XMLKVT
  !  01-Dec-2005 P. Poli    Changed Remove_Plus_Sign. Routine now also
  !                         removes unnecessary zeros.
  !  06-Jan-2006 J. de Kloe DateTime module updated to use r8_ for seconds
  !  06-Jan-2006 J. de Kloe added helper routines for the new DateTimeType
  !  23-Jan-2006 J. de Kloe added wrappers around the to/from_bin_file 
  !                         routines to define which EE_CFI datatype maps
  !                         to which routine in DirectBinaryIO
  !  25-Jan-2006 J. de Kloe replaced the interface statements by renaming
  !                         inside the use statement: "use ..=>.."
  !  18-Feb-2006 J. de Kloe added SetBoolXML/KVT routines
  !  20-Feb-2006 J. de Kloe added Real2Int*() functions
  !  22-Feb-2006 J. de Kloe added Real8_to_Int*() functions
  !  27-Feb-2006 D. Tan     fix for Real2IntAul
  !  06-Mar-2006 D. Tan     Overload 5 Real2IntA* functions
  !  13-Mar-2006 J. de Kloe added GetIntAuc and GetIntAus routines
  !  15-Mar-2006 J. de Kloe added the SetFAdoFull_or_Missing routine
  !  11-Apr-2006 J. de Kloe added the SetIntAs_or_missing,
  !                         SetIntAus_or_missing and GetFAdoxy
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  13-Sep-2006 J. de Kloe renamed the real8_to_Int* functions to
  !                         FAdoxy_to_Int*, and deleted the realr_to_Int*
  !                         functions and related interface blocks
  !  31-Oct-2006 J. de Kloe resolved some gfortran compatibility ussues
  !  01-Nov-2006 J. de Kloe added get_averaged_datetime/get_time_difference
  !  06-Nov-2006 P. Poli    moved int2txt to the present module (to handle
  !                         unsigned integers, unknown in module numerics)
  !  15-Feb-2007 J. de Kloe added function Convert_JobOrd_to_Num_DateTime
  !  09-Mar-2007 J. de Kloe added write_SpareBytes_to_bin_file and
  !                         read_SpareBytes_from_bin_file aliasses
  !  27-Jul-2007 J. de Kloe added function DateTimeMissing()
  !                         added subroutine CheckWithinTimeRange()
  !  31-Jul-2007 J. de Kloe added missing handlers for several DateTime
  !                         subroutines and functions
  !  13-Nov-2007 J. de Kloe changed xml datetime format to have
  !                         microsecond precision
  !  14-Nov-2007 J. de Kloe introduced missing string values
  !                         missing_DateTime_XML and missing_DateTime_KVT
  !  08-Jan-2008 J. de Kloe added subroutine GetIntAc
  !  09-Jan-2008 J. de Kloe changed the XML/KVT missing string
  !                         values for DateTime
  !  16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !  21-Feb-2008 J. de Kloe made workarounds in the DateTime xml handling
  !                         explicit with workaround switches
  !  26-Feb-2008 P. Poli    Added SetIntAc_or_missing
  !                         Removed int1_2txt from generic int2txt
  !  10-Jun-2008 J. de Kloe added generic form of read_DateTime_from_bin_file
  !  12-Jun-2008 J. de Kloe reversed printing order of bits in SetIntAucFlags
  !  25-Sep-2008 J. de Kloe added aliases for write/read_logical1_to_bin_file
  !  26-Sep-2008 J. de Kloe added a number of NaN and Inf tests
  !  07-Oct-2008 J. de Kloe force input parameters of the btest() function to 
  !                         have identical integer type, to prevent ANSI 
  !                         warnings on SUNOS
  !  13-Oct-2008 J. de Kloe fix the double '-' printing bug in SetIntAd
  !                         and add some missing SetInt*_or_missing routines
  !  23-Oct-2008 J. de Kloe added missing routines for the integer types
  !  07-Nov-2008 J. de Kloe add handling for special start/end-of-mission
  !                         datetime codes
  !  11-Dec-2008 J. de Kloe fix bug in handling missing dates in
  !                         function DateTime2String
  !  12-Dec-2008 J. de Kloe workaround for gfortran bug in SetIntAd
  !  21-Apr-2009 J. de Kloe added some extra date-time validity checks
  !  05-Jan-2010 J. de Kloe added GetBoolXML, GetBoolKVT and
  !                         moved the Get*from_xml_tree subroutines here 
  !                         from the l2b_auxpar_datastructure module
  !  19-Jan-2010 J. de Kloe added GetIntAuc_from_xml_tree
  !                         and added some additional safety checks
  !  16-Nov-2010 J. de Kloe reorganise some missing_indicators and added
  !                         warn_only flag to the Check_Unit_from_xml_tree
  !                         subroutine
  !  01-Dec-2010 J. de Kloe add a silent flag to the call to 
  !                         xml_tree_read_string_attribute
  !  10-Mar-2011 J. de Kloe added function SetIntAusFlags
  !  23-May-2011 J. de Kloe comment some (not yet) used variables
  !  01-Jun-2011 J. de Kloe rename 'value' variable
  !                         remove no longer used int2txt functions
  !  03-Nov-2011 J. de Kloe remove obsolete fileformat workaround
  !  18-Nov-2011 J. de Kloe added bit handling helper routines
  !                         ee_bit_set, ee_bit_clear, ee_bit_test
  !  02-Jan-2012 J. de Kloe added some int-to-real conversion functions
  !  16-Feb-2012 J. de Kloe change c_bytelen_* parameters to default integer
  !  14-Mar-2012 J. de Kloe add an extra safety check on missing dates
  !                         in Get_Date_from_DateTime
  !  10-Feb-2012 J. de Kloe adapt interface statements to F90 standard
  !  28-Feb-2014 J. de Kloe adapt to rename in directbinaryio
  !  08-Apr-2014 J. de Kloe adapt to rename in directbinaryio
  !  11-Mar-2015 J. de Kloe update end-of-mission xml datetime constant
  !                         and add exception for start-of-mission xml
  !                         datetime constant.
  !  08-Jun-2015 J. de Kloe introduce an existing 1970 date as missing datetime
  !  09-Jun-2015 J. de Kloe add tagname to Convert_XML_to_*_DateTime calls
  !  10-Jun-2015 J. de Kloe adapt to end-of-mission date handling
  !  08-Jul-2015 J. de Kloe update some datetime constants
  !  09-Jul-2015 J. de Kloe implement function Compare_DateTimes
  !  12-Oct-2015 J. de Kloe add fix for DateTime2String in case
  !                         microseconds are exactly zero
  !  08-Jan-2016 M. Rennie  Add FAdo23 for benefit of AUX_RBC version 3.2
  !  17-Feb_2016 J. de Kloe small bugfix in get_time_difference
  !  21-Jun-2016 J. de Kloe print missing in full for SetIntAul_or_missing
  !  13-Jul-2016 J. de Kloe implement do_range_check for integers
  !                         and NaN/Inf checks when reading/writing FAdoxy
  !  22-Jul-2016 J. de Kloe implement workaround_allow_capitals
  !                         in subroutine GetBoolXML
  !  09-Aug-2016 J. de Kloe add optional workaround_long_path switch in
  !                         GetIntAuc_from_xml_tree and GetFAdoxy_from_xml_tree
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  ! specify more explicitely which fortran data type corresponds to
  ! which ee_cfi data type, by renaming the reading/writing routines,
  ! routing them all through this module also has the advantage that is
  ! is rather easy (might we need it) to replace them by (for example)
  ! calls to c/c++ routines.
  USE DirectBinaryIO, only: &
       DirectBinaryIO_fileunit_type, &
       write_SpareBytes_to_bin_file  => write_spare_bytes_to_bin_file, &
       read_SpareBytes_from_bin_file => read_spare_bytes_from_bin_file,  &
       write_Boolean_to_bin_file     => write_logical1_to_bin_file, &
       read_Boolean_from_bin_file    => read_logical1_from_bin_file, &
       write_IntAc_to_bin_file   => write_int1_to_bin_file,      &
       write_IntAs_to_bin_file   => write_int2_to_bin_file,      &
       write_IntAl_to_bin_file   => write_int4_to_bin_file,      &
       write_IntAd_to_bin_file   => write_int8_to_bin_file,      &
       read_IntAc_from_bin_file  => read_int1_from_bin_file,     &
       read_IntAs_from_bin_file  => read_int2_from_bin_file,     &
       read_IntAl_from_bin_file  => read_int4_from_bin_file,     &
       read_IntAd_from_bin_file  => read_int8_from_bin_file,     &
       write_IntAuc_to_bin_file  => write_uns_int1_to_bin_file,  &
       write_IntAus_to_bin_file  => write_uns_int2_to_bin_file,  &
       write_IntAul_to_bin_file  => write_uns_int4_to_bin_file,  &
       read_IntAuc_from_bin_file => read_uns_int1_from_bin_file, &
       read_IntAus_from_bin_file => read_uns_int2_from_bin_file, &
       read_IntAul_from_bin_file => read_uns_int4_from_bin_file, &
       !write_FAdoxy_to_bin_file  => write_real8_to_bin_file,     &
       !read_FAdoxy_from_bin_file => read_real8_from_bin_file,    &
       write_real8_to_bin_file,     &
       read_real8_from_bin_file,    &
       BufferedFile_type, &
       read_IntAus_from_buffbin_file => read_uns_int2_from_buffbin_file, &
       read_IntAul_from_buffbin_file => read_uns_int4_from_buffbin_file, &
       read_IntAd_from_buffbin_file  => read_int8_from_buffbin_file,     &
       read_FAdoxy_from_buffbin_file => read_real8_from_buffbin_file

  USE XML_module, only: max_str_len, xml_node_type, xml_node_get_string,&
                        check_length_xml_item, xml_tree_add_child, &
                        xml_tree_read_string_attribute, &
                        xml_tree_add_and_set_attribute, &
                        xml_tree_set_string_node_value

  USE numerics, only: i8_, i4_, i2_, i1_, r8_, r4_, &
                      missing_real, missing_int, &
                      missing_indicator_integer_i2_, &
                      missing_indicator_integer_i4_, &
                      missing_indicator_integer_i8_, &
                      missing_indicator_real_r8, &
                      is_NaN, is_PosInf, is_NegInf

  USE ErrorHandler, only: no_error, error_reading_file, error_writing_file, &
                          error_programming, error_xml, &
                          error_numerics_NaN_detected, &
                          error_numerics_Inf_detected, &
                          error_out_of_valid_range
  USE DateTimeMod, only: date_type, init_date, print_date, set_date, &
                         time_type, init_time, print_time, set_time, &
                         convert_int_to_date, convert_date_to_int,&
                         conv_date_to_daycount, conv_daycount_to_date,&
                         convert_real_to_time, convert_time_to_real, &
                         get_current_date_time, time2string, date2string,&
                         time2string_sep, date2string_sep, test_time, &
                         test_date, increment_datetime, end_of_mission, &
                         set_date_to_missing, set_time_to_missing
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  !  #]
  !  #[ Type definitions and parameters
  implicit none

  !  #[ type definitions

  ! type String  corresponds to fortran type character(len=*)
  ! type Enum    corresponds to fortran type character(len=1) or i1_
  ! (so only 256 values are possible, but these may have human readable
  !  names, so the string representation may be much longer than 1 char)
  ! type Boolean corresponds to fortran type logical
  ! type IntAuc corresponds to fortran type i2_ (c: 1 byte unsigned char int)
  integer, parameter :: IntAuc = i2_
  ! type IntAc  corresponds to fortran type i1_ (c: 1 byte signed char int)
  integer, parameter :: IntAc  = i1_
  ! type IntAus corresponds to fortran type i4_ (c: 2 byte unsigned short int)
  integer, parameter :: IntAus = i4_
  ! type IntAs  corresponds to fortran type i2_ (c: 2 byte signed short int)
  integer, parameter :: IntAs  = i2_
  ! type IntAul corresponds to fortran type i8_ (c: 4 byte unsigned int)
  integer, parameter :: IntAul = i8_
  ! type IntAl  corresponds to fortran type i4_ (c: 4 byte signed int)
  integer, parameter :: IntAl  = i4_
  ! type IntAd  corresponds to fortran type i8_ (c: 8 byte signed int)
  integer, parameter :: IntAd  = i8_
  ! type FAdoxy corresponds to fortran type r8_ (c: 8 byte real)
  ! (represented as string with x digits before and y digits after 
  !  the decimal point, with the sign at the beginning. 
  !  So 123.4567 is op type FOdo34 )
  integer, parameter :: FAdoxy = r8_

  ! type DateTime corresponds to a fortran type character(len=*)
  !     with length 23 for xml files and 27 for KVT format
  !     (who invented this kind of nonsense?)
  !     The c-datatype is a struct of 3 long integers, 1 signed, 2 unsigned
  ! the numerical fortran representation will be:
  TYPE DateTimeType
     integer(IntAl)  :: daycount ! since 1-1-2000 0:0 h (may be negative)
     integer(IntAul) :: seconds  ! elapsed since beginning of the day
     integer(IntAul) :: microseconds ! elapsed since start of last second
  END TYPE DateTimeType
  ! bytesize in fortran will be: 4+8+8=20
  ! bytesize in c       will be: 4+4+4=12
  !  #]

  !  #[ allowed lengths for Boolean

  integer, parameter :: c_bytelen_Bool = 1
  integer, parameter :: maxlen_BoolXML = 5 ! allowed values are: True/False
  integer, parameter :: maxlen_BoolKVT = 1 ! allowed values are: 1/0

  !  #]
  !  #[ allowed integer string lengths, ranges and formats

  ! lengths needed to convert to strings       ! example/valid range
  integer, parameter :: maxlen_IntAuc = 4  !           0 ...   +255
  integer, parameter :: maxlen_IntAc  = 4  !        -128 ...   +127
  integer, parameter :: maxlen_IntAus = 6  !           0 ... +65535
  integer, parameter :: maxlen_IntAs  = 6  !      -32768 ... +32767
  integer, parameter :: maxlen_IntAul = 11 !           0 ... +4294967295
  integer, parameter :: maxlen_IntAl  = 11 ! -2147483648 ... +2147483647
  integer, parameter :: maxlen_IntAd  = 21 ! -9223372036854775808 ...
  !                                        ! +9223372036854775807
  ! NOTE: a size of 20 would be sufficient in principle, but since 
  ! the L1BP uses 21 chars, and we prefer to have common KVT handling
  ! for all files, we will follow the size used by the L1B project.
 
  ! IntAuc used for storing flags (8 bits)
  integer, parameter :: maxlen_IntAucFlags = 8  ! FFFFFFFF ... TTTTTTTT

  ! IntAus used for storing flags (16 bits)
  integer, parameter :: maxlen_IntAusFlags = 16 ! FFFF..FFFF ... TTTT..TTTT

  ! allowed integer ranges
  integer(IntAuc), parameter :: minval_IntAuc =      0
  integer(IntAuc), parameter :: maxval_IntAuc =    255
  integer(IntAc),  parameter :: minval_IntAc  =   -128
  integer(IntAc),  parameter :: maxval_IntAc  =    127
  integer(IntAus), parameter :: minval_IntAus =      0
  integer(IntAus), parameter :: maxval_IntAus =  65535
  integer(IntAs),  parameter :: minval_IntAs  = -32768
  integer(IntAs),  parameter :: maxval_IntAs  =  32767
  integer(IntAul), parameter :: minval_IntAul =           0
  integer(IntAul), parameter :: maxval_IntAul =  4294967295_i8_
  ! WARNING: gfortran interprets the constant -2147483648
  ! as the integer +2147483648 and then applies the unary_minus()
  ! function on it to get the value. Therefore the next line fails
  ! with an out of range warning !!!
  !integer(IntAl),  parameter :: minval_IntAl  = -2147483648
  ! so replace it with this simple workaround to make it portable:
  integer(IntAl),  parameter :: minval_IntAl  = -2147483647 - 1
  integer(IntAl),  parameter :: maxval_IntAl  =  2147483647
  ! warning the number 9223372036854775808_i8_ is out of range for 8 byte
  ! integers, and since some compilers first store this number and then
  ! apply the "-" operator on it, this fails with for example the ifort
  ! compiler. Therefore the trick used here is to first define
  ! -9223372036854775807_i8_ and then subtract one from it.
  ! Note that this has nothing to do with a "symmetric" definition
  ! if integers, as we suspected earlier (also for the nagware compiler)
  integer(IntAd),  parameter :: minval_IntAd  = -9223372036854775807_i8_-1_i8_
  integer(IntAd),  parameter :: maxval_IntAd  =  9223372036854775807_i8_

  integer(IntAc),  parameter :: missing_indicator_IntAc  = maxval_IntAc
  integer(IntAuc), parameter :: missing_indicator_IntAuc = maxval_IntAuc
  integer(IntAs),  parameter :: missing_indicator_IntAs  = maxval_IntAs
  integer(IntAus), parameter :: missing_indicator_IntAus = maxval_IntAus
  integer(IntAl),  parameter :: missing_indicator_IntAl  = maxval_IntAl
  integer(IntAul), parameter :: missing_indicator_IntAul = maxval_IntAul
  integer(IntAd),  parameter :: missing_indicator_IntAd  = maxval_IntAd

  ! integer formats
  character(len=*), parameter :: format_IntAuc = "(i4)"
  character(len=*), parameter :: format_IntAc  = "(i4)"
  character(len=*), parameter :: format_IntAus = "(i6)"
  character(len=*), parameter :: format_IntAs  = "(i6)"
  character(len=*), parameter :: format_IntAul = "(i11)"
  character(len=*), parameter :: format_IntAl  = "(i11)"
  character(len=*), parameter :: format_IntAd  = "(i21)"
  ! NOTE: a size of 20 would be sufficient in principle, but since 
  ! the L1BP uses 21 chars, and we prefer to have common KVT handling
  ! for all files, we will follow the size used by the L1B project.

  ! to compose the DataSetDescriptors we need the size of these datatypes
  ! when written in c-format to the binary file, so specify them here:
  integer, parameter :: c_bytelen_IntAuc = 1
  integer, parameter :: c_bytelen_IntAc  = 1
  integer, parameter :: c_bytelen_IntAus = 2
  integer, parameter :: c_bytelen_IntAs  = 2
  integer, parameter :: c_bytelen_IntAul = 4
  integer, parameter :: c_bytelen_IntAl  = 4
  integer, parameter :: c_bytelen_IntAd  = 8

  !  #]
  !  #[ allowed length for DateTime

  ! lengths for string representations of each type
  integer, parameter :: maxlen_DateTime_XML      = 30
  integer, parameter :: maxlen_DateTime_XML_old  = 23
  integer, parameter :: maxlen_DateTime_KVT      = 27
  integer, parameter :: maxlen_DateTime_JobOrder = 21
  ! note that this joborder datetime length is redefined in
  ! joborder_datastructure.F90. Using that one here would mean
  ! a dependency for ee_cfi_datatypes on that module, which is not
  ! very desired right now.
  ! format "YYYYMMDD_HHMMSSSSSSSS"

  ! use these missing strings to fill missing fields in our files, rather 
  ! than "[missing]" to prevent complaints from ESA that we are using
  ! "invalid" strings that they cannot parse with their validation tools
  character(len=*), parameter :: missing_DateTime_XML = &
       "UTC=1970-01-01T00:00:00.000000"
  character(len=*), parameter :: missing_DateTime_FH_XML = &
       "UTC=1970-01-01T00:00:00"
  character(len=*), parameter :: missing_DateTime_KVT = &
       "01-JAN-1970 00:00:00.000000"

  ! Special codes for start and end of mission
  ! see AE-IPF-197 for end-of-mission
  ! start-of-mission seems no longer needed.
  character(len=*), parameter :: DateTime_StartOfMission_FH_XML = &
                                 "UTC=0000-00-00T00:00:00"
  character(len=*), parameter :: DateTime_EndOfMission_FH_XML = &
                                 "UTC=9999-12-31T23:59:59"
  character(len=*), parameter :: DateTime_StartOfMission_XML = &
                                 "UTC=0000-00-00T00:00:00.000000"
  character(len=*), parameter :: DateTime_EndOfMission_XML = &
                                 "UTC=9999-12-31T23:59:59.999999"

  integer, parameter :: c_bytelen_DateTime = &
       c_bytelen_IntAl + 2*c_bytelen_IntAul ! = 3*4=12

  type(DateTimeType), parameter :: &
       missing_indicator_DateTime = DateTimeType(minval_IntAl,0_IntAul,0_IntAul)
  type(DateTimeType), parameter :: &
       DateTime_StartOfMission    = DateTimeType(minval_IntAl,0_IntAul,1_IntAul)
  type(DateTimeType), parameter :: &
       DateTime_EndOfMission      = DateTimeType(minval_IntAl,0_IntAul,2_IntAul)

  !  #]
  !  #[ allowed real string lengths, ranges and formats

  ! lengths needed to convert to strings    ! example value
  integer, parameter :: maxlen_FAdo06  = 8  !        +.123456
  integer, parameter :: maxlen_FAdo14  = 7  !       +3.4567
  integer, parameter :: maxlen_FAdo22  = 6  !      +23.45
  integer, parameter :: maxlen_FAdo23  = 7  !      +23.451
  integer, parameter :: maxlen_FAdo31  = 6  !     +123.4
  integer, parameter :: maxlen_FAdo32  = 7  !     +123.45
  integer, parameter :: maxlen_FAdo36  = 11 !     +123.456789
  integer, parameter :: maxlen_FAdo41  = 7  !    +1234.5
  integer, parameter :: maxlen_FAdo46  = 12 !    +1234.567123
  integer, parameter :: maxlen_FAdo56  = 13 !   +12345.123456
  integer, parameter :: maxlen_FAdo73  = 12 ! +1234567.123
  integer, parameter :: maxlen_FAdo76  = 15 ! +1234567.123456
  ! the MDA L1B_iodd document (version 2, 6-5-2005)
  ! does not specify the values for xy, just the total field
  ! width of 15, so I'll need this next one too
  integer, parameter :: maxlen_FAdoxy         = 35 ! 15 is too small !
  ! we have used maxlen_FAdoxy by accident, even if we intended to use
  ! maxlen_FAdoxy_full, and this trashes our code. So for safety
  ! set both to a length of 35.
  integer, parameter :: maxlen_FAdoxy_full    = 35 !

  ! allowed real ranges
  real(r8_), parameter :: minval_FAdo06  =   -0.999999_r8_
  real(r8_), parameter :: maxval_FAdo06  =    0.999999_r8_
  !
  real(r8_), parameter :: minval_FAdo14  =   -9.9999_r8_
  real(r8_), parameter :: maxval_FAdo14  =    9.9999_r8_
  !
  real(r8_), parameter :: minval_FAdo22  =  -99.99_r8_
  real(r8_), parameter :: maxval_FAdo22  =   99.99_r8_
  !
  real(r8_), parameter :: minval_FAdo23  =  -99.999_r8_
  real(r8_), parameter :: maxval_FAdo23  =   99.999_r8_
  !
  real(r8_), parameter :: minval_FAdo31  = -999.9_r8_
  real(r8_), parameter :: maxval_FAdo31  =  999.9_r8_
  !
  real(r8_), parameter :: minval_FAdo32  = -999.99_r8_
  real(r8_), parameter :: maxval_FAdo32  =  999.99_r8_
  !
  real(r8_), parameter :: minval_FAdo36  = -999.999999_r8_
  real(r8_), parameter :: maxval_FAdo36  =  999.999999_r8_
  !
  real(r8_), parameter :: minval_FAdo41  = -9999.9_r8_
  real(r8_), parameter :: maxval_FAdo41  =  9999.9_r8_
  !
  real(r8_), parameter :: minval_FAdo46  = -9999.999999_r8_
  real(r8_), parameter :: maxval_FAdo46  =  9999.999999_r8_
  !       WARNING: for some compiler implementations this maxval
  !                might be represented as: 10000.000000 !!!!!!!!!
  !                due to rounding/representation errors
  !
  real(r8_), parameter :: minval_FAdo56  = -99999.999999_r8_
  real(r8_), parameter :: maxval_FAdo56  =  99999.999999_r8_
  !
  real(r8_), parameter :: minval_FAdo73  = -9999999.999_r8_
  real(r8_), parameter :: maxval_FAdo73  =  9999999.999_r8_
  !
  real(r8_), parameter :: minval_FAdo76  = -9999999.999999_r8_
  real(r8_), parameter :: maxval_FAdo76  =  9999999.999999_r8_

  real(FAdoxy), parameter :: missing_indicator_FAdoxy = &
       missing_indicator_real_r8

  ! these are for use in textualt/xml output files only
  real(FAdoxy), parameter :: missing_indicator_FAdo06 = maxval_FAdo06
  real(FAdoxy), parameter :: missing_indicator_FAdo14 = maxval_FAdo14
  real(FAdoxy), parameter :: missing_indicator_FAdo22 = maxval_FAdo22
  real(FAdoxy), parameter :: missing_indicator_FAdo23 = maxval_FAdo23
  real(FAdoxy), parameter :: missing_indicator_FAdo31 = maxval_FAdo31
  real(FAdoxy), parameter :: missing_indicator_FAdo32 = maxval_FAdo32
  real(FAdoxy), parameter :: missing_indicator_FAdo36 = maxval_FAdo36
  real(FAdoxy), parameter :: missing_indicator_FAdo46 = maxval_FAdo46
  real(FAdoxy), parameter :: missing_indicator_FAdo56 = maxval_FAdo56
  real(FAdoxy), parameter :: missing_indicator_FAdo73 = maxval_FAdo73
  real(FAdoxy), parameter :: missing_indicator_FAdo76 = maxval_FAdo76

  ! real formats
  character(len=*), parameter :: format_FAdo06 = "(f8.6)"
  character(len=*), parameter :: format_FAdo14 = "(f7.4)"
  character(len=*), parameter :: format_FAdo22 = "(f6.2)"
  character(len=*), parameter :: format_FAdo23 = "(f7.3)"
  character(len=*), parameter :: format_FAdo31 = "(f6.1)"
  character(len=*), parameter :: format_FAdo32 = "(f7.2)"
  character(len=*), parameter :: format_FAdo36 = "(f11.6)"
  character(len=*), parameter :: format_FAdo41 = "(f7.1)"
  character(len=*), parameter :: format_FAdo46 = "(f12.6)"
  character(len=*), parameter :: format_FAdo56 = "(f13.6)"
  character(len=*), parameter :: format_FAdo73 = "(f12.3)"
  character(len=*), parameter :: format_FAdo76 = "(f15.6)"

  ! to compose the DataSetDescriptors we need the size of these datatypes
  ! when written in c-format to the binary file, so specify them here:
  integer, parameter :: c_bytelen_FAdoxy = 8

  !  #]

  !  #]
  !  #[ interfaces for overloading functions
  ! overload the write_DateTime_to_bin_file routine to allow
  ! different types of fileunits
  INTERFACE write_DateTime_to_bin_file
     module procedure write_DateTime_to_buffbin_file,  & ! old buffered type
                      write_DateTime_to_unbuffbinfile, & ! old direct type
                      write_DateTime_to_genbin_file      ! new generic type
  END INTERFACE
  INTERFACE read_DateTime_from_bin_file
     module procedure read_DateTime_from_buffbin_file,  & ! old buffered type
                      read_DateTime_frm_unbuffbinfile, &  ! old direct type
                      read_DateTime_from_genbin_file      ! new generic type
  END INTERFACE
  INTERFACE ee_bit_set
     module procedure ee_bit_set_IntAuc, & !  8-bit version
                      ee_bit_set_IntAus    ! 16-bit version
  END INTERFACE
  INTERFACE ee_bit_clear
     module procedure ee_bit_clear_IntAuc, & !  8-bit version
                      ee_bit_clear_IntAus    ! 16-bit version
  END INTERFACE
  INTERFACE ee_bit_test
     module procedure ee_bit_test_IntAuc, & !  8-bit version
                      ee_bit_test_IntAus    ! 16-bit version
  END INTERFACE
  !  #]
  !  #[ Module interface
  ! all is public for the moment
  !  #]
contains
  !---------------------------------------
  !  #[ Remark on bit handling
  ! This block of bit handling wrapper routines has been
  ! added to make explicit that the bit counting by c-code
  ! is reverse from the bit counting by fortran code
  ! i.e. for a one byte unsigned integer with value -127
  ! the L1B c code considers bit 1 to be set, but the standard
  ! fortran btest() function considers bit 7 to be set.
  ! On the oppsite side of the byte for value +1
  ! the L1B c code considers bit 8 to be set, but the standard
  ! fortran btest() function considers bit 0 to be set.
  !
  ! This was checked with this little piece of code:
  ! program bit_testje
  !   integer*1::i
  !   i=1 !-128
  !   print *,i
  !   do j=1,8
  !      IF (btest(i, j-1)) print *,'bit ',j,' is set'
  !   end do
  ! end program bit_testje
  !
  ! Even if this is easy to code in each place where we use bits,
  ! it is better to make this explicit here since this is part
  ! of the ee-binary-datatype definitions that we have to use.
  !
  !  #]
  !---------------------------------------
  subroutine ee_bit_set_IntAuc(byte_with_flags,bit_nr)
    !  #[
    integer(IntAuc), intent(inout) :: byte_with_flags ! modified
    integer,         intent(in)    :: bit_nr ! allowed values are 1 upto 8

    byte_with_flags = ibset(byte_with_flags, int(8-bit_nr,IntAuc))
    
  end subroutine ee_bit_set_IntAuc
    !  #]
  subroutine ee_bit_clear_IntAuc(byte_with_flags,bit_nr)
    !  #[
    integer(IntAuc), intent(inout) :: byte_with_flags ! modified
    integer,         intent(in)    :: bit_nr ! allowed values are 1 upto 8

    byte_with_flags = ibclr(byte_with_flags, int(8-bit_nr,IntAuc))

  end subroutine ee_bit_clear_IntAuc
    !  #]
  function ee_bit_test_IntAuc(byte_with_flags,bit_nr) result(bit_is_set)
    !  #[
    integer(IntAuc), intent(in) :: byte_with_flags
    integer,         intent(in) :: bit_nr ! allowed values are 1 upto 8
    logical                     :: bit_is_set ! result

    bit_is_set = .false.
    IF (btest(byte_with_flags, int(8-bit_nr,IntAuc))) bit_is_set = .true.

  end function ee_bit_test_IntAuc
    !  #]
  subroutine ee_bit_set_IntAus(bytes_with_flags,bit_nr)
    !  #[
    integer(IntAus), intent(inout) :: bytes_with_flags ! modified
    integer,         intent(in)    :: bit_nr ! allowed values are 1 upto 16

    bytes_with_flags = ibset(bytes_with_flags, int(16-bit_nr,IntAus))
    
  end subroutine ee_bit_set_IntAus
    !  #]
  subroutine ee_bit_clear_IntAus(bytes_with_flags,bit_nr)
    !  #[
    integer(IntAus), intent(inout) :: bytes_with_flags ! modified
    integer,         intent(in)    :: bit_nr ! allowed values are 1 upto 16

    bytes_with_flags = ibclr(bytes_with_flags, int(16-bit_nr,IntAus))

  end subroutine ee_bit_clear_IntAus
    !  #]
  function ee_bit_test_IntAus(bytes_with_flags,bit_nr) result(bit_is_set)
    !  #[
    integer(IntAus), intent(in) :: bytes_with_flags
    integer,         intent(in) :: bit_nr ! allowed values are 1 upto 16
    logical                     :: bit_is_set ! result

    bit_is_set = .false.
    IF (btest(bytes_with_flags, int(16-bit_nr,IntAus))) bit_is_set = .true.

  end function ee_bit_test_IntAus
    !  #]
  !---------------------------------------
  subroutine do_range_check(int_value, var_name, int_type, error_flag)
    !  #[ check if the given number fits in the integer type
    integer, intent(in) :: int_value
    character(len=*), intent(in) :: var_name
    character(len=*), intent(in) :: int_type
    integer, intent(out) :: error_flag

    ! local variables
    logical :: problem_found
    character(len=maxlen_IntAd) :: txt_int_value
    
    error_flag = no_error

    problem_found = .false.
    select case(int_type)
    case('IntAuc')
       if (int_value .lt. minval_IntAuc) problem_found = .true.
       if (int_value .gt. maxval_IntAuc) problem_found = .true.
    case('IntAc')
       if (int_value .lt. minval_IntAc) problem_found = .true.
       if (int_value .gt. maxval_IntAc) problem_found = .true.
    case('IntAus')
       if (int_value .lt. minval_IntAus) problem_found = .true.
       if (int_value .gt. maxval_IntAus) problem_found = .true.
    case('IntAs')
       if (int_value .lt. minval_IntAs) problem_found = .true.
       if (int_value .gt. maxval_IntAs) problem_found = .true.
    case('IntAul')
       if (int_value .lt. minval_IntAul) problem_found = .true.
       ! this check is a bit silly, since default integers cannot hold this
       ! max value, but then it doesn't hurt and you never know if defaults
       ! will change in the future
       if (int_value .gt. maxval_IntAul) problem_found = .true.
    case('IntAl')
       ! these 2 checks are a bit silly, since default integers are identical
       ! to our IntAl type at the moment,
       ! but then it doesn't hurt and you never know if defaults
       ! will change in the future
       if (int_value .lt. minval_IntAl) problem_found = .true.
       if (int_value .gt. maxval_IntAl) problem_found = .true.
    case('IntAd')
       ! these 2 checks are a bit silly, since default integers cannot hold
       ! these min and max values,
       ! but then it doesn't hurt and you never know if defaults
       ! will change in the future
       if (int_value .lt. minval_IntAd) problem_found = .true.
       if (int_value .gt. maxval_IntAd) problem_found = .true.
    case default
       call logmsg(log_error, 'ERROR in do_range_check: '//&
            'range checking is only implemented for these integer types: '//&
            'IntAuc, IntAc, IntAus, IntAs, IntAul, IntAl, IntAd. '//&
            ' Requested integer kind is ['//trim(int_type)//'].'//&
            ' Maybe you forgot the capital I or A?')
       error_flag = error_programming
       return
    end select

    if (problem_found) then
       write(txt_int_value, *, err=999) int_value
       call logmsg(log_error, 'ERROR in do_range_check: '//&
            'cannot store the given integer '//trim(adjustl(txt_int_value))//&
            ' in the given integer field of type '//trim(int_type)//&
            ' for variable: '//trim(var_name))
       error_flag = error_out_of_valid_range
       return
    end if

    return

999 call logmsg(log_error, 'ERROR in do_range_check: '//&
         'could not convert integer int_value to a text variable.')
    error_flag = error_programming
    return
    
  end subroutine do_range_check
    !  #]
  !---------------------------------------
  subroutine GetBoolXML(str_value,value_bool,error_flag, &
                        workaround_allow_capitals)
    !  #[
    character(len=maxlen_BoolXML), intent(in)  :: str_value
    logical,                       intent(out) :: value_bool
    integer,                       intent(out) :: error_flag
    ! a workaround needed for the AUX_MRC file
    logical, optional, intent(in) :: workaround_allow_capitals

    ! local variable
    logical :: good_format
    
    error_flag = no_error
    good_format = .false.
    
    select case(str_value)
    case("False") 
       value_bool = .false.
       good_format = .true.
    case("True")
       value_bool = .true.
       good_format = .true.
    case("FALSE")
       if (present(workaround_allow_capitals)) then
          if (workaround_allow_capitals) then
             value_bool = .false.
             good_format = .true.
          end if
       end if
    case("TRUE")
       if (present(workaround_allow_capitals)) then
          if (workaround_allow_capitals) then
             value_bool = .true.
             good_format = .true.
          end if
       end if
    end select

    if (.not. good_format) then
       call logmsg(log_error,"ERROR in GetBoolXML: "//&
            "Conversion from string to type Boolean failed "//&
            "for string: ["//trim(str_value)//&
            "]; allowed values are: [False|True]",&
             SignalFatalError = .true.,FatalError=error_reading_file)
       value_bool = .false.
       return
    end if

  end subroutine GetBoolXML
    !  #]
  subroutine GetBoolKVT(str_value,value_bool,error_flag)
    !  #[
    character(len=maxlen_BoolKVT), intent(in)  :: str_value
    logical,                       intent(out) :: value_bool
    integer,                       intent(out) :: error_flag

    error_flag = no_error

    select case(str_value)
    case("0")
       value_bool = .false.
    case("1") 
       value_bool = .true.
    case default
       call logmsg(log_error,"ERROR in GetBoolKVT: "//&
            "Conversion from string to type Boolean failed"//&
            "for string: ["//trim(str_value)//"]; allowed values are: [0|1]",&
             SignalFatalError = .true.,FatalError=error_reading_file)
       value_bool = .false.
       return
    end select

  end subroutine GetBoolKVT
    !  #]
  subroutine GetIntAuc(str_value,value_IntAuc,error_flag)
    !  #[

    character(len=maxlen_IntAuc), intent(in)  :: str_value
    integer(IntAuc),              intent(out) :: value_IntAuc
    integer,                      intent(out) :: error_flag

    ! local variable
    integer :: ios
    character(len=256) :: error_text

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAuc
    IF (ios .ne. 0) THEN
       call logmsg(log_error,"ERROR in GetIntAuc: "//&
            "Conversion from string to type IntAuc failed"//&
            "for string: ["//trim(str_value)//"]",&
             SignalFatalError = .true.,FatalError=error_reading_file)
       value_IntAuc = missing_indicator_IntAuc
       return
    END IF

    ! check: see if value falls within allowed range
    IF ( (value_IntAuc .lt. minval_IntAuc) .or. &
         (value_IntAuc .gt. maxval_IntAuc)) THEN
! This is an experiment for transforming the error prints that we
! have in this file into proper calls to the logmsg() function.
! Note that the FatalError needs to be checked later in the program
! since this GetIntAuc function will always return with a value,
! although it maybe missing in case of trouble.
! JK. 15-feb-2007
       write(error_text,"(a,i4,a,i4,a,i4)") &
            "value out of range in: GetIntAuc(), value_IntAuc = ",&
            value_IntAuc,&
            "allowed range: ",minval_IntAuc," ... ",maxval_IntAuc
       call logmsg(log_error,"ERROR in GetIntAuc: "//trim(error_text),&
            SignalFatalError = .true.,FatalError=error_reading_file)
       value_IntAuc = missing_indicator_IntAuc
       return
    END IF

    return

  end subroutine GetIntAuc
    !  #]
  subroutine GetIntAc(str_value,value_IntAc,error_flag)
    !  #[
    character(len=maxlen_IntAc), intent(in)  :: str_value
    integer(IntAc),              intent(out) :: value_IntAc
    integer,                     intent(out) :: error_flag

    ! local variable
    integer :: ios
    character(len=256) :: error_text

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAc
    IF (ios .ne. 0) THEN
       call logmsg(log_error,"ERROR in GetIntAc: "//&
            "Conversion from string to type IntAc failed"//&
            "for string: ["//trim(str_value)//"]",&
             SignalFatalError = .true.,FatalError=error_reading_file)
       value_IntAc = missing_indicator_IntAc
       return
    END IF

    ! check: see if value falls within allowed range
    IF ( (value_IntAc .lt. minval_IntAc) .or. &
         (value_IntAc .gt. maxval_IntAc)) THEN
! This is an experiment for transforming the error prints that we
! have in this file into proper calls to the logmsg() function.
! Note that the FatalError needs to be checked later in the program
! since this GetIntAc function will always return with a value,
! although it maybe missing in case of trouble.
! JK. 15-feb-2007
       write(error_text,"(a,i4,a,i4,a,i4)") &
            "value out of range in: GetIntAc(), value_IntAc = ",value_IntAc,&
            "allowed range: ",minval_IntAc," ... ",maxval_IntAc
       call logmsg(log_error,"ERROR in GetIntAc: "//trim(error_text),&
            SignalFatalError = .true.,FatalError=error_reading_file)
       value_IntAc = missing_indicator_IntAc
       return
    END IF

    return

  end subroutine GetIntAc
    !  #]
  subroutine GetIntAus(str_value,value_IntAus,error_flag)
    !  #[
    character(len=maxlen_IntAus), intent(in)  :: str_value
    integer(IntAus),              intent(out) :: value_IntAus
    integer,                      intent(out) :: error_flag

    ! local variable
    integer :: ios

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAus
    IF (ios .ne. 0) THEN
       print *,"ERROR in GetIntAus:"
       print *,"Conversion from string to type IntAus failed"
       print *,"for string: [",str_value,"]"
       print *,"error: istat = ",ios
       error_flag = error_reading_file
       return
    END IF

    ! check: see if value falls within allowed range
    IF ( (value_IntAus .lt. minval_IntAus) .or. &
         (value_IntAus .gt. maxval_IntAus)) THEN
       print *,"value out of range in: GetIntAus(), value_IntAus = ",&
            value_IntAus
       print *,"allowed range: ",minval_IntAus," ... ",maxval_IntAus
       error_flag = error_reading_file
       return
    END IF

    return

  end subroutine GetIntAus
    !  #]
  subroutine GetIntAs(str_value,value_IntAs,error_flag)
    !  #[
    character(len=maxlen_IntAs), intent(in)  :: str_value
    integer(IntAs),              intent(out) :: value_IntAs
    integer,                     intent(out) :: error_flag

    ! local variable
    integer :: ios

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAs
    IF (ios .ne. 0) goto 999

    ! check: see if value falls within allowed range
    IF ( (value_IntAs .lt. minval_IntAs) .or. &
         (value_IntAs .gt. maxval_IntAs)) THEN
       print *,"value out of range in: GetIntAs(), value_IntAs = ",value_IntAs
       print *,"allowed range: ",minval_IntAs," ... ",maxval_IntAs
       error_flag = error_reading_file
       return
    END IF

    return

999 print *,"ERROR in GetIntAs:"
    print *,"Conversion from string to type IntAs failed"
    print *,"for string: [",str_value,"]"
    error_flag = error_reading_file
    return
    
  end subroutine GetIntAs
    !  #]
  subroutine GetIntAul(str_value,value_IntAul,error_flag)
    !  #[
    character(len=maxlen_IntAul), intent(in)  :: str_value
    integer(IntAul),              intent(out) :: value_IntAul
    integer,                      intent(out) :: error_flag

    ! local variable
    integer :: ios

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAul
    IF (ios .ne. 0) THEN
       print *,"ERROR in GetIntAul:"
       print *,"Conversion from string to type IntAul failed"
       print *,"for string: [",str_value,"]"
       print *,"error: istat = ",ios
       error_flag = error_reading_file
       return
    END IF

    ! check: see if value falls within allowed range
    IF ( (value_IntAul .lt. minval_IntAul) .or. &
         (value_IntAul .gt. maxval_IntAul)) THEN
       print *,"value out of range in: GetIntAul(), value_IntAul = ",&
            value_IntAul
       print *,"allowed range: ",minval_IntAul," ... ",maxval_IntAul
       error_flag = error_reading_file
       return
    END IF

    return

  end subroutine GetIntAul
    !  #]
  subroutine GetIntAl(str_value,value_IntAl,error_flag)
    !  #[
    character(len=maxlen_IntAl), intent(in)  :: str_value
    integer(IntAl),              intent(out) :: value_IntAl
    integer,                     intent(out) :: error_flag

    ! local variable
    integer :: ios

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAl
    IF (ios .ne. 0) goto 999

    ! check: see if value falls within allowed range
    IF ( (value_IntAl .lt. minval_IntAl) .or. &
         (value_IntAl .gt. maxval_IntAl)) THEN
       print *,"value out of range in: GetIntAl(), value_IntAl = ",value_IntAl
       print *,"allowed range: ",minval_IntAl," ... ",maxval_IntAl
       error_flag = error_reading_file
       return
    END IF

    return

999 print *,"ERROR in GetIntAl:"
    print *,"Conversion from string to type IntAl failed"
    print *,"for string: [",str_value,"]"
    error_flag = error_reading_file
    return
    
  end subroutine GetIntAl
    !  #]
  subroutine GetIntAd(str_value,value_IntAl,error_flag)
    !  #[
    character(len=maxlen_IntAd), intent(in)  :: str_value
    integer(IntAd),              intent(out) :: value_IntAl
    integer,                     intent(out) :: error_flag

    ! local variable
    integer :: ios

    error_flag = no_error

    read(str_value,*,iostat=ios) value_IntAl
    IF (ios .ne. 0) goto 999

    ! check: see if value falls within allowed range
    IF ( (value_IntAl .lt. minval_IntAd) .or. &
         (value_IntAl .gt. maxval_IntAd)) THEN
       print *,"value out of range in: GetIntAd(), value_IntAl = ",value_IntAl
       print *,"allowed range: ",minval_IntAd," ... ",maxval_IntAd
       error_flag = error_reading_file
       return
    END IF

    return

999 print *,"ERROR in GetIntAd:"
    print *,"Conversion from string to type IntAd failed"
    print *,"for string: [",str_value,"]"
    error_flag = error_reading_file
    return
    
  end subroutine GetIntAd
    !  #]
  ! REMARK 1: the following routines can be used to construct strings
  !           from numerical values. These can be used directly for
  !           the KVT formatted files. However, for XML the positive
  !           numbers the prepended '+' character needs to be removed.
  !           (correction: this probably is not true.
  !            The xml format is probably flexible enough to allow a '+'
  !            sign here. But to keep the output consistent between L1B and
  !            L2B projects, leave this code in.).
  !           The subroutine Remove_Plus_Sign() can be used for this.
  !           (stripping '+' signs is much easier than adding one later, 
  !            therefore the KVT formatted strings are stored, and not 
  !            the xml ones)
  ! REMARK 2: because there is no convention for handling missing numbers
  !           for the EE_CFI datatypes, we will use the minimum value allowed
  !           for the given datatype to indicate missing.
  ! REMARK 3: the *or_missing routines are intended for use in print
  !           and AsciiWrite routines. They might return the "[missing]" string
  !           which is not a valid result for KVT/XML use!
  subroutine SetBoolXML(value_bool,str_value)
    !  #[
    logical,                       intent(in)  :: value_bool
    character(len=maxlen_BoolXML), intent(out) :: str_value

    str_value="False"
    IF (value_bool) str_value="True"

  end subroutine SetBoolXML
    !  #]
  subroutine SetBoolKVT(value_bool,str_value)
    !  #[
    logical,                       intent(in)  :: value_bool
    character(len=maxlen_BoolKVT), intent(out) :: str_value

    str_value="0"
    IF (value_bool) str_value="1"

  end subroutine SetBoolKVT
    !  #]
  subroutine SetIntAuc(value_IntAuc,str_value,error_flag)
    !  #[
    integer(IntAuc),              intent(in)  :: value_IntAuc
    character(len=maxlen_IntAuc), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAuc .lt. minval_IntAuc) .or. &
         (value_IntAuc .gt. maxval_IntAuc)) THEN
       print *,"value out of range in: SetIntAuc(), value_IntAuc = ",&
            value_IntAuc
       print *,"allowed range: ",minval_IntAuc," ... ",maxval_IntAuc
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_IntAuc, err=999) abs(value_IntAuc)

    call Add_Sign_to_KVT_String(str_value,value_IntAuc.ge.0,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetIntAuc:"
    print *,"Conversion from type IntAuc to string failed for value: ",&
         value_IntAuc
    error_flag = error_writing_file
    return

  end subroutine SetIntAuc
    !  #]
  subroutine SetIntAc(value_IntAc,str_value,error_flag)
    !  #[
    integer(IntAc),              intent(in)  :: value_IntAc
    character(len=maxlen_IntAc), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAc .lt. minval_IntAc) .or. &
         (value_IntAc .gt. maxval_IntAc)) THEN
       print *,"value out of range in: SetIntAc(), value_IntAc = ",value_IntAc
       print *,"allowed range: ",minval_IntAc," ... ",maxval_IntAc
       error_flag = error_writing_file
       return
    END IF

    ! WARNING: this code breaks down if value=-128 because 
    !          a 1 byte integer cannot hold the value +128 !!!!!!
    ! Therefore many compilers let the abs() functions return
    ! with -128 if you do this .....
    ! We need to discuss the ranges and missing numbers 
    ! and agree on them with ESA.
    !write(str_value, format_IntAc, err=999) abs(value_IntAc)

    IF (value_IntAc .eq. -128) THEN
       str_value = "-128"
    ELSE
       write(str_value, format_IntAc, err=999) abs(value_IntAc)
       call Add_Sign_to_KVT_String(str_value,value_IntAc.ge.0,error_flag)
       IF (error_flag .ne. no_error) return
    END IF
    return

999 print *,"ERROR in SetIntAc:"
    print *,"Conversion from type IntAc to string failed for value: ",&
         value_IntAc
    error_flag = error_writing_file
    return

  end subroutine SetIntAc
    !  #]
  subroutine SetIntAus(value_IntAus,str_value,error_flag)
    !  #[

    integer(IntAus),              intent(in)  :: value_IntAus
    character(len=maxlen_IntAus), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAus .lt. minval_IntAus) .or. &
         (value_IntAus .gt. maxval_IntAus)) THEN
       print *,"value out of range in: SetIntAus(), value_IntAus = ",&
            value_IntAus
       print *,"allowed range: ",minval_IntAus," ... ",maxval_IntAus
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_IntAus, err=999) abs(value_IntAus)

    call Add_Sign_to_KVT_String(str_value,value_IntAus.ge.0,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetIntAus:"
    print *,"Conversion from type IntAus to string failed for value: ",&
         value_IntAus
    error_flag = error_writing_file
    return

  end subroutine SetIntAus
    !  #]
  subroutine SetIntAs(value_IntAs,str_value,error_flag)
    !  #[
    integer(IntAs),              intent(in)  :: value_IntAs
    character(len=maxlen_IntAs), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAs .lt. minval_IntAs) .or. &
         (value_IntAs .gt. maxval_IntAs)) THEN
       print *,"value out of range in: SetIntAs(), value_IntAs = ",value_IntAs
       print *,"allowed range: ",minval_IntAs," ... ",maxval_IntAs
       error_flag = error_writing_file
       return
    END IF

    ! WARNING: this code breaks down if value=-32768 because 
    !          a 2 byte integer cannot hold the value +32768 !!!!!!
    ! Therefore many compilers let the abs() functions return
    ! with -32768 if you do this .....
    ! We need to discuss the ranges and missing numbers 
    ! and agree on them with ESA.
    !write(str_value, format_IntAs, err=999) abs(value_IntAs)

    IF (value_IntAs .eq. -32768) THEN
       str_value = "-32768"
    ELSE
       write(str_value, format_IntAs, err=999) abs(value_IntAs)
       call Add_Sign_to_KVT_String(str_value,value_IntAs.ge.0,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    return

999 print *,"ERROR in SetIntAs:"
    print *,"Conversion from type IntAs to string failed for value_IntAs: ",&
         value_IntAs
    error_flag = error_writing_file
    return

  end subroutine SetIntAs
    !  #]
  subroutine SetIntAul(value_IntAul,str_value,error_flag)
    !  #[
    integer(IntAul),              intent(in)  :: value_IntAul
    character(len=maxlen_IntAul), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAul .lt. minval_IntAul) .or. &
         (value_IntAul .gt. maxval_IntAul)) THEN
       print *,"value out of range in: SetIntAul(), value_IntAul = ",&
            value_IntAul
       print *,"allowed range: ",minval_IntAul," ... ",maxval_IntAul
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_IntAul, err=999) abs(value_IntAul)

    call Add_Sign_to_KVT_String(str_value,value_IntAul.ge.0,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetIntAul:"
    print *,"Conversion from type IntAul to string failed for value_IntAul: ",&
         value_IntAul
    error_flag = error_writing_file
    return

  end subroutine SetIntAul
    !  #]
  subroutine SetIntAl(value_IntAl,str_value,error_flag)
    !  #[
    integer(IntAl),              intent(in)  :: value_IntAl
    character(len=maxlen_IntAl), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAl .lt. minval_IntAl) .or. &
         (value_IntAl .gt. maxval_IntAl)) THEN
       print *,"value out of range in: SetIntAl(), value_IntAl = ",value_IntAl
       print *,"allowed range: ",minval_IntAl," ... ",maxval_IntAl
       error_flag = error_writing_file
       return
    END IF

    ! WARNING: this code breaks down if value=-2147483648 because 
    !          a 4 byte integer cannot hold the value +2147483648 !!!!!!
    ! Therefore many compilers let the abs() functions return
    ! with -2147483648 if you do this .....
    ! We need to discuss the ranges and missing numbers 
    ! and agree on them with ESA.
    !write(str_value, format_IntAl, err=999) abs(value_IntAl)

    ! warning the constant -2147483648 is forbidden in gfortran
    ! so use minval_IntAl instead (which contains the same number)
    !IF (value_IntAl .eq. -2147483648) THEN
    IF (value_IntAl .eq. minval_IntAl) THEN
       str_value = "-2147483648"
    ELSE
       write(str_value, format_IntAl, err=999) abs(value_IntAl)
       call Add_Sign_to_KVT_String(str_value,value_IntAl.ge.0,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    return

999 print *,"ERROR in SetIntAl:"
    print *,"Conversion from type IntAl to string failed for value_IntAl: ",&
         value_IntAl
    error_flag = error_writing_file
    return

  end subroutine SetIntAl
    !  #]
  subroutine SetIntAd(value_IntAd,str_value,error_flag)
    !  #[
    integer(IntAd),              intent(in)  :: value_IntAd
    character(len=maxlen_IntAd), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAd .lt. minval_IntAd) .or. &
         (value_IntAd .gt. maxval_IntAd)) THEN
       print *,"value out of range in: SetIntAd(), value_IntAd = ",value_IntAd
       print *,"allowed range: ",minval_IntAd," ... ",maxval_IntAd
       error_flag = error_writing_file
       return
    END IF

    IF ( value_IntAd .eq. minval_IntAd) THEN
       ! gfortran (and maybe other compilers?) stop with a runtime
       ! error when you try to get the abs() value of minval_IntAd
       ! which is out of the valid range of 8byte integer numbers.
       ! Therefore this exception is added:
       write(str_value, format_IntAd, err=999) value_IntAd
    ELSE
       write(str_value, format_IntAd, err=999) abs(value_IntAd)
    END IF

    ! WARNING: abs(value) is out-of-range if value=minval_IntAd
    !          and some (all?) compilers do not return with a positive
    !          value at all if you call abs() on this value!
    !          In stead they just return with minval_IntAd .....
    ! Therefore this exception is needed:
    if (str_value(2:2) .eq. '-') str_value(2:2)=' '
    ! Note here that we have to check the 2nd char, because the KVT
    ! charsize of IntAd in our project is 21. 20 would be sufficient,
    ! but since the L1Bp uses 21, and we prefer to have commonm KVT handling
    ! code for all files, we will follow the value of 21.

    ! Note also that (some versions of?) gfortran seems to write
    ! a double '-' sign before minval_IntAd, but only for that value !!!
    ! So str_value(1:1) needs to be checked as well.....
    if (str_value(1:1) .eq. '-') str_value(1:1)=' '

    call Add_Sign_to_KVT_String(str_value,value_IntAd.ge.0,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetIntAd:"
    print *,"Conversion from type IntAd to string failed for value_IntAd: ",&
         value_IntAd
    error_flag = error_writing_file
    return

  end subroutine SetIntAd
    !  #]
  subroutine SetIntAuc_or_missing(value_IntAuc,str_value,error_flag)
    !  #[
    integer(IntAuc),              intent(in)  :: value_IntAuc
    character(len=maxlen_IntAuc), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    error_flag = no_error

    str_value(:)=' '
    IF (value_IntAuc .eq. missing_indicator_IntAuc) THEN
       str_value = "[mi]"
    ELSE
       call SetIntAuc(value_IntAuc,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAuc_or_missing
    !  #]
  subroutine SetIntAc_or_missing(value_IntAc,str_value,error_flag)
    !  #[
    integer(IntAc),              intent(in)  :: value_IntAc
    character(len=maxlen_IntAc), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    str_value(:)=' '
    IF (value_IntAc .eq. missing_indicator_IntAc) THEN
       str_value = "[mi]"
    ELSE
       call SetIntAc(value_IntAc,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAc_or_missing
    !  #]
  subroutine SetIntAus_or_missing(value_IntAus,str_value,error_flag)
    !  #[
    integer(IntAus),              intent(in)  :: value_IntAus
    character(len=maxlen_IntAus), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    error_flag = no_error

    ! warning: using a generic missing_integer() routine is not possible
    ! here, since for the fortran compier IntAus and IntAl are identical
    ! since they are both mapped onto the i4_ 4 byte integer type.
    IF (value_IntAus .eq. missing_indicator_IntAus) THEN
       str_value = "[miss]"
    ELSE
       call SetIntAus(value_IntAus,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAus_or_missing
    !  #]
  subroutine SetIntAs_or_missing(value_IntAs,str_value,error_flag)
    !  #[
    integer(IntAs),              intent(in)  :: value_IntAs
    character(len=maxlen_IntAs), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! warning: using a generic missing_integer() routine is not possible
    ! here, since for the fortran compier IntAs and IntAuc are identical
    ! since they are both mapped onto the i2_ 2 byte integer type.
    IF (value_IntAs .eq. missing_indicator_IntAs) THEN
       str_value = "[miss]"
    ELSE
       call SetIntAs(value_IntAs,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAs_or_missing
    !  #]
  subroutine SetIntAul_or_missing(value_IntAul,str_value,error_flag)
    !  #[
    integer(IntAul),              intent(in)  :: value_IntAul
    character(len=maxlen_IntAul), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    error_flag = no_error

    ! warning: using a generic missing_integer() routine is not possible
    ! here, since for the fortran compier IntAul and IntAd are identical
    ! since they are both mapped onto the i8_ 8 byte integer type.
    IF (value_IntAul .eq. missing_indicator_IntAul) THEN
       str_value = "[missing]"
    ELSE
       call SetIntAul(value_IntAul,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAul_or_missing
    !  #]
  subroutine SetIntAl_or_missing(value_IntAl,str_value,error_flag)
    !  #[
    integer(IntAl),              intent(in)  :: value_IntAl
    character(len=maxlen_IntAl), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! warning: using a generic missing_integer() routine is not possible
    ! here, since for the fortran compier IntAus and IntAl are identical
    ! since they are both mapped onto the i4_ 4 byte integer type.
    IF (value_IntAl .eq. missing_indicator_IntAl) THEN
       str_value = "[missing]"
    ELSE
       call SetIntAl(value_IntAl,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAl_or_missing
    !  #]
  subroutine SetIntAd_or_missing(value_IntAd,str_value,error_flag)
    !  #[
    integer(IntAd),              intent(in)  :: value_IntAd
    character(len=maxlen_IntAd), intent(out) :: str_value
    integer,                     intent(out) :: error_flag

    error_flag = no_error

    ! warning: using a generic missing_integer() routine is not possible
    ! here, since for the fortran compier IntAus and IntAl are identical
    ! since they are both mapped onto the i4_ 4 byte integer type.
    IF (value_IntAd .eq. missing_indicator_IntAd) THEN
       str_value = "[missing]"
    ELSE
       call SetIntAd(value_IntAd,str_value,error_flag)
       if (error_flag .ne. no_error) return
    END IF

  end subroutine SetIntAd_or_missing
    !  #]

  subroutine SetIntAucFlags(value_IntAuc,str_value,error_flag)
    !  #[
    integer(IntAuc),                   intent(in)  :: value_IntAuc
    character(len=maxlen_IntAucFlags), intent(out) :: str_value
    integer,                           intent(out) :: error_flag

    ! local variable
    integer :: bit

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAuc .lt. minval_IntAuc) .or. &
         (value_IntAuc .gt. maxval_IntAuc)) THEN
       print *,"value out of range in: SetIntAucFlags(), value_IntAuc = ",&
            value_IntAuc
       print *,"allowed range: ",minval_IntAuc," ... ",maxval_IntAuc
       error_flag = error_writing_file
       return
    END IF

    str_value(:) = ' '
    DO bit=1,8
       ! NOTE: it is custom to print the LSB on the right side
       ! therefore the counting inside the string is reversed by using 9-bit
       IF (btest(value_IntAuc,int(bit-1,IntAuc))) THEN
          str_value(9-bit:9-bit) = 'T'
       ELSE
          str_value(9-bit:9-bit) = 'F'
       END IF
    END DO

    return

  end subroutine SetIntAucFlags
    !  #]
  subroutine SetIntAusFlags(value_IntAus,str_value,error_flag)
    !  #[
    integer(IntAus),                   intent(in)  :: value_IntAus
    character(len=maxlen_IntAusFlags), intent(out) :: str_value
    integer,                           intent(out) :: error_flag

    ! local variable
    integer :: bit

    error_flag = no_error

    ! check: see if value falls within allowed range
    IF ( (value_IntAus .lt. minval_IntAus) .or. &
         (value_IntAus .gt. maxval_IntAus)) THEN
       print *,"value out of range in: SetIntAusFlags(), value_IntAus = ",&
            value_IntAus
       print *,"allowed range: ",minval_IntAus," ... ",maxval_IntAus
       error_flag = error_writing_file
       return
    END IF

    str_value(:) = ' '
    DO bit=1,16
       ! NOTE: it is custom to print the LSB on the right side
       ! therefore the counting inside the string is reversed by using 17-bit
       IF (btest(value_IntAus,int(bit-1,IntAus))) THEN
          str_value(17-bit:17-bit) = 'T'
       ELSE
          str_value(17-bit:17-bit) = 'F'
       END IF
    END DO

    return

  end subroutine SetIntAusFlags
    !  #]
  !---------------------------------------
  subroutine Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    !  #[
    real(FAdoxy), intent(in)  :: value_FAdoxy
    integer,      intent(out) :: error_flag

    ! init
    error_flag = no_error

    ! check for invalid NaN content
    IF (is_NaN(value_FAdoxy)) THEN
       error_flag = error_numerics_NaN_detected
       return
    END IF

    ! check for invalid Inf content
    IF (is_PosInf(value_FAdoxy) .or. is_NegInf(value_FAdoxy)) THEN
       error_flag = error_numerics_Inf_detected
       return
    END IF

  end subroutine Do_NaN_Inf_Check
    !  #]
  subroutine write_FAdoxy_to_bin_file(fileunit, inp_value, error_flag)
    !  #[ write a FAdoxy to file
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    real(r8_),                          intent(in)  :: inp_value
    integer,                            intent(out) :: error_flag

    error_flag = no_error
    
    call Do_NaN_Inf_Check(inp_value, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR in write_FAdoxy_to_bin_file: "//&
            "writing NaN or Inf values is not supported. "//&
            "Their occurrence probably indicates a bug elsewhere "//&
            "in the L2BC software. "//&
            "Please report this problem to the L2B development team.")
       return
    end if
    
    call write_real8_to_bin_file(fileunit, inp_value, error_flag)
    
  end subroutine write_FAdoxy_to_bin_file
    !  #]
  subroutine read_FAdoxy_from_bin_file(fileunit, outp_value, error_flag)
    !  #[ read a FAdoxy from file
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    real(r8_),                          intent(out) :: outp_value
    integer,                            intent(out) :: error_flag

    error_flag = no_error

    call read_real8_from_bin_file(fileunit, outp_value, error_flag)
    if (error_flag .ne. no_error) return
    
    call Do_NaN_Inf_Check(outp_value, error_flag)
    if (error_flag .ne. no_error) then
       call logmsg(log_error, "ERROR in read_FAdoxy_from_bin_file: "//&
            "a NaN or Inf value has been detected while reading a FAdoxy "//&
            "field from an input file. NaN and Inf values are not "//&
            "supported by the L2BP software, and are not expected to be "//&
            "present in the input files to the L2BP. "//&
            "Their occurrence probably indicates a bug "//&
            "in the software that produced this input file. "//&
            "Please report this problem to the L2B development team, "//&
            "together with a copy of the problematic input file and a "//&
            "description how this input file was generated or obtained.")
       return
    end if
    
  end subroutine read_FAdoxy_from_bin_file
    !  #]
  !---------------------------------------
  subroutine SetFAdoxy(value_FAdoxy,x,y,str_value,error_flag)
    !  #[
    real(FAdoxy),     intent(in)  :: value_FAdoxy
    integer,          intent(in)  :: x ! ndigits before .
    integer,          intent(in)  :: y ! ndigits after  .
    character(len=*), intent(out) :: str_value
    integer,          intent(out) :: error_flag

    ! local variables
    real(FAdoxy) :: tmp_value, min_value, max_value, eps
    character(len=2) :: xy
    character(len=7) :: format_FAdoxy

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    eps = 10.**(-1*y)
    max_value = 10.**x - eps
    min_value = -1.*max_value 

    write(xy,"(i1,i1)") x,y
    write(format_FAdoxy,"('(f',i2.2,'.',i1,')')") x+y+2,y

    ! check to see if length for str_value is correct
    if (len(str_value) .ne. x+y+2) then
       print *,"Error in: SetFAdoxy():"
       print *,"length of str_value does not match setting for x,y !!!"
       print *,"expected length = x+y+2 = ",x+y+2," (xy=",xy,")"
       print *,"but: len(str_value) = ",len(str_value)
       print *,"please use the correct maxlen_FAdoxy parameter to"
       print *,"define a string of the correct length."
       error_flag = error_programming
       return
    end if

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = max_value

    !print *,"test inside SetFAdoxy:"
    !print *,"xy = ",xy," value_FAdoxy = ",tmp_value
    !print *,"allowed range: ",min_value," ... ",max_value
    !print *,"format_FAdoxy = [",format_FAdoxy,"]"
    !stop 1

    ! check: see if value falls within allowed range
    !        taking care of representation/rounding errors
    IF ( (tmp_value .lt. min_value-1.1*eps) .or. &
         (tmp_value .gt. max_value+1.1*eps)      ) THEN
       print *,"value out of range in: SetFAdoxy():"
       print *,"xy = ",xy," value = ",tmp_value
       print *,"allowed range: ",min_value," ... ",max_value
       print *,"allowed range+/-eps: ",&
            min_value-1.1*eps," ... ",max_value+1.1*eps
       error_flag = error_writing_file
       return
    END IF
    IF (tmp_value .lt. min_value) tmp_value = min_value
    IF (tmp_value .gt. max_value) tmp_value = max_value

    write(str_value, format_FAdoxy, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag,&
                                no_digits_before_point=(x.eq.0))

    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdoxy:"
    print *,"Conversion from type FAdoxy to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdoxy
    !  #]
  subroutine SetFAdo06(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo06), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo06

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo06) .or. &
         (tmp_value .gt. maxval_FAdo06)      ) THEN
       print *,"value out of range in: SetFAdo06(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo06," ... ",maxval_FAdo06
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo06, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag,&
                                no_digits_before_point=.true.)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo06:"
    print *,"Conversion from type FAdo06 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo06
    !  #]
  subroutine SetFAdo22(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo22), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo22

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo22) .or. &
         (tmp_value .gt. maxval_FAdo22)       ) THEN
       print *,"value out of range in: SetFAdo22(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo22," ... ",maxval_FAdo22
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo22, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo22:"
    print *,"Conversion from type FAdo22 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo22
    !  #]
  subroutine SetFAdo32(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo32), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo32

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo32) .or. &
         (tmp_value .gt. maxval_FAdo32)) THEN
       print *,"value out of range in: SetFAdo32(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo32," ... ",maxval_FAdo32
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo32, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo32:"
    print *,"Conversion from type FAdo32 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo32
    !  #]
  subroutine SetFAdo36(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo36), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo36

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo36) .or. &
         (tmp_value .gt. maxval_FAdo36)      ) THEN
       print *,"value out of range in: SetFAdo36(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo36," ... ",maxval_FAdo36
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo36, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo36:"
    print *,"Conversion from type FAdo36 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo36
    !  #]
  subroutine SetFAdo46(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo46), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo46

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo46) .or. &
         (tmp_value .gt. maxval_FAdo46)       ) THEN
       print *,"value out of range in: SetFAdo46(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo46," ... ",maxval_FAdo46
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo46, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo46:"
    print *,"Conversion from type FAdo46 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo46
    !  #]
  subroutine SetFAdo73(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo73), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo73

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo73) .or. &
         (tmp_value .gt. maxval_FAdo73)      ) THEN
       print *,"value out of range in: SetFAdo73(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo73," ... ",maxval_FAdo73
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo73, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo73:"
    print *,"Conversion from type FAdo73 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo73
    !  #]
  subroutine SetFAdo76(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),                 intent(in)  :: value_FAdoxy
    character(len=maxlen_FAdo76), intent(out) :: str_value
    integer,                      intent(out) :: error_flag

    ! local variable
    real(FAdoxy) :: tmp_value

    ! initialise
    error_flag = no_error
    str_value(:) = ' '

    ! check for invalid NaN or Inf content
    call Do_NaN_Inf_Check(value_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return

    ! workaround for missing numbers
    tmp_value = value_FAdoxy
    IF (missing_real(value_FAdoxy)) tmp_value = minval_FAdo76

    ! check: see if value falls within allowed range
    IF ( (tmp_value .lt. minval_FAdo76) .or. &
         (tmp_value .gt. maxval_FAdo76)      ) THEN
       print *,"value out of range in: SetFAdo76(), value = ",tmp_value
       print *,"allowed range: ",minval_FAdo76," ... ",maxval_FAdo76
       error_flag = error_writing_file
       return
    END IF

    write(str_value, format_FAdo76, err=999) abs(tmp_value)

    call Add_Sign_to_KVT_String(str_value,tmp_value.ge.0.,error_flag)
    IF (error_flag .ne. no_error) return

    return

999 print *,"ERROR in SetFAdo76:"
    print *,"Conversion from type FAdo76 to string failed for value_FAdoxy: ",&
         value_FAdoxy
    error_flag = error_writing_file
    return

  end subroutine SetFAdo76
    !  #]

  ! remark: we could also give x and y to the next routine and
  !         check for the correct location of the dot, but thats not yet
  !         implemented now
  subroutine GetFAdoxy(str_value,value_FAdoxy,error_flag)
    !  #[
    character(len=*), intent(in)   :: str_value
    real(FAdoxy),     intent(out)  :: value_FAdoxy
    integer,          intent(out)  :: error_flag    

    ! local variable
    integer :: ios

    read(str_value,*,iostat=ios) value_FAdoxy
    IF (ios .ne. 0) goto 999

    return

999 print *,"ERROR in GetFAdoxy:"
    print *,"Conversion from string to FAdoxy failed for string: ["//&
         trim(str_value)//"]"
    error_flag = error_reading_file
    return

  end subroutine GetFAdoxy
    !  #]
  ! remark: I know there is a real8_to_text routine in Numerics
  !         but I want to print the full accuracy of the reals, and
  !         real8_to_text does not use the default"*" format, so might
  !         loose some digits, so I defined the routine below for that
  ! besides, I think these routines handling the ee_cfi types like FAdoxy
  ! belong in this module. JK.
  subroutine SetFAdoFull_or_Missing(value_FAdoxy,str_value,error_flag)
    !  #[
    real(FAdoxy),     intent(in)  :: value_FAdoxy
    character(len=*), intent(out) :: str_value
    integer,          intent(out) :: error_flag

    ! local variable
    character(len=50) :: temp_string
    integer           :: needed_length

    error_flag = no_error

    ! give the string "[missing]" for missing numbers
    IF (missing_real(value_FAdoxy)) THEN
       str_value = "[missing]"
    ELSE IF (is_NaN(value_FAdoxy)) THEN
       str_value = "[not-a-number]"
    ELSE IF (is_PosInf(value_FAdoxy)) THEN
       str_value = "[+Infinite]"
    ELSE IF (is_NegInf(value_FAdoxy)) THEN
       str_value = "[-Infinite]"
    ELSE
       write(temp_string, *, err=999) value_FAdoxy
       needed_length = len_trim(adjustl(temp_string))
       IF (needed_length .gt. len(str_value) ) THEN
          print *,"ERROR in SetFAdoFull_or_Missing:"
          print *,"Conversion from type FAdoxy to string failed for "//&
               "value_FAdoxy: ",value_FAdoxy
          print *,"available string str_value has length ",len(str_value)
          print *,"needed_length = ",needed_length
          print *,"temp_string = [",trim(temp_string),"]"
          print *,"the provided string is too short for your purpose!"
          error_flag = error_writing_file
          return
       END IF
       str_value =  trim(adjustl(temp_string))
    END IF

    return

999 print *,"ERROR in SetFAdoFull_or_Missing:"
    print *,"Conversion from type FAdoxy to string failed for "//&
         "value_FAdoxy: ",value_FAdoxy
    print *,"(Are you sure this fits within the 50 characters of the"
    print *," available temporaty string ?)"
    error_flag = error_writing_file
    return
    
  end subroutine SetFAdoFull_or_Missing
  !  #]

  subroutine Add_Sign_to_KVT_String(str_value,flag_plus_or_minus,&
                                    error_flag,no_digits_before_point)
    !  #[
    ! J. de Kloe    Original code
    ! P. Poli       Modified to add sign at the beginning of the string
    !               and zeroes in between the sign and the beginning of
    !               the number (example: -003)
    ! J. de Kloe 01-03-2006 added no_digits_before_point switch
    !
    character(len=*),  intent(inout) :: str_value
    logical,           intent(in)    :: flag_plus_or_minus
    integer,           intent(out)   :: error_flag
    logical, optional, intent(in)    :: no_digits_before_point

    ! local variable
    logical :: use_no_digits_before_point
    logical :: valid_string

    ! Remark1:
    ! if flag_plus_or_minus == .T. : add a '+' sign, otherwise, add a '-' sign
    ! Remark2:
    ! for FAdoxy types with x=0 there should not be printed any digits before
    ! the decimal point. To achieve this some exceptions are needed below.

    error_flag = no_error

    use_no_digits_before_point = .false.
    IF (present(no_digits_before_point)) THEN
       use_no_digits_before_point = no_digits_before_point
    END IF

    valid_string = .true.
    IF (use_no_digits_before_point) THEN
       IF (str_value(1:1) .ne. '0') valid_string = .false.
    ELSE
       IF (str_value(1:1) .ne. ' ') valid_string = .false.
    END IF
    IF (.not. valid_string) THEN
       print *,"ERROR in Add_Sign_to_KVT_String():"
       print *,"it seems that the string in input does not"
       print *,"have room for the sign. The string is (between pipes)"
       print *,"|"//str_value//"|"
       print *,"Something must be wrong with the file writing code !!"
       error_flag = error_programming
       return
    ENDIF

    IF (flag_plus_or_minus) THEN
       str_value(1:1)='+'
    ELSE
       str_value(1:1)='-'
    ENDIF

    call Fillblanks(str_value)

  end subroutine Add_Sign_to_KVT_String
    !  #]
  function Remove_Plus_Sign(str_value_in) result(str_value_out)
    !  #[
    !  Modifications
    !    01-12-2005  P. Poli    Removing also zeros between sign and number
    character(len=*), intent(in)     :: str_value_in
    character(len=len(str_value_in)) :: str_value_out

    ! local variables
    integer :: pos, ls
    logical :: exit_loop

    ! copy input to output first
    str_value_out = str_value_in

!    ! see if the '+' sign is present, and if so remove it
!    pos = scan(trim(str_value_in),"+")
!    IF (pos .ne. 0) THEN
!       ! a "+" character seems present
!       str_value_out(pos:pos) = " "
!       str_value_out = adjustl(str_value_out)
!    END IF

    IF (len_trim(str_value_out) .ne. 0) THEN
    pos = 1
    exit_loop = .false.
    DO WHILE ( (str_value_out(pos:pos) .ne. "1" .or. &
              & str_value_out(pos:pos) .ne. "2" .or. &
              & str_value_out(pos:pos) .ne. "3" .or. &
              & str_value_out(pos:pos) .ne. "4" .or. &
              & str_value_out(pos:pos) .ne. "5" .or. &
              & str_value_out(pos:pos) .ne. "6" .or. &
              & str_value_out(pos:pos) .ne. "7" .or. &
              & str_value_out(pos:pos) .ne. "8" .or. &
              & str_value_out(pos:pos) .ne. "9") .and. &
              & .not. (exit_loop))
       ! is it a plus sign ?
       IF (str_value_out(pos:pos) .eq. "+") THEN
          ! -- it is a plus sign. Remove it.
          str_value_out(pos:pos) = " "
          str_value_out = adjustl(str_value_out)
       ELSE
          ! -- it is not a plus sign.
          ! is it a minus sign ?
          IF (str_value_out(pos:pos) .eq. "-") THEN
             ! -- it is a minus sign. Move forward.
             pos = pos + 1
          ELSE
             ! -- it is not a minus sign.
             ! is it a zero ?
             IF (str_value_out(pos:pos) .eq. "0") THEN
                ! -- it is a zero
                ls = len_trim(str_value_out)
                ! is there a character after ?
                IF (ls .gt. pos) THEN
                   ! -- there is a character after
                   ! is that character a dot ?
                   IF (str_value_out(pos+1:pos+1) .eq. ".") THEN
                      ! -- it is a dot. done.
                      exit_loop = .true.
                   ELSE
                      ! -- there is no dot after the zero. Remove the zero.
                      str_value_out(pos:pos) = " "
                      str_value_out(pos:ls-1) = &
                      & str_value_out(pos+1:ls)
                      str_value_out(ls:ls) = " "
                   ENDIF
                ELSE
                   ! -- there is no character after the zero. done.
                   exit_loop = .true.
                ENDIF
             ELSE
                ! it is neither a plus, nor a minus, nor a zero. done.
                exit_loop = .true.
             ENDIF
          ENDIF
       ENDIF
    ENDDO
    ENDIF

  end function Remove_Plus_Sign
    !  #]
  !---------------------------------------
  ! conversion from real(r_) to Int* types, taking missing into account
  !---------------------------------------
  function FAdoxy_to_IntAuc(rval,scale) result(ival)
    !  #[
    real(r8_),           intent(in) :: rval  ! input
    integer(IntAuc)                 :: ival  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF ( missing_real(rval) .or. &
         is_NaN(rval) .or. is_PosInf(rval) .or. is_NegInf(rval) ) THEN
       ival = missing_indicator_IntAuc
    ELSE
       !convert using floor
       if (present(scale)) then
          ival = int(floor(rval*scale),IntAuc)
       else
          ival = int(floor(rval),IntAuc)
       end if
    END IF

    ! check: see if value falls within allowed range
    IF ( (ival .lt. minval_IntAuc) .or. (ival .gt. maxval_IntAuc)) THEN
       print *,"value out of range in: Real8_to_IntAuc(), value = ",ival
       print *,"allowed range: ",minval_IntAuc," ... ",maxval_IntAuc
       print *,"returning with missing indicator ..."
       ival = missing_indicator_IntAuc

       ! if needed, we could convert this function to a subroutine
       ! with the extra error_flag as result...
       !error_flag = error_writing_file
       !return
    END IF

  END function FAdoxy_to_IntAuc
    !  #]
  function FAdoxy_to_IntAs(rval,scale) result(ival)
    !  #[
    real(r8_),           intent(in)   :: rval  ! input
    integer(IntAs)                    :: ival  ! result
    real(r8_), optional, intent(in)   :: scale ! optionalinput

    IF ( missing_real(rval) .or. &
         is_NaN(rval) .or. is_PosInf(rval) .or. is_NegInf(rval) ) THEN
       ival = missing_indicator_IntAs
    ELSE
       !convert using floor
       if (present(scale)) then
          ival = int(floor(rval*scale),IntAs)
       else
          ival = int(floor(rval),IntAs)
       end if
    END IF

    ! check: see if value falls within allowed range
    IF ( (ival .lt. minval_IntAs) .or. (ival .gt. maxval_IntAs)) THEN
       print *,"value out of range in: Real8_to_IntAs(), value = ",ival
       print *,"allowed range: ",minval_IntAs," ... ",maxval_IntAs
       print *,"returning with missing indicator ..."
       ival = missing_indicator_IntAs

       ! if needed, we could convert this function to a subroutine
       ! with the extra error_flag as result...
       !error_flag = error_writing_file
       !return
    END IF

  END function FAdoxy_to_IntAs
    !  #]
  function FAdoxy_to_IntAus(rval,scale) result(ival)
    !  #[
    real(r8_),           intent(in) :: rval  ! input
    integer(IntAus)                 :: ival  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF ( missing_real(rval) .or. &
         is_NaN(rval) .or. is_PosInf(rval) .or. is_NegInf(rval) ) THEN
       ival = missing_indicator_IntAus
    ELSE
       !convert using floor
       if (present(scale)) then
          ival = int(floor(rval*scale),IntAus)
       else
          ival = int(floor(rval),IntAus)
       end if
    END IF

    ! check: see if value falls within allowed range
    IF ( (ival .lt. minval_IntAus) .or. (ival .gt. maxval_IntAus)) THEN
       print *,"value out of range in: Real8_to_IntAus(), value = ",ival
       print *,"allowed range: ",minval_IntAus," ... ",maxval_IntAus
       print *,"returning with missing indicator ..."
       ival = missing_indicator_IntAus

       ! if needed, we could convert this function to a subroutine
       ! with the extra error_flag as result...
       !error_flag = error_writing_file
       !return
    END IF

  END function FAdoxy_to_IntAus
    !  #]
  function FAdoxy_to_IntAl(rval,scale) result(ival)
    !  #[
    real(r8_),           intent(in) :: rval  ! input
    integer(IntAl)                  :: ival  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF ( missing_real(rval) .or. &
         is_NaN(rval) .or. is_PosInf(rval) .or. is_NegInf(rval) ) THEN
       ival = missing_indicator_IntAl
    ELSE
       !convert using floor
       if (present(scale)) then
          ival = int(floor(rval*scale),IntAl)
       else
          ival = int(floor(rval),IntAl)
       END if
    END IF

    ! check: see if value falls within allowed range
    IF ( (ival .lt. minval_IntAl) .or. (ival .gt. maxval_IntAl)) THEN
       print *,"value out of range in: Real8_to_IntAl(), value = ",ival
       print *,"allowed range: ",minval_IntAl," ... ",maxval_IntAl
       print *,"returning with missing indicator ..."
       ival = missing_indicator_IntAl

       ! if needed, we could convert this function to a subroutine
       ! with the extra error_flag as result...
       !error_flag = error_writing_file
       !return
    END IF

  END function FAdoxy_to_IntAl
    !  #]
  function FAdoxy_to_IntAul(rval,scale) result(ival)
    !  #[
    real(r8_),           intent(in) :: rval  ! input
    integer(IntAul)                 :: ival  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF ( missing_real(rval) .or. &
         is_NaN(rval) .or. is_PosInf(rval) .or. is_NegInf(rval) ) THEN
       ival = missing_indicator_IntAul
    ELSE
       !convert using floor
       if (present(scale)) then
          ival = int(floor(rval*scale),IntAul)
       else
          ival = int(floor(rval),IntAul)
       end if
    END IF

    ! check: see if value falls within allowed range
    IF ( (ival .lt. minval_IntAul) .or. (ival .gt. maxval_IntAul)) THEN
       print *,"value out of range in: Real8_to_IntAul(), value = ",ival
       print *,"allowed range: ",minval_IntAul," ... ",maxval_IntAul
       print *,"returning with missing indicator ..."
       ival = missing_indicator_IntAul

       ! if needed, we could convert this function to a subroutine
       ! with the extra error_flag as result...
       !error_flag = error_writing_file
       !return
    END IF

  END function FAdoxy_to_IntAul
    !  #]
  !---------------------------------------
  ! conversion from Int* types to real(r_), taking missing into account
  !---------------------------------------
  function IntAuc_to_FAdoxy(ival,scale) result(rval)
    !  #[
    integer(IntAuc),     intent(in) :: ival  ! input
    real(r8_)                       :: rval  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF (ival .eq. missing_indicator_IntAuc) THEN
       rval = missing_indicator_FAdoxy
    ELSE
       ! convert
       if (present(scale)) then
          rval = real(ival,FAdoxy)*scale
       else
          rval = real(ival,FAdoxy)
       end if
    END IF

  END function IntAuc_to_FAdoxy
    !  #]
  function IntAs_to_FAdoxy(ival,scale) result(rval)
    !  #[
    integer(IntAs),      intent(in) :: ival  ! input
    real(r8_)                       :: rval  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF (ival .eq. missing_indicator_IntAs) THEN
       rval = missing_indicator_FAdoxy
    ELSE
       ! convert
       if (present(scale)) then
          rval = real(ival,FAdoxy)*scale
       else
          rval = real(ival,FAdoxy)
       end if
    END IF

  END function IntAs_to_FAdoxy
    !  #]
  function IntAus_to_FAdoxy(ival,scale) result(rval)
    !  #[
    integer(IntAus),     intent(in) :: ival  ! input
    real(r8_)                       :: rval  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF (ival .eq. missing_indicator_IntAus) THEN
       rval = missing_indicator_FAdoxy
    ELSE
       ! convert
       if (present(scale)) then
          rval = real(ival,FAdoxy)*scale
       else
          rval = real(ival,FAdoxy)
       end if
    END IF

  END function IntAus_to_FAdoxy
    !  #]
  function IntAl_to_FAdoxy(ival,scale) result(rval)
    !  #[
    integer(IntAl),      intent(in) :: ival  ! input
    real(r8_)                       :: rval  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF (ival .eq. missing_indicator_IntAl) THEN
       rval = missing_indicator_FAdoxy
    ELSE
       ! convert
       if (present(scale)) then
          rval = real(ival,FAdoxy)*scale
       else
          rval = real(ival,FAdoxy)
       end if
    END IF

  END function IntAl_to_FAdoxy
    !  #]
  function IntAul_to_FAdoxy(ival,scale) result(rval)
    !  #[
    integer(IntAul),     intent(in) :: ival  ! input
    real(r8_)                       :: rval  ! result
    real(r8_), optional, intent(in) :: scale ! optionalinput

    IF (ival .eq. missing_indicator_IntAul) THEN
       rval = missing_indicator_FAdoxy
    ELSE
       ! convert
       if (present(scale)) then
          rval = real(ival,FAdoxy)*scale
       else
          rval = real(ival,FAdoxy)
       end if
    END IF

  END function IntAul_to_FAdoxy
    !  #]
  !---------------------------------------
  ! routines to check for missing
  !---------------------------------------
  function missing_IntAc(value_IntAc) result(missing)
    !  #[
    integer(IntAc), intent(in)  :: value_IntAc ! input
    logical                     :: missing     ! result

    missing = .false.
    IF (value_IntAc .eq. missing_indicator_IntAc) &
         missing = .true.

  end function missing_IntAc
    !  #]
  function missing_IntAuc(value_IntAuc) result(missing)
    !  #[
    integer(IntAuc), intent(in)  :: value_IntAuc ! input
    logical                      :: missing      ! result

    missing = .false.
    IF (value_IntAuc .eq. missing_indicator_IntAuc) &
         missing = .true.

  end function missing_IntAuc
    !  #]
  function missing_IntAs(value_IntAs) result(missing)
    !  #[
    integer(IntAs), intent(in)  :: value_IntAs ! input
    logical                     :: missing     ! result

    missing = .false.
    IF (value_IntAs .eq. missing_indicator_IntAs) &
         missing = .true.

  end function missing_IntAs
    !  #]
  function missing_IntAus(value_IntAus) result(missing)
    !  #[
    integer(IntAus), intent(in)  :: value_IntAus ! input
    logical                      :: missing      ! result

    missing = .false.
    IF (value_IntAus .eq. missing_indicator_IntAus) &
         missing = .true.

  end function missing_IntAus
    !  #]
  function missing_IntAl(value_IntAl) result(missing)
    !  #[
    integer(IntAl), intent(in)  :: value_IntAl ! input
    logical                     :: missing     ! result

    missing = .false.
    IF (value_IntAl .eq. missing_indicator_IntAl) &
         missing = .true.

  end function missing_IntAl
    !  #]
  function missing_IntAul(value_IntAul) result(missing)
    !  #[
    integer(IntAul), intent(in)  :: value_IntAul ! input
    logical                      :: missing      ! result

    missing = .false.
    IF (value_IntAul .eq. missing_indicator_IntAul) &
         missing = .true.

  end function missing_IntAul
    !  #]
  function missing_IntAd(value_IntAd) result(missing)
    !  #[
    integer(IntAd), intent(in)  :: value_IntAd ! input
    logical                     :: missing     ! result

    missing = .false.
    IF (value_IntAd .eq. missing_indicator_IntAd) &
         missing = .true.

  end function missing_IntAd
    !  #]
  !---------------------------------------
  ! routines and functions related to the derived DateTime type
  !---------------------------------------
  ! WARNING: KVT_DateTime and the  DateTimeType
  !          have higher precision in the seconds
  !          (upto 1 micro-second) so conversion KVT->XML
  !          or DateTime->XML is irreversable !
  ! WARNING2: handling of missing dates is not yet implemented
  subroutine InitDateTime(DateTime)
    !  #[
    TYPE(DateTimeType), intent(out) :: DateTime

    !missing_indicator_DateTime = (minval_IntAl,0,0)

    !DateTime%daycount     = minval_IntAl ! use this as missing for the moment
    !DateTime%seconds      = 0
    !DateTime%microseconds = 0

    DateTime = missing_indicator_DateTime

  end subroutine InitDateTime
    !  #]
  subroutine SetDateTime(DateTime,y,mon,d,h,min,s)
    !  #[
    TYPE(DateTimeType), intent(out) :: DateTime
    integer,   intent(in) :: y,mon,d,h,min
    real(r8_), intent(in) :: s

    ! local variables
    type(date_type) :: date
    type(time_type) :: time

    date = set_date(y,mon,d)
    time = set_time(h,min,s)
    call InitDateTime(DateTime)
    call Set_Date_in_DateTime(DateTime,date)
    call Set_Time_in_DateTime(DateTime,time)
    
  end subroutine SetDateTime
    !  #]
  function DateTimeMissing(DateTime) result(is_missing)
    !  #[
    TYPE(DateTimeType), intent(in) :: DateTime   ! input
    logical                        :: is_missing ! result

    is_missing = .false.

    ! this seems not valid Fortran90
    !if (DateTime .eq. missing_indicator_DateTime) then

    ! to enable having the missing definition in a single place
    ! this has been replaced by comparing to the elements 
    ! of missing_indicator_DateTime
    !if ( (DateTime%daycount     .eq. minval_IntAl) .and. &
    !     (DateTime%seconds      .eq.            0) .and. &
    !     (DateTime%microseconds .eq.            0)       ) then

    if ( (DateTime%daycount     .eq. missing_indicator_DateTime%daycount) .and. &
         (DateTime%seconds      .eq. missing_indicator_DateTime%seconds)  .and. &
         (DateTime%microseconds .eq. missing_indicator_DateTime%microseconds)   ) then
       is_missing = .true.
    end if

  end function DateTimeMissing
    !  #]
  subroutine TestDateTime(DateTime,error_flag,AllowMissionStartStop)
    !  #[ test the validity of the provided date and time 
    TYPE(DateTimeType), intent(in)  :: DateTime
    integer,            intent(out) :: error_flag
    logical, optional,  intent(in)  :: AllowMissionStartStop

    ! local variables
    type(date_type) :: date
    type(time_type) :: time

    error_flag = no_error

    ! missing is an allowed value
    if (DateTimeMissing(DateTime)) return

    if (present(AllowMissionStartStop)) then
       if (AllowMissionStartStop) then
          ! if these codes are present, no more checking is needed
          if ( (DateTime%daycount     .eq. DateTime_StartOfMission%daycount) .and. &
               (DateTime%seconds      .eq. DateTime_StartOfMission%seconds)  .and. &
               (DateTime%microseconds .eq. DateTime_StartOfMission%microseconds)   ) then
             return
          end if
          if ( (DateTime%daycount     .eq. DateTime_EndOfMission%daycount) .and. &
               (DateTime%seconds      .eq. DateTime_EndOfMission%seconds)  .and. &
               (DateTime%microseconds .eq. DateTime_EndOfMission%microseconds)   ) then
             return
          end if
          ! note that a direct comparison seems not allowed in Fortran90 
          !if (DateTime .eq. DateTime_EndOfMission) return
       end if
    end if

    date = Get_Date_from_DateTime(DateTime)
    time = Get_Time_from_DateTime(DateTime)
    
    call test_date(date,error_flag)
    IF (error_flag .ne. no_error) return
    call test_time(time,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine TestDateTime
    !  #]
  subroutine PrintDateTime(DateTime)
    !  #[
    TYPE(DateTimeType), intent(in) :: DateTime

    if (DateTimeMissing(DateTime)) then
       print *,"DateTime = [missing]"
    else
       print *,"daycount:",    DateTime%daycount,&
               "seconds:",     DateTime%seconds,&
               "microseconds:",DateTime%microseconds
    end if

  end subroutine PrintDateTime
    !  #]
  subroutine IncrementDateTime(DateTime,timestep)
    !  #[
    TYPE(DateTimeType), intent(inout) :: DateTime
    real(r8_),          intent(in)    :: timestep

    ! local variables
    type(date_type) :: date
    type(time_type) :: time

    ! nothing usefull to do when the input is missing
    ! todo: maybe issue an error in this case
    if (DateTimeMissing(DateTime)) return

    date = Get_Date_from_DateTime(DateTime)
    time = Get_Time_from_DateTime(DateTime)
    
    call increment_datetime(date,time,timestep)

    call Set_Date_in_DateTime(DateTime,date)
    call Set_Time_in_DateTime(DateTime,time)

  end subroutine IncrementDateTime
    !  #]
  function get_averaged_datetime(datetime1,datetime2) result(avg_datetime)
    !  #[
    TYPE(DateTimeType), intent(in) :: datetime1
    TYPE(DateTimeType), intent(in) :: datetime2
    TYPE(DateTimeType)             :: avg_datetime ! result

    ! local variable
    real(r8_) :: timestep

    if ( DateTimeMissing(datetime1) .or. &
         DateTimeMissing(datetime2)      ) then
       ! set to missing and return
       call InitDateTime(avg_dateTime)
       return
    end if

    ! calc. howmany seconds should be added to datetime1 to get datetime2
    timestep = get_time_difference(datetime1,datetime2)

    ! add half the timestep to datetime1 to get the average
    avg_dateTime=dateTime1
    call IncrementDateTime(avg_dateTime,0.5_r8_*timestep)

  end function get_averaged_datetime
    !  #]
  function get_time_difference(datetime1,datetime2) result(time_step)
    !  #[
    TYPE(DateTimeType), intent(in) :: datetime1
    TYPE(DateTimeType), intent(in) :: datetime2
    real(r8_)                      :: time_step ! result

    if ( DateTimeMissing(datetime1) .or. &
         DateTimeMissing(datetime2)      ) then
       ! set to missing and return
       time_step = missing_indicator_real_r8
       return
    end if

    ! calc. how many seconds should be added to datetime1 to get datetime2
    time_step = &
         24._r8_*60*60*(datetime2%daycount     - datetime1%daycount) + &
                       (datetime2%seconds      - datetime1%seconds ) + &
             1.e-6_r8_*(datetime2%microseconds - datetime1%microseconds)

  end function get_time_difference
    !  #]
  function Compare_DateTimes(datetime1,datetime2,delta) result(equal)
    !  #[
    TYPE(DateTimeType),  intent(in) :: datetime1
    TYPE(DateTimeType),  intent(in) :: datetime2
    real(r8_), optional, intent(in) :: delta ! [s]
    logical                         :: equal ! result

    ! local variables
    real(FAdoxy) :: delta_value, time_difference

    ! use a default delta of 1 microsecond to account
    ! for rounding differeces
    delta_value = 1.e-6_r8_
    if (present(delta)) delta_value = delta

    time_difference = get_time_difference(datetime1,datetime2)
    if (missing_real(time_difference)) then
       equal=.false.
       return
    end if
    
    equal = .true.
    if (abs(time_difference) .gt. delta_value) equal=.false.
    
  end function Compare_DateTimes
    !  #]
  function DateTime_1_after_or_eq_2(datetime1,datetime2) &
                                    result(one_after_or_eq_two)
    !  #[
    TYPE(DateTimeType), intent(in) :: datetime1
    TYPE(DateTimeType), intent(in) :: datetime2
    logical                        :: one_after_or_eq_two ! result

    if ( DateTimeMissing(datetime1) .or. &
         DateTimeMissing(datetime2)      ) then
       ! always return false when one of the inputs is missing
       one_after_or_eq_two = .false.
       return
    end if

    ! check the days first
    if (datetime1%daycount .gt. datetime2%daycount) then
       one_after_or_eq_two = .true.
    else if (datetime1%daycount .lt. datetime2%daycount) then
       one_after_or_eq_two = .false.
    else
       ! if the daycounts are identical, check the seconds
       if (datetime1%seconds .gt. datetime2%seconds) then
          one_after_or_eq_two = .true.
       else if (datetime1%seconds .lt. datetime2%seconds) then
          one_after_or_eq_two = .false.
       else
          ! if the day and second counts are equal, check the microseconds
          if (datetime1%microseconds .gt. datetime2%microseconds) then
             one_after_or_eq_two = .true.
          else if (datetime1%microseconds .lt. datetime2%microseconds) then
             one_after_or_eq_two = .false.
          else
             ! datetime1 is identical to datetime2
             one_after_or_eq_two = .true.
          end if
       end if
    end if

  end function DateTime_1_after_or_eq_2
    !  #]
  subroutine CheckWithinTimeRange(DateTime, StartDateTime, StopDateTime, &
                                  IsWithinTimeRange, error_flag)
    !  #[
    TYPE(DateTimeType), intent(in)  :: DateTime          ! input
    TYPE(DateTimeType), intent(in)  :: StartDateTime     ! input
    TYPE(DateTimeType), intent(in)  :: StopDateTime      ! input
    logical,            intent(out) :: IsWithinTimeRange ! result/output
    integer,            intent(out) :: error_flag        ! output
    
    ! init
    error_flag        = no_error
    IsWithinTimeRange = .false.

    ! missing is always out of range
    if (DateTimeMissing(DateTime)) return

    ! if start or stop are missing issue an error
    if ( DateTimeMissing(StartDateTime) .or. & 
         DateTimeMissing(StopDateTime)       ) then
       error_flag = error_programming
       return
    end if

    IF ( DateTime_1_after_or_eq_2(DateTime,StartDateTime) .and. &
         DateTime_1_after_or_eq_2(StopDateTime,DateTime)        ) THEN
       IsWithinTimeRange = .true.
    END IF

  end subroutine CheckWithinTimeRange
    !  #]
  function Get_Date_from_DateTime(DateTime) result(date)
    !  #[
    TYPE(DateTimeType), intent(in) :: DateTime
    type(date_type) :: date ! result

    ! local variables
    integer, save :: daycount_20000101
    logical, save :: first_call = .true.
    ! the DateTimeMod defines the a daycount since 19000101,
    ! the EE_CFI daycount is defined since 20000101, so correct for this
    integer :: intdate ! has format YYYY*100*100+MM*100+DD
    integer(IntAd) :: sum_daycount

    if (DateTimeMissing(DateTime)) then
       call set_date_to_missing(date)
       return
    end if

    IF (first_call) THEN
       daycount_20000101 = conv_date_to_daycount(20000101)
       first_call = .false.
    END IF

    sum_daycount = int(daycount_20000101,IntAd)+int(DateTime%daycount,IntAd)

    if (sum_daycount .ge. missing_indicator_integer_i4_) then
       print *,"ERROR in Get_Date_from_DateTime: "//&
            "sum_daycount out of range."
       print *,"daycount_20000101 = ",daycount_20000101
       print *,"DateTime%daycount = ",DateTime%daycount
       call set_date_to_missing(date)
       return
    end if

    intdate = conv_daycount_to_date(int(sum_daycount))

    if (missing_int(intdate)) then
       print *,"call to conv_daycount_to_date failed !!!"
       print *,"input was: ",int(sum_daycount)
       call set_date_to_missing(date)
       return
    end if

    date = convert_int_to_date(intdate)

    !print *,"daycount_20000101 = ",daycount_20000101
    !print *,"DateTime%daycount = ",DateTime%daycount
    !print *,"intdate = ",intdate
    !call print_date(date)

  end function Get_Date_from_DateTime
    !  #]
  function Get_Time_from_DateTime(DateTime) result(time)
    !  #[ 
    TYPE(DateTimeType), intent(in) :: DateTime
    type(time_type) :: time ! result

    ! local variable
    real(r8_) :: rtime   ! has format HH*60*60+MM*60+SS.SSSSSS

    if (DateTimeMissing(DateTime)) then
       call set_time_to_missing(time)
       return
    end if

    rtime = 1._r8_*DateTime%seconds + 1.e-6_r8_*DateTime%microseconds
    time = convert_real_to_time(rtime)

    !print *,"rtime = ",rtime
    !call print_time(time)

  end function Get_Time_from_DateTime
    !  #]
  function DateTime2String(DateTime,sep_date,sep_time,&
                           round_floor,round_ceil) result(datetimestring)
    !  #[ 
    TYPE(DateTimeType), intent(in) :: DateTime       ! inout
    character(len=19)              :: datetimestring ! result
    character(len=1), optional, intent(in) :: sep_date ! optional separator
    character(len=1), optional, intent(in) :: sep_time ! optional separator
    logical,          optional, intent(in) :: round_floor ! howto round micro-
    logical,          optional, intent(in) :: round_ceil  ! seconds (up/down)

    ! local variables
    type(date_type)   :: date
    type(time_type)   :: time
    character(len=10) :: datestring
    character(len=8)  :: timestring
    logical           :: return_missing

    return_missing = .false.
    if (present(round_floor) .and. present(round_ceil)) then
       return_missing=.true. ! programming error !
    end if

    if (DateTimeMissing(DateTime)) then
       return_missing=.true. ! datetime seems missing
    end if

    if (return_missing) then
       if (present(sep_date)) then
          datestring = "0000"//sep_date//"00"//sep_date//"00"
       else
          datestring = "00000000"
       end if
       if (present(sep_time)) then
          timestring = "00"//sep_time//"00"//sep_time//"00"
       else
          timestring = "000000"
       end if
       datetimestring = trim(datestring)//"T"//trim(timestring)
       return
    end if

    date = Get_Date_from_DateTime(DateTime)
    time = Get_Time_from_DateTime(DateTime)

    if (DateTime%microseconds .eq. 0) then
       ! note that rounding may give a wrong result for round_floor or
       ! round_ceil if the input microseconds count is already exactly
       ! zero, because of numerical inprecision in the underlying
       ! 8 byte real used by the time_type that results from
       ! the Get_Time_from_DateTime() call.
       ! So for this case, bypass the Get_Time_from_DateTime() call
       ! and directly convert the seconds field in DateTime
       ! to a time variable.
       time = convert_real_to_time(real(DateTime%seconds,r8_))
    else
       ! round downwards to whole seconds (needed for FH%Validity_Period fields)
       if (present(round_floor)) then
          if (round_floor) then
             time%second = floor(time%second)
          end if
       end if
       
       ! round upwards to whole seconds (needed for FH%Validity_Period fields)
       if (present(round_ceil)) then
          if (round_ceil) then
             call increment_datetime(date,time,1._r8_)
             time%second = floor(time%second)
          end if
       end if
    end if

    IF (present(sep_date)) THEN
       datestring = date2string_sep(date,sep_date)
       ! 10 chars, format: yyyy-mm-dd
       ! in which the '-' char is defined by sep_date
    ELSE
       datestring = date2string(date) ! 8 chars, format: yyyymmdd
    END IF

    IF (present(sep_time)) THEN
       timestring = time2string_sep(time,sep_time)
       !  8 chars, format: hh:mm:ss
       ! in which the ':' char is defined by sep_time
    ELSE
       timestring = time2string(time) ! 6 chars, format: hhmmss
    END IF

    datetimestring = trim(datestring)//'T'//trim(timestring)

  end function DateTime2String
    !  #]
  function GetCurrentDateTime() result(DateTimeCurrent)
    !  #[
    TYPE(DateTimeType) :: DateTimeCurrent

    ! local variables
    type(date_type) :: date_current
    type(time_type) :: time_current

    ! get the current date/time when the program is running
    call get_current_date_time(date_current,time_current)

    call Set_Date_in_DateTime(DateTimeCurrent,date_current)
    call Set_Time_in_DateTime(DateTimeCurrent,time_current)

  end function GetCurrentDateTime
    !  #]
  subroutine Set_Date_in_DateTime(DateTime,date)
    !  #[
    TYPE(DateTimeType), intent(inout) :: DateTime
    type(date_type),    intent(in)    :: date

    ! local variables
    integer, save :: daycount_20000101
    logical, save :: first_call = .true.
    ! the DateTimeMod defines the a daycount since 19000101,
    ! the EE_CFI daycount is defined since 20000101, so correct for this
    integer   :: intdate ! has format YYYY*100*100+MM*100+DD
    integer   :: daycount

    IF (first_call) THEN
       daycount_20000101 = conv_date_to_daycount(20000101)
       first_call = .false.
    END IF

    intdate = convert_date_to_int(date)
    daycount = conv_date_to_daycount(intdate)
    DateTime%daycount = int(daycount - daycount_20000101,IntAl)
    
  end subroutine Set_Date_in_DateTime
    !  #]
  subroutine Set_Time_in_DateTime(DateTime,time)
    !  #[
    TYPE(DateTimeType), intent(inout) :: DateTime
    type(time_type),    intent(in)    :: time

    ! local variable
    real(r8_) :: rtime   ! has format HH*60*60+MM*60+SS.SSSSSS

    rtime = convert_time_to_real(time)
    DateTime%seconds      = floor(rtime)
    DateTime%microseconds = nint(1.e6*(rtime - DateTime%seconds))

  end subroutine Set_Time_in_DateTime
    !  #]
  subroutine write_DateTime_to_unbuffbinfile(fileunit,DateTime,error_flag)
    !  #[
    integer,            intent(in)  :: fileunit
    TYPE(DateTimeType), intent(in)  :: DateTime
    integer,            intent(out) :: error_flag

    error_flag = no_error

    call write_IntAl_to_bin_file(fileunit,  DateTime%daycount,     error_flag)
    IF (error_flag .ne. no_error) return
    call write_IntAul_to_bin_file(fileunit, DateTime%seconds,      error_flag)
    IF (error_flag .ne. no_error) return
    call write_IntAul_to_bin_file(fileunit, DateTime%microseconds, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine write_DateTime_to_unbuffbinfile
    !  #]
  subroutine write_DateTime_to_buffbin_file(BufferedFile,DateTime,error_flag)
    !  #[
    TYPE(BufferedFile_type), pointer     :: BufferedFile
    TYPE(DateTimeType),      intent(in)  :: DateTime
    integer,                 intent(out) :: error_flag

    error_flag = no_error

    call write_IntAl_to_bin_file(BufferedFile, DateTime%daycount,&
                                 error_flag)
    IF (error_flag .ne. no_error) return
    call write_IntAul_to_bin_file(BufferedFile, DateTime%seconds,&
                                  error_flag)
    IF (error_flag .ne. no_error) return
    call write_IntAul_to_bin_file(BufferedFile, DateTime%microseconds,&
                                  error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine write_DateTime_to_buffbin_file
    !  #]
  subroutine write_DateTime_to_genbin_file(fileunit,DateTime,error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    TYPE(DateTimeType), intent(in)  :: DateTime
    integer,            intent(out) :: error_flag

    error_flag = no_error

    call write_IntAl_to_bin_file(fileunit,  DateTime%daycount,     error_flag)
    IF (error_flag .ne. no_error) return
    call write_IntAul_to_bin_file(fileunit, DateTime%seconds,      error_flag)
    IF (error_flag .ne. no_error) return
    call write_IntAul_to_bin_file(fileunit, DateTime%microseconds, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine write_DateTime_to_genbin_file
    !  #]
  subroutine read_DateTime_frm_unbuffbinfile(fileunit,DateTime,error_flag)
    !  #[
    integer,            intent(in)  :: fileunit
    TYPE(DateTimeType), intent(out) :: DateTime
    integer,            intent(out) :: error_flag

    error_flag = no_error

    call read_IntAl_from_bin_file(fileunit,  DateTime%daycount,     error_flag)
    IF (error_flag .ne. no_error) return
    call read_IntAul_from_bin_file(fileunit, DateTime%seconds,      error_flag)
    IF (error_flag .ne. no_error) return
    call read_IntAul_from_bin_file(fileunit, DateTime%microseconds, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine read_DateTime_frm_unbuffbinfile
    !  #]
  subroutine read_DateTime_from_buffbin_file(BufferedFile,DateTime,error_flag)
    !  #[
    TYPE(BufferedFile_type), pointer     :: BufferedFile
    TYPE(DateTimeType),      intent(out) :: DateTime
    integer,                 intent(out) :: error_flag

    error_flag = no_error

    call read_IntAl_from_bin_file(BufferedFile,  DateTime%daycount,     error_flag)
    IF (error_flag .ne. no_error) return
    call read_IntAul_from_bin_file(BufferedFile, DateTime%seconds,      error_flag)
    IF (error_flag .ne. no_error) return
    call read_IntAul_from_bin_file(BufferedFile, DateTime%microseconds, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine read_DateTime_from_buffbin_file
    !  #]
  subroutine read_DateTime_from_genbin_file(fileunit,DateTime,error_flag)
    !  #[
    TYPE(DirectBinaryIO_fileunit_type), intent(in)  :: fileunit
    TYPE(DateTimeType), intent(out) :: DateTime
    integer,            intent(out) :: error_flag

    error_flag = no_error

    call read_IntAl_from_bin_file(fileunit,  DateTime%daycount,     error_flag)
    IF (error_flag .ne. no_error) return
    call read_IntAul_from_bin_file(fileunit, DateTime%seconds,      error_flag)
    IF (error_flag .ne. no_error) return
    call read_IntAul_from_bin_file(fileunit, DateTime%microseconds, error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine read_DateTime_from_genbin_file
    !  #]
  function Construct_XML_DateTime(DateTime) result(DateTime_XML)
    !  #[
    TYPE(DateTimeType),    intent(in)  :: DateTime
    character(len=maxlen_DateTime_XML) :: DateTime_XML ! result

    ! local variables
    TYPE(date_type)  :: date ! as defined in DateTimeMod
    TYPE(time_type)  :: time ! as defined in DateTimeMod
    character(len=4) :: Year
    character(len=2) :: Month_XML
    character(len=2) :: Day
    character(len=2) :: Hour
    character(len=2) :: Minute
    character(len=9) :: Seconds_XML

    ! example XML DateTime: UTC=2007-10-02T00:00:01.123456
    !                       123456789012345678901234567890
    !
    ! Warning: the current XML implementation uses microsecond presision
    ! but earlier versions of the different processors used second presision!
    !
    ! NOTE that the FH fields that have only seconds precision are
    ! filled using the DateTime2String function

    ! init
    DateTime_XML(:) = ' '
    call init_date(date)
    call init_time(time)

    IF (DateTime%daycount .eq. minval_IntAl) THEN
       ! handler for missing dates
       DateTime_XML = missing_DateTime_XML
       return
    END IF

    date = Get_Date_from_DateTime(DateTime)

    write(Day,      "(i2.2)") date%day
    write(Month_XML,"(i2.2)") date%month
    write(Year,     "(i4.4)") date%year

    time = Get_Time_from_DateTime(DateTime)

    write(Hour,       "(i2.2)") time%hour
    write(Minute,     "(i2.2)") time%minute
    write(Seconds_XML,"(f9.6)") time%second

    ! check if the Seconds_XML has a leading space, and if so, replace it
    ! with a zero
    if (Seconds_XML(1:1) .eq. ' ') Seconds_XML(1:1) = '0'

    write(DateTime_XML,"('UTC=',a4,'-',a2,'-',a2,'T',a2,':',a2,':',a9)") &
          Year, Month_XML, Day, Hour, Minute, Seconds_XML

  end function Construct_XML_DateTime
    !  #]
  function Construct_KVT_DateTime(DateTime) result(DateTime_KVT)
    !  #[
    TYPE(DateTimeType),    intent(in)  :: DateTime
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT ! result

    ! local variables
    TYPE(date_type)  :: date ! as defined in DateTimeMod
    TYPE(time_type)  :: time ! as defined in DateTimeMod
    character(len=4) :: Year
    character(len=3) :: Month_KVT
    character(len=2) :: Day
    character(len=2) :: Hour
    character(len=2) :: Minute
    character(len=9) :: Seconds_KVT
    ! remark: the KVT datetime format stores microseconds as well

    ! example KVT DateTime: 02-OCT-2007 00:00:01.999816
    !                       123456789012345678901234567

    ! init
    DateTime_KVT(:) = ' '
    call init_date(date)
    call init_time(time)

    IF (DateTime%daycount .eq. minval_IntAl) THEN
       ! handler for missing dates
       DateTime_KVT = missing_DateTime_KVT
       return
    END IF

    date = Get_Date_from_DateTime(DateTime)

    write(Day,      "(i2.2)") date%day
    write(Year,     "(i4.4)") date%year

    select case(date%month)
    case( 1); Month_KVT = "JAN"
    case( 2); Month_KVT = "FEB"
    case( 3); Month_KVT = "MAR"
    case( 4); Month_KVT = "APR"
    case( 5); Month_KVT = "MAY"
    case( 6); Month_KVT = "JUN"
    case( 7); Month_KVT = "JUL"
    case( 8); Month_KVT = "AUG"
    case( 9); Month_KVT = "SEP"
    case(10); Month_KVT = "OCT"
    case(11); Month_KVT = "NOV"
    case(12); Month_KVT = "DEC"
    case default
       ! this should never happen !!!
       print *,"WARNING: illegal month number found inside:"
       print *,"==>Construct_KVT_DateTime "
       print *,"input for this subroutine was: "
       call PrintDateTime(DateTime)
       print *,"setting string to missing"
       DateTime_KVT = "[missing]"
       return       
    end select

    time = Get_Time_from_DateTime(DateTime)

    write(Hour,       "(i2.2)") time%hour
    write(Minute,     "(i2.2)") time%minute
    write(Seconds_KVT,"(f9.6)") time%second

    ! check if the Seconds_KVT has a leading space, and if so, replace it
    ! with a zero
    if (Seconds_KVT(1:1) .eq. ' ') Seconds_KVT(1:1) = '0'

    write(DateTime_KVT,"(a2,'-',a3,'-',a4,1x,a2,':',a2,':',a9)") &
         Day, Month_KVT, Year, Hour, Minute, Seconds_KVT

  end function Construct_KVT_DateTime
    !  #]
  function Convert_KVT_to_Num_DateTime(DateTime_KVT) result(DateTime)
    !  #[

    character(len=maxlen_DateTime_KVT), intent(in) :: DateTime_KVT
    TYPE(DateTimeType):: DateTime ! result

    ! local variables
    integer          :: ios
    TYPE(date_type)  :: date ! as defined in DateTimeMod
    TYPE(time_type)  :: time ! as defined in DateTimeMod
    logical          :: CorrectFormat
    character(len=4) :: Year
    character(len=3) :: Month_KVT
    character(len=2) :: Day
    character(len=2) :: Hour
    character(len=2) :: Minute
    character(len=9) :: Seconds_KVT
    ! remark: the KVT datetime format stores microseconds as well

    ! example KVT DateTime: 02-OCT-2007 00:00:01.999816
    !                       123456789012345678901234567

    ! init
    call InitDateTime(DateTime)
    call init_date(date)
    call init_time(time)

    ! return when datetime is missing
    IF (trim(DateTime_KVT) .eq. trim(missing_DateTime_KVT)) return

    ! allow empty DateTime fields (which need no conversion!)
    ! this will happen a lot during development of the L2BP
    !IF (len_trim(DateTime_KVT) .eq. 0) return

    Day         = DateTime_KVT(1:2)
    Month_KVT   = DateTime_KVT(4:6)
    Year        = DateTime_KVT(8:11)
    Hour        = DateTime_KVT(13:14)
    Minute      = DateTime_KVT(16:17)
    Seconds_KVT = DateTime_KVT(19:27)

    CorrectFormat = .true.
    ! check '-', ' ', '.' and ':'
    IF (DateTime_KVT(3:3)   .ne. '-'   ) CorrectFormat = .false.
    IF (DateTime_KVT(7:7)   .ne. '-'   ) CorrectFormat = .false.
    IF (DateTime_KVT(12:12) .ne. ' '   ) CorrectFormat = .false.
    IF (DateTime_KVT(15:15) .ne. ':'   ) CorrectFormat = .false.
    IF (DateTime_KVT(18:18) .ne. ':'   ) CorrectFormat = .false.
    IF (DateTime_KVT(21:21) .ne. '.'   ) CorrectFormat = .false.
    
    ! check if the numbers are really numbers
    IF (verify(Year,       "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Day,        "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Hour,       "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Minute,     "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Seconds_KVT,"0123456789.") .ne. 0) CorrectFormat = .false.

    ! convert the strings to numbers
    read(Day, "(i2)",iostat=ios) date%day
    IF (ios .ne. 0) goto 999
    read(Year,"(i4)",iostat=ios)date%year
    IF (ios .ne. 0) goto 999

    select case(Month_KVT)
    case("JAN"); date%month = 1
    case("FEB"); date%month = 2
    case("MAR"); date%month = 3
    case("APR"); date%month = 4
    case("MAY"); date%month = 5
    case("JUN"); date%month = 6
    case("JUL"); date%month = 7
    case("AUG"); date%month = 8
    case("SEP"); date%month = 9
    case("OCT"); date%month = 10
    case("NOV"); date%month = 11
    case("DEC"); date%month = 12
    case default
       CorrectFormat = .false.
    end select

    read(Hour,       "(i2)",  iostat=ios) time%hour
    IF (ios .ne. 0) goto 999
    read(Minute,     "(i2)",  iostat=ios) time%minute
    IF (ios .ne. 0) goto 999
    read(Seconds_KVT,"(f9.6)",iostat=ios) time%second
    IF (ios .ne. 0) goto 999

    goto 111

    ! catch errors in the read() conversion statement
999 continue
    CorrectFormat = .false.

111 continue

    IF (.not. CorrectFormat) THEN
       print *,"ERROR in Convert_KVT_to_Num_DateTime()"
       print *,"Could not interpret KVT DateTime string, since it does"
       print *,"not conform to the definition: <DD-MMM-YYYY HH:MM:SS.SSSSSS>"
       print *,"DateTime_KVT = ",trim(DateTime_KVT)
       ! leave the DateTime value missing
       return
    END IF

    call Set_Date_in_DateTime(DateTime,date)
    call Set_Time_in_DateTime(DateTime,time)

  end function Convert_KVT_to_Num_DateTime
    !  #]
  function Convert_XML_to_Num_DateTime(DateTime_XML, tagname) result(DateTime)
    !  #[
    character(len=maxlen_DateTime_XML), intent(in) :: DateTime_XML
    character(len=*),                   intent(in) :: tagname
    TYPE(DateTimeType)                             :: DateTime ! result

    ! local variables
    integer          :: ios
    TYPE(date_type)  :: date ! as defined in DateTimeMod
    TYPE(time_type)  :: time ! as defined in DateTimeMod
    logical          :: CorrectFormat
    character(len=4) :: Year
    character(len=2) :: Month_XML
    character(len=2) :: Day
    character(len=2) :: Hour
    character(len=2) :: Minute
    character(len=9) :: Seconds_XML

    ! example XML DateTime: UTC=2007-10-02T00:00:01.123456
    !                       123456789012345678901234567890

    ! init
    call InitDateTime(DateTime)
    call init_date(date)
    call init_time(time)

    ! return when datetime is missing
    if (trim(DateTime_XML) .eq. trim(missing_DateTime_XML)) return

    ! return on StartOfMission code
    if (trim(DateTime_XML) .eq. trim(DateTime_StartOfMission_XML)) return
    
    ! allow empty DateTime fields (which need no conversion!)
    ! this will happen a lot during development of the L2BP
    !IF (len_trim(DateTime_XML) .eq. 0) return

    Year        = DateTime_XML(5:8)
    Month_XML   = DateTime_XML(10:11)
    Day         = DateTime_XML(13:14)
    Hour        = DateTime_XML(16:17)
    Minute      = DateTime_XML(19:20)
    Seconds_XML = DateTime_XML(22:30)

    CorrectFormat = .true.

    ! check the string length
    if (len_trim(DateTime_XML) .ne. maxlen_DateTime_XML) then
       CorrectFormat = .false.
       goto 111
    end if

    ! check "UTC=", '-' and 'T' and ':'
    IF (DateTime_XML(1:4)   .ne. "UTC=") CorrectFormat = .false.
    IF (DateTime_XML(9:9)   .ne. '-'   ) CorrectFormat = .false.
    IF (DateTime_XML(12:12) .ne. '-'   ) CorrectFormat = .false.
    IF (DateTime_XML(15:15) .ne. 'T'   ) CorrectFormat = .false.
    IF (DateTime_XML(18:18) .ne. ':'   ) CorrectFormat = .false.
    IF (DateTime_XML(21:21) .ne. ':'   ) CorrectFormat = .false.
    IF (DateTime_XML(24:24) .ne. '.'   ) CorrectFormat = .false.

    ! check if the numbers are really numbers
    IF (verify(Year,       "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Month_XML,  "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Day,        "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Hour,       "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Minute,     "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Seconds_XML,"0123456789.") .ne. 0) CorrectFormat = .false.

    read(Day,        "(i2)",iostat=ios) date%day
    IF (ios .ne. 0) goto 999
    read(Month_XML,  "(i2)",iostat=ios) date%month
    IF (ios .ne. 0) goto 999
    read(Year,       "(i4)",iostat=ios) date%year
    IF (ios .ne. 0) goto 999
    read(Hour,       "(i2)",iostat=ios) time%hour
    IF (ios .ne. 0) goto 999
    read(Minute,     "(i2)",iostat=ios) time%minute
    IF (ios .ne. 0) goto 999
    read(Seconds_XML,"(f9.6)",iostat=ios) time%second
    IF (ios .ne. 0) goto 999

    goto 111

    ! catch errors in the read() conversion statement
999 continue
    CorrectFormat = .false.

111 continue

    ! Verify numerical values

    ! ensure end-of-mission code 31-12-9999 is accepted
    if (.not. end_of_mission(date)) then
       if ( (date%day .lt. 1 ) .or. &
            (date%day .gt. 31)    ) then
          call logmsg(log_error,"Error in Convert_XML_to_Num_DateTime: "//&
               "Invalid day number detected: "//trim(Day))
          CorrectFormat = .false.
       end if
       if ( (date%month .lt. 1 ) .or. &
            (date%month .gt. 12)    ) then
          call logmsg(log_error,"Error in Convert_XML_to_Num_DateTime: "//&
               "Invalid month number detected: "//trim(Month_XML))
          CorrectFormat = .false.
       end if
       if ( (date%year .lt. 1900 ) .or. &
            (date%year .gt. 2100)    ) then
          call logmsg(log_error,"Error in Convert_XML_to_Num_DateTime: "//&
               "Unsupported year number detected: "//trim(Year))
          CorrectFormat = .false.
       end if
    end if

    if ( (time%hour .lt. 0 ) .or. &
         (time%hour .gt. 23)    ) then
       call logmsg(log_error,"Error in Convert_XML_to_Num_DateTime: "//&
            "Invalid hour value detected: "//trim(Hour))
       CorrectFormat = .false.
    end if
    if ( (time%minute .lt. 0 ) .or. &
         (time%minute .gt. 59)    ) then
       call logmsg(log_error,"Error in Convert_XML_to_Num_DateTime: "//&
            "Invalid minute value detected: "//trim(Minute))
       CorrectFormat = .false.
    end if
    ! allow the second count to reach 61 to allow for leap seconds
    if ( (time%second .lt. 0._r8_ ) .or. &
         (time%second .gt. 61._r8_)    ) then
       call logmsg(log_error,"Error in Convert_XML_to_Num_DateTime: "//&
            "Invalid second value detected: "//trim(Seconds_XML),&
            realacc_precision=12)
       CorrectFormat = .false.
    end if

    IF (.not. CorrectFormat) THEN
       call logmsg(log_error,"ERROR in Convert_XML_to_Num_DateTime(): "//&
            "Could not interpret XML DateTime string, since it does "//&
            "not conform to the definition: "//&
            "<UTC=YYYY-MM-DDTHH:MM:SS.UUUUUU>. "//&
            "DateTime_XML = ["//trim(DateTime_XML)//"] "//&
            "The problem occurred in xml tag: "//trim(tagname),&
            SignalFatalError=.true.,&
            FatalError=error_xml)
       ! leave the DateTime value missing
       return
    END IF

    call Set_Date_in_DateTime(DateTime,date)
    call Set_Time_in_DateTime(DateTime,time)

  end function Convert_XML_to_Num_DateTime
    !  #]
  function Convert_JobOrd_to_Num_DateTime(DateTime_JobOrder) result(DateTime)
    !  #[
    character(len=maxlen_DateTime_JobOrder), intent(in) :: DateTime_JobOrder
    TYPE(DateTimeType):: DateTime ! result

    ! local variables
    integer          :: ios
    TYPE(date_type)  :: date ! as defined in DateTimeMod
    TYPE(time_type)  :: time ! as defined in DateTimeMod
    logical          :: CorrectFormat
    integer          :: error_flag
    character(len=4) :: Year
    character(len=2) :: Month
    character(len=2) :: Day
    character(len=2) :: Hour
    character(len=2) :: Minute
    character(len=8) :: Seconds
    integer(i8_)     :: microseconds
    ! remark: the KVT datetime format stores microseconds as well

    ! example JobOrder DateTime: <Start>20060907_221155059000</Start>
    !                                   123456789012345678901 = 21 chars
    ! format                           "YYYYMMDD_HHMMSSSSSSSS"

    ! init
    call InitDateTime(DateTime)
    call init_date(date)
    call init_time(time)

    Year    = DateTime_JobOrder(1:4)
    Month   = DateTime_JobOrder(5:6)
    Day     = DateTime_JobOrder(7:8)
    Hour    = DateTime_JobOrder(10:11)
    Minute  = DateTime_JobOrder(12:13)
    Seconds = DateTime_JobOrder(14:21) ! actually these are microseconds

    CorrectFormat = .true.
    ! check '-', ' ', '.' and ':'
    IF (DateTime_JobOrder(9:9)   .ne. '_'   ) CorrectFormat = .false.
    
    ! check if the numbers are really numbers
    IF (verify(Year,   "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Month,  "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Day,    "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Hour,   "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Minute, "0123456789") .ne. 0) CorrectFormat = .false.
    IF (verify(Seconds,"0123456789") .ne. 0) CorrectFormat = .false.

    ! convert the strings to numbers
    read(Year, "(i4)",iostat=ios)date%year
    IF (ios .ne. 0) goto 999
    read(Month,"(i2)",iostat=ios)date%month
    IF (ios .ne. 0) goto 999
    read(Day,  "(i2)",iostat=ios) date%day
    IF (ios .ne. 0) goto 999

    read(Hour,   "(i2)",  iostat=ios) time%hour
    IF (ios .ne. 0) goto 999
    read(Minute, "(i2)",  iostat=ios) time%minute
    IF (ios .ne. 0) goto 999
    read(Seconds,"(i8)",iostat=ios)   microseconds
    IF (ios .ne. 0) goto 999

    goto 111

    ! catch errors in the read() conversion statement
999 continue
    CorrectFormat = .false.
    error_flag = error_reading_file

111 continue

    time%second = 1.e-6_r8_ * microseconds

    call test_date(date,error_flag)
    IF (error_flag .ne. no_error) CorrectFormat = .false.

    call test_time(time,error_flag)
    IF (error_flag .ne. no_error) CorrectFormat = .false.

    IF (.not. CorrectFormat) THEN
       call logmsg(log_error,"ERROR in Convert_JobOrd_to_Num_DateTime(): "//&
            "Could not interpret JobOrder DateTime string, since it does "//&
            "not conform to the definition: YYYYMMDD_HHMMSSSSSSSS "//&
            "DateTime_JobOrder = "//trim(DateTime_JobOrder),&
            SignalFatalError = .true.,FatalError=error_flag)
       ! leave the DateTime value missing
       return
    END IF

    call Set_Date_in_DateTime(DateTime,date)
    call Set_Time_in_DateTime(DateTime,time)

  end function Convert_JobOrd_to_Num_DateTime
    !  #]
  function Convert_KVT_to_XML_DateTime(DateTime_KVT) result(DateTime_XML)
    !  #[
    character(len=maxlen_DateTime_KVT), intent(in) :: DateTime_KVT ! len = 27
    character(len=maxlen_DateTime_XML) :: DateTime_XML ! result    ! len = 30 

    ! local variable
    TYPE(DateTimeType)  :: DateTime

    DateTime     = Convert_KVT_to_Num_DateTime(DateTime_KVT)
    DateTime_XML = Construct_XML_DateTime(DateTime)

  end function Convert_KVT_to_XML_DateTime
    !  #]
  function Convert_XML_to_KVT_DateTime(DateTime_XML, tagname) &
       result(DateTime_KVT)
    !  #[
    character(len=maxlen_DateTime_XML), &
                            intent(in) :: DateTime_XML ! len = 30 (or 23)
    character(len=*),       intent(in) :: tagname
    character(len=maxlen_DateTime_KVT) :: DateTime_KVT ! result    ! len = 27

    ! local variable
    TYPE(DateTimeType)  :: DateTime

    DateTime     = Convert_XML_to_Num_DateTime(DateTime_XML, tagname)
    DateTime_KVT = Construct_KVT_DateTime(DateTime)

  end function Convert_XML_to_KVT_DateTime
    !  #]
  subroutine Fillblanks(chain)
    !  #[
    ! This subroutine fills blanks with zeroes
    ! P. Poli 24/11/2005.
    character (len=*) :: chain
    
    integer :: ipos
    
    do ipos=1,len_trim(chain)
       if (chain(ipos:ipos) .eq. ' ') chain(ipos:ipos)='0'
    enddo
  end subroutine Fillblanks
    !  #]
  !---------------------------------------
  ! some helper routines for conversion and checking
  !-----------------------------------------------------
  subroutine GetBoolean_from_xml_tree(xml_tree,xml_path,b,error_flag, &
                                      workaround_allow_capitals)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    logical,                    intent(out) :: b
    integer,                    intent(out) :: error_flag
    ! a workaround needed for the AUX_MRC file
    logical, optional, intent(in) :: workaround_allow_capitals

    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    b = .false.

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_IntAs,"GetBoolean_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetBoolean_from_xml_tree():"//&
            "trying to convert an empty string to a boolean value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the boolean value from the string
    call GetBoolXml(text,b,error_flag,workaround_allow_capitals)
    IF (error_flag .ne. no_error) return

  end subroutine GetBoolean_from_xml_tree
    !  #]
  subroutine GetIntAuc_from_xml_tree(xml_tree,xml_path,i,error_flag,unit,&
                                     workaround_long_path)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    integer(IntAuc),            intent(out) :: i
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: unit
    logical,          optional, intent(in)  :: workaround_long_path

    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    i = missing_indicator_IntAuc

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag, &
                             workaround_long_path=workaround_long_path)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_IntAuc,"GetIntAuc_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetIntAuc_from_xml_tree():"//&
            "trying to convert an empty string to a numerical value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the integer value from the string
    call GetIntAuc(text,i,error_flag)
    IF (error_flag .ne. no_error) return

    IF (present(unit)) THEN
       ! check if we have the expected physical "unit" 
       call Check_Unit_from_xml_tree(xml_tree,xml_path,unit,error_flag,&
                                     workaround_long_path=workaround_long_path)
       IF (error_flag .ne. no_error) return
    END IF

  end subroutine GetIntAuc_from_xml_tree
    !  #]
  subroutine GetIntAs_from_xml_tree(xml_tree,xml_path,i,error_flag,unit)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    integer(IntAs),             intent(out) :: i
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: unit

    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    i = missing_indicator_IntAs

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_IntAs,"GetIntAs_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetIntAs_from_xml_tree():"//&
            "trying to convert an empty string to a numerical value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the integer value from the string
    call GetIntAs(text,i,error_flag)
    IF (error_flag .ne. no_error) return

    IF (present(unit)) THEN
       ! check if we have the expected physical "unit" 
       call Check_Unit_from_xml_tree(xml_tree,xml_path,unit,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

  end subroutine GetIntAs_from_xml_tree
    !  #]
  subroutine GetIntAus_from_xml_tree(xml_tree,xml_path,i,error_flag,unit)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    integer(IntAus),            intent(out) :: i
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: unit

    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    i = missing_indicator_IntAus

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_IntAus,"GetIntAus_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetIntAus_from_xml_tree():"//&
            "trying to convert an empty string to a numerical value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the integer value from the string
    call GetIntAus(text,i,error_flag)
    IF (error_flag .ne. no_error) return

    IF (present(unit)) THEN
       ! check if we have the expected physical "unit" 
       call Check_Unit_from_xml_tree(xml_tree,xml_path,unit,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

  end subroutine GetIntAus_from_xml_tree
    !  #]
  subroutine GetIntAl_from_xml_tree(xml_tree,xml_path,i,error_flag,unit)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    integer(IntAl),             intent(out) :: i
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: unit

    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    i = missing_indicator_IntAl

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_IntAl,"GetIntAl_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetIntAl_from_xml_tree():"//&
            "trying to convert an empty string to a numerical value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the integer value from the string
    call GetIntAl(text,i,error_flag)
    IF (error_flag .ne. no_error) return

    IF (present(unit)) THEN
       ! check if we have the expected physical "unit" 
       call Check_Unit_from_xml_tree(xml_tree,xml_path,unit,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

  end subroutine GetIntAl_from_xml_tree
    !  #]
  subroutine GetIntAul_from_xml_tree(xml_tree,xml_path,i,error_flag,unit)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    integer(IntAul),            intent(out) :: i
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: unit

    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    i = missing_indicator_IntAul

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_IntAul,"GetIntAul_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetIntAul_from_xml_tree():"//&
            "trying to convert an empty string to a numerical value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the integer value from the string
    call GetIntAul(text,i,error_flag)
    IF (error_flag .ne. no_error) return

    IF (present(unit)) THEN
       ! check if we have the expected physical "unit" 
       call Check_Unit_from_xml_tree(xml_tree,xml_path,unit,error_flag)
       IF (error_flag .ne. no_error) return
    END IF

  end subroutine GetIntAul_from_xml_tree
    !  #]
  subroutine GetFAdoxy_from_xml_tree(xml_tree, xml_path, x, error_flag, &
                                     unit, workaround_long_path)
    !  #[
    TYPE(xml_node_type),        pointer     :: xml_tree
    character(len=*),           intent(in)  :: xml_path
    real(FAdoxy),               intent(out) :: x
    integer,                    intent(out) :: error_flag
    character(len=*), optional, intent(in)  :: unit
    logical,          optional, intent(in)  :: workaround_long_path
    
    ! local variables
    character(len=max_str_len)  :: text

    ! init
    error_flag = no_error
    x = missing_indicator_FAdoxy

    ! get the string value from the xml_tree
    call xml_node_get_string(xml_tree,xml_path,text,error_flag, &
                             workaround_long_path=workaround_long_path)
    IF (error_flag .ne. no_error) return
    text = check_length_xml_item(text,xml_path,&
                                 maxlen_FAdoxy,"GetFAdoxy_from_xml_tree")

    if (len_trim(text) .eq. 0) then
       call logmsg(log_warn,"WARNING in GetFAdoxy_from_xml_tree():"//&
            "trying to convert an empty string to a numerical value !!! "//&
            "Are you sure your xml-path setting is valid? "//&
            "The current setting is: ["//trim(xml_path)//"]")
    end if

    ! get the real value from the string
    call GetFAdoxy(text,x,error_flag)
    IF (error_flag .ne. no_error) return

    IF (present(unit)) THEN
       ! check if we have the expected physical "unit" 
       call Check_Unit_from_xml_tree(xml_tree,xml_path,unit,error_flag, &
                                     workaround_long_path=workaround_long_path)
       IF (error_flag .ne. no_error) return
    END IF

  end subroutine GetFAdoxy_from_xml_tree
    !  #]
  subroutine Check_Unit_from_xml_tree(xml_tree,xml_path,&
                                      expected_unit, error_flag, &
                                      warn_only, workaround_long_path)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_path
    character(len=*),    intent(in)  :: expected_unit
    integer,             intent(out) :: error_flag
    logical, optional,   intent(in)  :: warn_only
    logical, optional,   intent(in)  :: workaround_long_path
    
    ! local variables
    character(len=max_str_len)  :: attr_value
    logical :: do_warn_only

    do_warn_only = .false.
    if (present(warn_only)) do_warn_only = warn_only

    error_flag = no_error

    ! check if we have the expected physical "unit" 
    call xml_tree_read_string_attribute(xml_tree,xml_path,"unit",&
                       attr_value,error_flag, silent=.true., &
                       workaround_long_path=workaround_long_path)
    if (error_flag .ne. no_error) then
       if (do_warn_only) then
          ! ignore this error, only warn about it
          call logmsg(log_warn,"WARNING: Missing unit attribute for "//&
                      "xml path: "//trim(xml_path)//"; expected unit: "//&
                      trim(expected_unit))
          error_flag = no_error
          ! the unit is missing, so return and skip the check of the
          ! unit value as defined below
          return
       else
          ! report this error and abort reading this file
          call logmsg(log_error,"ERROR: Missing unit attribute for "//&
                      "xml path: "//trim(xml_path)//"; expected unit: "//&
                      trim(expected_unit))
          return
       end if
    end if

    IF (trim(attr_value) .ne. trim(expected_unit)) THEN
       call logmsg(log_error,"ERROR in Check_Unit_from_xml_tree():"//&
            "expected unit ["//trim(expected_unit)//&
            "] differs from actual unit ["//trim(attr_value)//&
            "] for item ["//trim(xml_path)//"]")
       error_flag = error_reading_file
       return
    END IF
    
  end subroutine Check_Unit_from_xml_tree
    !  #]
  subroutine add_xml_item(xml_tree, path_in, &
                          item_name, item, error_flag, phys_unit )
    !  #[
    ! a subroutine to combine some code common to MPH, SPH and DSD handling

    TYPE(xml_node_type), pointer     :: xml_tree   ! points to updated struct
    character(len=*),    intent(in)  :: path_in    ! input
    character(len=*),    intent(in)  :: item_name  ! input
    character(len=*),    intent(in)  :: item       ! input
    integer,             intent(out) :: error_flag
    character(len=*), optional, intent(in) :: phys_unit ! optional input

    ! local variables
    character(len=max_str_len) :: path

    error_flag = no_error

    call xml_tree_add_child(xml_tree,path_in,trim(item_name),error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(path_in)//"/"//trim(item_name)
    call xml_tree_set_string_node_value(xml_tree,path,trim(adjustl(item)),&
                                        error_flag)
    IF (error_flag .ne. no_error) return

    if (present(phys_unit)) then
       call xml_tree_add_and_set_attribute(xml_tree,path,&
                                           "unit", trim(phys_unit),&
                                           error_flag)
    end if

  end subroutine add_xml_item
    !  #]
  subroutine verify_correct_kvt_format(str_value,data_type,field_name,&
                                       verified_str_value, error_flag)
    !  #[ ensure correct kvt format, and issue a warning if it was wrong
    ! method: convert to a numerical value first.
    ! then convert back to the KVT string format
    ! finally verify that the result is identical to the input string

    character(len=*), intent(in) :: str_value  ! input
    character(len=*), intent(in) :: data_type  ! input
    character(len=*), intent(in) :: field_name ! input
    character(len=len(str_value)), &
                      intent(out) :: verified_str_value ! output
    integer,          intent(out) :: error_flag         ! output

    ! local variables 
    integer           :: expected_str_length
!    integer(IntAc)    :: num_value_IntAc
!    integer(IntAuc)   :: num_value_IntAuc
!    integer(IntAs)    :: num_value_IntAs
!    integer(IntAus)   :: num_value_IntAus
    integer(IntAl)    :: num_value_IntAl
!    integer(IntAul)   :: num_value_IntAul
!    integer(IntAd)    :: num_value_IntAd
    real(FAdoxy)      :: num_value_FAdoxy
!    character(len=maxlen_IntAc)  :: str_value_IntAc
!    character(len=maxlen_IntAuc) :: str_value_IntAuc
!    character(len=maxlen_IntAs)  :: str_value_IntAs
!    character(len=maxlen_IntAus) :: str_value_IntAus
    character(len=maxlen_IntAl)  :: str_value_IntAl
!    character(len=maxlen_IntAul) :: str_value_IntAul
!    character(len=maxlen_IntAd)  :: str_value_IntAd
    character(len=maxlen_FAdo76) :: str_value_FAdo76

    ! init to an invalid value that will surely be noticed downstream
    verified_str_value(:) = '!'
    error_flag = no_error
    expected_str_length = -1

    select case(trim(data_type))
    case('IntAl')
       !  #[ verify the IntAl format
       expected_str_length = maxlen_IntAl
       if (len_trim(str_value) .gt. 0) then
          read(str_value,*,err=950) num_value_IntAl
       else
          num_value_IntAl = missing_indicator_IntAl
       end if
       call SetIntAl(num_value_IntAl,str_value_IntAl,error_flag)
       IF (error_flag .ne. no_error) goto 999
       verified_str_value = str_value_IntAl
       !  #]
    case('FAdo76')
       !  #[ verify the FAdo76 format
       expected_str_length = maxlen_FAdo76
       if (len_trim(str_value) .gt. 0) then
          read(str_value,*,err=950) num_value_FAdoxy
       else
          num_value_FAdoxy = missing_indicator_FAdoxy
       end if
       call SetFAdo76(num_value_FAdoxy,str_value_FAdo76,error_flag)
       IF (error_flag .ne. no_error) goto 999
       verified_str_value = str_value_FAdo76
       !  #]
    case default
       !  #[ catch unknown data types
       call logmsg(log_warn,'WARNING in verify_correct_kvt_format: '//&
            'a check has not yet been implemented for datatype: '//&
            trim(data_type)//'. Please use this testcase to implement it.')
       verified_str_value = str_value
       return 
       !  #]
    end select

    if (len(str_value) .ne. expected_str_length) then
       if (len(str_value) .lt. expected_str_length) then
          call logmsg(log_warn,'ERROR in verify_correct_kvt_format: '//&
               'string length seems to short to hold a kvt number of '//&
               'type '//trim(data_type)//' for '//&
               'fieldname: '//trim(field_name))
          error_flag = error_programming
          return
       else
          call logmsg(log_warn,'WARNING in verify_correct_kvt_format: '//&
               'string length seems to long for a kvt number of '//&
               'type '//trim(data_type)//&
               '. Result will have additional spaces. '//&
               'fieldname: '//trim(field_name))
       end if
    end if
    
    if (trim(verified_str_value) .ne. trim(str_value)) then
       call logmsg(log_warn,"WARNING in verify_correct_kvt_format: "//&
            "KVT string format check failed for field: "//&
            trim(field_name)//". Current string value is: "//&
            trim(str_value)//" but this should be: "//trim(verified_str_value))
    end if

    return

950 call logmsg(log_error,'ERROR in verify_correct_kvt_format: '//&
         'could not convert input string to numercial value for field: '//&
         trim(field_name)//". Current string value is: "//&
         trim(str_value)//". Datetype was expected to be: "//&
         trim(data_type))
    error_flag = error_programming
    return

999 call logmsg(log_error,'ERROR in verify_correct_kvt_format: '//&
         'string conversion failed. Premature exit of '//&
         'subroutine verify_correct_kvt_format...')
    error_flag = error_programming
    return

  end subroutine verify_correct_kvt_format
    !  #]
  !---------------------------------------
end module EE_CFI_Datatypes
