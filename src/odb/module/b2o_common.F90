#include "b2o_config.h"

module b2o_common

#ifdef B2O_HAVE_IFSAUX
use parkind1, only : JPIM, JPRB, JPRD
#endif

implicit none

#ifdef B2O_HAVE_IFSAUX
private :: JPIM, JPRB, JPRD
integer, parameter :: B2O_INT = JPIM
integer, parameter :: B2O_DOUBLE = JPRD
integer, parameter :: B2O_HOOKT = JPRB
#else
integer, parameter :: B2O_INT = selected_int_kind(9)
integer, parameter :: B2O_DOUBLE = selected_real_kind(13, 300)
integer, parameter :: B2O_HOOKT = B2O_DOUBLE
#endif

integer(kind=b2o_int), parameter :: ODB_IGNORE = 0
integer(kind=b2o_int), parameter :: ODB_INTEGER = 1
integer(kind=b2o_int), parameter :: ODB_REAL = 2
integer(kind=b2o_int), parameter :: ODB_STRING = 3
integer(kind=b2o_int), parameter :: ODB_BITFIELD = 4
integer(kind=b2o_int), parameter :: ODB_DOUBLE = 5

real(kind=b2o_double), parameter :: BUFR_MISSING_REAL = 1.7e38_B2O_DOUBLE
real(kind=b2o_double), parameter :: B2O_GRAVITY = 9.80665_B2O_DOUBLE
real(kind=b2o_double), parameter :: ODB_MISSING_REAL = -2147483647
integer(kind=b2o_int), parameter :: ODB_MISSING_INT = 2147483647

! For backward compatibility
real(kind=b2o_double), parameter :: RVIND = BUFR_MISSING_REAL
integer(kind=b2o_int), parameter :: NVIND = ODB_MISSING_INT

integer(kind=b2o_int), parameter :: B2O_DEBUG = 0
integer(kind=b2o_int), parameter :: B2O_INFO = 1
integer(kind=b2o_int), parameter :: B2O_WARNING = 2
integer(kind=b2o_int), parameter :: B2O_ERROR = 3

integer(kind=b2o_int), parameter :: B2O_SUCCESS = 0
integer(kind=b2o_int), parameter :: B2O_END_OF_FILE = -1
integer(kind=b2o_int), parameter :: B2O_IO_ERROR = -2
integer(kind=b2o_int), parameter :: B2O_SKIP_MESSAGE = -3
integer(kind=b2o_int), parameter :: B2O_UNSUPPORTED_SUBTYPE = -4
integer(kind=b2o_int), parameter :: B2O_ASSERTION_ERROR = -5
integer(kind=b2o_int), parameter :: B2O_DECODING_ERROR = -6
integer(kind=b2o_int), parameter :: B2O_UNRECOGNIZED_TABLE = -7
integer(kind=b2o_int), parameter :: B2O_INTERNAL_ERROR = -8
integer(kind=b2o_int), parameter :: B2O_VALUE_ERROR = -9

integer(kind=b2o_int), parameter :: B2O_KIND_UNKNOWN = 0
integer(kind=b2o_int), parameter :: B2O_KIND_HEADER = 1
integer(kind=b2o_int), parameter :: B2O_KIND_BODY = 2

integer(kind=b2o_int), parameter :: jsup = 9
integer(kind=b2o_int), parameter :: jsec0 = 3
integer(kind=b2o_int), parameter :: jsec1 = 80
integer(kind=b2o_int), parameter :: jsec2 =16384
integer(kind=b2o_int), parameter :: jsec3 = 4
integer(kind=b2o_int), parameter :: jsec4 = 2
integer(kind=b2o_int), parameter :: jkey = 46
integer(kind=b2o_int), parameter :: B2O_BYTES_PER_WORD = 4
integer(kind=b2o_int), parameter :: kelem = 160000 ! expected number of elements
integer(kind=b2o_int), parameter :: jwork = 4096000
integer(kind=b2o_int), parameter :: kvals = 4096000

interface

subroutine b2o_log_proc(level, message, mpi_rank)
    implicit none
    integer(kind=4), intent(in) :: level
    character(len=*), intent(in) :: message
    integer(kind=4), intent(in) :: mpi_rank
end subroutine

subroutine b2o_c_log_proc(level, message)
    use, intrinsic :: iso_c_binding
    implicit none
    integer(kind=c_int), value :: level
    character(kind=c_char), dimension(*) :: message
end subroutine

end interface

type b2o_context_t
    integer(kind=b2o_int) :: odb_handle
    integer(kind=b2o_int) :: pool_number
    integer(kind=b2o_int) :: number_of_pools
    integer(kind=b2o_int) :: log_level
    integer(kind=b2o_int) :: mpi_rank = 0
    integer(kind=b2o_int), pointer :: subsets_per_pool(:)
    character(len=1024) :: subsets_per_pool_file = ""
    logical :: is_inited = .false.
    logical :: is_default = .false.
    procedure(b2o_log_proc), pointer, nopass :: log_proc => null()
    procedure(b2o_c_log_proc), pointer, nopass :: c_log_proc => null()
end type

type b2o_options_t
    integer(kind=b2o_int) :: thinning = 1
    real(kind=b2o_double) :: position_error_tolerance = 0.1d0
    real(kind=b2o_double) :: height_error_tolerance = 5.d0
    logical :: allsky = .false.
    logical :: verbose = .false.
    character(len=512) :: code_mappings_file = ""
    character(len=512) :: schema_file = ""
end type

type b2o_table_t
    character(len=64) :: name = ""
    character(len=64), dimension(:), pointer :: column_names => null()
    real(kind=b2o_double), dimension(:,:), pointer :: data => null()
    real(kind=b2o_double), dimension(:), pointer :: default_values => null()
    integer(kind=b2o_int) :: rows = 0
    integer(kind=b2o_int) :: columns = 0
    integer(kind=b2o_int) :: max_rows = 0
    integer(kind=b2o_int) :: kind = B2O_KIND_UNKNOWN
    logical :: is_used = .false.
    type(b2o_table_t), pointer :: next => null()
end type

type b2o_link_t
    type(b2o_table_t), pointer :: parent => null()
    type(b2o_table_t), pointer :: child => null()
    integer(kind=b2o_int) :: offset = 0
    integer(kind=b2o_int) :: offset_index = 0
    integer(kind=b2o_int) :: length_index = 0
    type(b2o_link_t), pointer :: next => null()
end type

type b2o_handle_t
    type(b2o_options_t) :: options
    integer(kind=b2o_int) :: unit = 0
    character(len=256) :: filename = ""
    logical :: is_inited = .false.
    character(len=64), pointer :: schema(:) => null()

    integer(kind=b2o_int) :: subtype
    integer(kind=b2o_int) :: subsets ! number of subsets
    integer(kind=b2o_int) :: levels ! number of levels per subset
    integer(kind=b2o_int) :: variables ! number of variables per subset
    integer(kind=b2o_int) :: entries ! number of entries per subset
    integer(kind=b2o_int) :: total_entries
    integer(kind=b2o_int) :: thinning
    integer(kind=b2o_int) :: seqno = 1
    integer(kind=b2o_int) :: message_number = 0
    integer(kind=b2o_int) :: subset_number = 0

    type(b2o_context_t), pointer :: context => null()
    type(b2o_table_t), pointer :: tables => null()
    type(b2o_link_t), pointer :: links => null()

    logical :: allsky = .false.
    logical :: is_prepared = .false.
    logical :: is_first_message = .false.
    logical :: is_first_subset = .true.

    integer(kind=b2o_int) :: kel ! expected number of elements
    integer(kind=b2o_int) :: ktdlen ! size of section 3 descriptors
    integer(kind=b2o_int) :: ktdexl ! size of expanded descriptors
    integer(kind=b2o_int), pointer :: ktdlst(:) ! section 3 descriptors

    integer(kind=b2o_int) :: buffer_capacity = 256 ! in bytes
    integer(kind=b2o_int) :: buffer_size = 0 ! in bytes
    integer(kind=b2o_int), pointer :: buffer(:) ! message buffer

    integer(kind=b2o_int), dimension(JSUP)  :: suplementary_info
    integer(kind=b2o_int), dimension(JSEC0) :: ksec0
    integer(kind=b2o_int), dimension(JSEC1) :: ksec1
    integer(kind=b2o_int), dimension(JSEC2) :: ksec2
    integer(kind=b2o_int), dimension(JSEC3) :: ksec3
    integer(kind=b2o_int), dimension(JSEC4) :: ksec4
    integer(kind=b2o_int), dimension(JKEY)  :: rdb_info

    integer(kind=b2o_int), pointer :: expanded_descriptors(:)
    real(kind=b2o_double), pointer :: expanded_values(:)
    character(len=64), pointer :: expanded_names(:)
    character(len=24), pointer :: expanded_units(:)
    character(len=80), pointer :: cvals(:) ! BUFR code table or CCITTIA5 of expanded value

    integer(kind=b2o_int) :: kbox ! number of unboxed rows
    integer(kind=b2o_int) :: kapp ! number of unboxed columns
    integer(kind=b2o_int) :: klen ! next unboxed column offset
    integer(kind=b2o_int), pointer :: unboxed_descriptors(:)
    real(kind=b2o_double), pointer :: unboxed_values(:)
    character(len=24), pointer :: unboxed_units(:)
    character(len=64), pointer :: unboxed_names(:)
end type

character(len=32), dimension(10), parameter :: ODB_HEADER_TABLES = (/ &
    "collocated_imager_information", &
    "conv                         ", &
    "gnssro                       ", &
    "hdr                          ", &
    "radiance                     ", &
    "resat                        ", &
    "sat                          ", &
    "satob                        ", &
    "scatt                        ", &
    "smos                         "  &
/)

character(len=32), dimension(6), parameter :: ODB_BODY_TABLES = (/ &
    "body                  ", &
    "conv_body             ", &
    "errstat               ", &
    "radiance_body         ", &
    "resat_averaging_kernel", &
    "scatt_body            "  &
/)

end module b2o_common
