#include "b2o_config.h"

module b2o_common

#ifdef B2O_HAVE_IFSAUX
<<<<<<< HEAD
use parkind1, only : JPIM, JPRB, JPRD
=======
use parkind1, only : JPIM, JPRD
>>>>>>> mf-CY46T1_bf.02
#endif

use yomhook, only : lhook, dr_hook

use eccodes

implicit none

#ifdef B2O_HAVE_IFSAUX
<<<<<<< HEAD
private :: JPIM, JPRB, JPRD
integer, parameter :: B2O_INT = JPIM
integer, parameter :: B2O_DOUBLE = JPRD
integer, parameter :: B2O_HOOKT = JPRB
=======
private :: JPIM, JPRD
integer, parameter :: B2O_INT = JPIM
integer, parameter :: B2O_DOUBLE = JPRD
>>>>>>> mf-CY46T1_bf.02
#else
integer, parameter :: B2O_INT = selected_int_kind(9)
integer, parameter :: B2O_DOUBLE = selected_real_kind(13, 300)
integer, parameter :: B2O_HOOKT = B2O_DOUBLE
#endif

integer(b2o_int), parameter :: ODB_IGNORE = 0
integer(b2o_int), parameter :: ODB_INTEGER = 1
integer(b2o_int), parameter :: ODB_REAL = 2
integer(b2o_int), parameter :: ODB_STRING = 3
integer(b2o_int), parameter :: ODB_BITFIELD = 4
integer(b2o_int), parameter :: ODB_DOUBLE = 5

real(b2o_double), parameter :: BUFR_MISSING_REAL = 1.7e38_B2O_DOUBLE
real(b2o_double), parameter :: B2O_GRAVITY = 9.80665_B2O_DOUBLE
real(b2o_double), parameter :: ODB_MISSING_REAL = -2147483647
integer(b2o_int), parameter :: ODB_MISSING_INT = 2147483647

! For backward compatibility
real(b2o_double), parameter :: RVIND = BUFR_MISSING_REAL

integer(b2o_int), parameter :: B2O_DEBUG = 0
integer(b2o_int), parameter :: B2O_INFO = 1
integer(b2o_int), parameter :: B2O_WARNING = 2
integer(b2o_int), parameter :: B2O_ERROR = 3

integer(b2o_int), parameter :: B2O_SUCCESS = 0
integer(b2o_int), parameter :: B2O_END_OF_FILE = -1
integer(b2o_int), parameter :: B2O_IO_ERROR = -2
integer(b2o_int), parameter :: B2O_SKIP_MESSAGE = -3
integer(b2o_int), parameter :: B2O_UNSUPPORTED_SUBTYPE = -4
integer(b2o_int), parameter :: B2O_ASSERTION_ERROR = -5
integer(b2o_int), parameter :: B2O_DECODING_ERROR = -6
integer(b2o_int), parameter :: B2O_UNRECOGNIZED_TABLE = -7
integer(b2o_int), parameter :: B2O_INTERNAL_ERROR = -8
integer(b2o_int), parameter :: B2O_VALUE_ERROR = -9

integer(b2o_int), parameter :: B2O_KIND_UNKNOWN = 0
integer(b2o_int), parameter :: B2O_KIND_HEADER = 1
integer(b2o_int), parameter :: B2O_KIND_BODY = 2

integer(b2o_int), parameter :: B2O_MAX_KEY_LEN = 256

interface

subroutine b2o_log_proc(level, message, mpi_rank)
    implicit none
    integer(4), intent(in) :: level
    character(len=*), intent(in) :: message
    integer(4), intent(in) :: mpi_rank
end subroutine

subroutine b2o_c_log_proc(level, message)
    use, intrinsic :: iso_c_binding
    implicit none
    integer(c_int), value :: level
    character(kind=c_char), dimension(*) :: message
end subroutine

end interface

type b2o_context_t
    integer(b2o_int) :: odb_handle
    integer(b2o_int) :: pool_number
    integer(b2o_int) :: number_of_pools
    integer(b2o_int) :: log_level
    integer(b2o_int) :: mpi_rank = 0
    integer(b2o_int), pointer :: subsets_per_pool(:)
    character(len=1024) :: subsets_per_pool_file = ""
    logical :: is_inited = .false.
    logical :: is_default = .false.
    procedure(b2o_log_proc), pointer, nopass :: log_proc => null()
    procedure(b2o_c_log_proc), pointer, nopass :: c_log_proc => null()
end type

type b2o_options_t
    integer(b2o_int) :: thinning = 1
    real(b2o_double) :: position_error_tolerance = 0.1d0
    real(b2o_double) :: height_error_tolerance = 5.d0
    logical :: allsky = .false.
    logical :: verbose = .false.
    logical :: macc = .false.
    logical :: macc_206 = .false.
    character(len=512) :: code_mappings_file = ""
    character(len=512) :: schema_file = ""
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

contains

subroutine b2o_do_nothing
end subroutine

subroutine b2o_exit(code)

    integer, intent(in) :: code

    interface ! stdlib.h
        subroutine c_exit(code) bind (c, name="exit")
        use, intrinsic :: iso_c_binding
        integer(c_int), value :: code
        end subroutine
    end interface

#ifdef B2O_STANDALONE
    call c_exit(code)
#else
    call abor1("b2o_exit")
#endif

end subroutine

end module b2o_common
