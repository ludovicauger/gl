module dbase_kinds_mod

    integer, parameter, public              :: jpin = selected_int_kind(9)
    integer, parameter, public              :: jprl = selected_real_kind(13,300)
    integer, parameter, public              :: jprk = selected_real_kind(6,37)

    integer(kind=jpin), parameter, public   :: strlen = 255
    integer(kind=jpin), parameter, public   :: short_strlen = 150
    integer(kind=jpin), parameter, public   :: long_strlen = 1000_jpin
    integer(kind=jpin), parameter, public   :: vlong_strlen = 10000_jpin

    integer(kind=jpin), parameter, public   :: ODB_TYPE_INT       = 1
    integer(kind=jpin), parameter, public   :: ODB_TYPE_REAL      = 2
    integer(kind=jpin), parameter, public   :: ODB_TYPE_DOUBLE    = 3
    integer(kind=jpin), parameter, public   :: ODB_TYPE_STR       = 4
    integer(kind=jpin), parameter, public   :: ODB_TYPE_YYYYMMDD  = 5
    integer(kind=jpin), parameter, public   :: ODB_TYPE_HHMMSS    = 6
    integer(kind=jpin), parameter, public   :: ODB_TYPE_BITFIELD  = 7
    integer(kind=jpin), parameter, public   :: ODB_TYPE_LINKOFF   = 8
    integer(kind=jpin), parameter, public   :: ODB_TYPE_LINKLEN   = 9

    real(kind=jprl), parameter, public      :: ODB_MDI            = -2147483647.0_jprl
    real(kind=jprl), parameter, public      :: ODB_REAL_MDI       = -2147483647.0_jprl
    real(kind=jprl), parameter, public      :: ODB_INT_MDI        = 2147483647_jprl
    integer(kind=jpin), parameter, public   :: INT_MDI            = 2147483647_jpin
    real(kind=jprl), parameter, public      :: ODB_LINKOFF_MDI    = -1
    real(kind=jprl), parameter, public      :: ODB_LINKLEN_MDI    = -1
    real(kind=jprl), parameter, public      :: ODB_BIT_MDI        = 0
    integer(kind=jpin), parameter, public   :: BIT_MDI            = 0

end module dbase_kinds_mod
