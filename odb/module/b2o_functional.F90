!> @author Tomas Kral
!> @date 2016

module b2o_functional

    use b2o_common, only : b2o_int, b2o_double

    implicit none

    interface b2o_compose
        module procedure compose_filter2, compose_filter3, compose_filter4
        module procedure compose_mapcat_partition_by
    end interface

    interface b2o_partition_by
        module procedure partition_by, partial_partition_by
    end interface

    interface b2o_mapcat
        module procedure mapcat, partial_mapcat
    end interface

    private

    public :: b2o_compose
    public :: b2o_partition_by
    public :: b2o_mapcat

    interface

    function filter_f(array, unpacked_mask) result(mask)
        use b2o_common
        real(b2o_double), intent(in) :: array(:)
        logical, intent(in) :: unpacked_mask(:)
        logical, dimension(size(array)) :: mask
    end function

    function transform_f(x)
        use b2o_common
        real(b2o_double), intent(in) :: x
        real(b2o_double) :: transform_f
    end function

    function filter_range_f(subarray, a, b) result(submask)
        use b2o_common
        integer(b2o_int), intent(in) :: a, b
        real(b2o_double), intent(in), dimension(b-a+1) :: subarray
        logical, dimension(size(subarray)) :: submask
    end function

    end interface

    type partial_partition_by_t
        private
        procedure(transform_f), pointer, nopass :: f => null()
    end type

    type partial_mapcat_t
        private
        procedure(filter_range_f), pointer, nopass :: f => null()
    end type

contains

function compose_filter2(g, f, array) result(composed_mask)

    procedure(filter_f) :: g, f
    real(b2o_double), intent(in) :: array(:)
    logical, dimension(size(array)) :: composed_mask

    composed_mask = bind(g, array, f(array, spread(.true., 1, size(array))))

end function

function compose_filter3(h, g, f, array) result(composed_mask)

    procedure(filter_f) :: h, g, f
    real(b2o_double), intent(in) :: array(:)
    logical, dimension(size(array)) :: composed_mask

    composed_mask = bind(h, array, compose_filter2(g, f, array))

end function

function compose_filter4(p, h, g, f, array) result(composed_mask)

    procedure(filter_f) :: p, h, g, f
    real(b2o_double), intent(in) :: array(:)
    logical, dimension(size(array)) :: composed_mask

    composed_mask = bind(p, array, compose_filter3(h, g, f, array))

end function

function bind(f, array, mask) result(unpacked_mask)

    procedure(filter_f) :: f
    real(b2o_double), intent(in) :: array(:)
    logical, intent(in), dimension(size(array)) :: mask
    logical, dimension(size(array)) :: unpacked_mask

    unpacked_mask = unpack(f(pack(array, mask), mask), mask, spread(.false., 1, size(mask)))

end function

function partition_by(f, array) result(partition_mask)

    procedure(transform_f) :: f
    real(b2o_double), intent(in) :: array(:)
    logical, dimension(size(array)) :: partition_mask
    real(b2o_double) :: last
    integer :: i

    if (size(array) == 0) return

    last = f(array(1))
    partition_mask(1) = .true.

    do i = 2, size(array)
        if (f(array(i)) /= last) then
            last = array(i)
            partition_mask(i) = .true.
        else
            partition_mask(i) = .false.
        end if
    end do

end function

type(partial_partition_by_t) function partial_partition_by(f)

    procedure(transform_f) :: f
    partial_partition_by%f => f

end function

function mapcat(f, array, partition_mask) result(mask)

    procedure(filter_range_f) :: f
    real(b2o_double), intent(in) :: array(:)
    logical, intent(in), dimension(size(array)) :: partition_mask
    logical, dimension(size(array)) :: mask
    integer(b2o_int) :: a, b

    a = 1
    b = 1

    do while (a <= size(array))

        do while (b < size(array))
            if (partition_mask(b+1)) exit
            b = b + 1
        end do

        mask(a:b) = f(array(a:b), a, b)

        a = b + 1
        b = a

    end do

end function

type(partial_mapcat_t) function partial_mapcat(f)

    procedure(filter_range_f) :: f
    partial_mapcat%f => f

end function

function compose_mapcat_partition_by(m, p, array) result(composed_mask)

    type(partial_mapcat_t), intent(in) :: m
    type(partial_partition_by_t), intent(in) :: p
    real(b2o_double), intent(in) :: array(:)
    logical, dimension(size(array)) :: composed_mask

    composed_mask = mapcat(m%f, array, partition_by(p%f, array))

end function

end module b2o_functional
