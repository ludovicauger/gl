program main
    use dbase_kinds_mod
    use data_container_mod
    use bufr_file_mod

    implicit none

    character(len=strlen)               :: filename
    integer(kind=jpin)                  :: rc
    type(bufr_file)                     :: myfile
    type(data_container)                :: out_data
    logical                             :: error
    logical                             :: found
    logical, allocatable                :: found_vars(:)
    character(len=strlen), allocatable  :: varnames(:)
    type(data_container), allocatable   :: out_data_arr(:)

    write(0,*) 'Starting : Unit tests for bufr_file_mod'

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! First test with a multi-message BUFR file
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %open 
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    filename = "synop_multi.bufr"

    write(0,*) '   Testing with multi-message BUFR file: ',trim(filename)
    rc = myfile%open(trim(filename))

    if(rc /= 0) then
        write(0,*) 'Test FAIL: %open had a non-zero return code.'
        write(0,*) '    rc = ',rc
        call ifsobs_abort()
    endif

    if(trim(myfile%filename) /= trim(filename))then
        write(0,*) 'Test FAIL: Something went wrong with %open'
        write(0,*) '   Expected myfile%filename == ',trim(filename)
        write(0,*) '   But instead have the following : ',trim(myfile%filename)
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully opened netcdf file : ',trim(myfile%filename)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for bufr elements
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    error = .false.
    found = .false.
    found = myfile%get("airTemperatureAt2M",out_data)
    
    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.
    
    if(error)then
        write(0,*) 'Test FAIL: %get for bufr element "airTemperatureAt2M" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                 error = .true.
    if(out_data%sizes(1) /= 3)              error = .true.
    if(size(out_data%data_r1d,dim=1) /= 3)  error = .true.
    if(.not.float_equal(out_data%data_r1d(1),274.5_jprl)) error = .true.
    if(.not.float_equal(out_data%data_r1d(2),268.4_jprl)) error = .true.
    if(.not.float_equal(out_data%data_r1d(3),268.5_jprl)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for bufr element "airTemperatureAt2M" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_r1d = ',out_data%data_r1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve bufr element : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_r1d(:)
 
    call out_data%final()
    rc = myfile%close()

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get_vars() for bufr elements
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    rc = myfile%open(trim(filename))
    
    allocate(found_vars(3))
    found_vars(:) = .false.

    allocate(varnames(3))
    varnames(1) = "latitude"
    varnames(2) = "longitude"
    varnames(3) = "airTemperatureAt2M"

    found_vars = myfile%get_vars(varnames,out_data_arr)

    ! Check everything is as expected
    if(.not.all(found_vars))                         error = .true.
    if(.not.allocated(out_data_arr))                 error = .true.
    if(size(out_data_arr,dim=1) /= 3)                error = .true.
    if(out_data_arr(1)%name /= "latitude")           error = .true.
    if(out_data_arr(2)%name /= "longitude")          error = .true.
    if(out_data_arr(3)%name /= "airTemperatureAt2M") error = .true.

    if(.not.float_equal(out_data_arr(1)%data_r1d(1),70.93_jprl)) error = .true.
    if(.not.float_equal(out_data_arr(1)%data_r1d(3),78.92_jprl)) error = .true.        
    if(.not.float_equal(out_data_arr(1)%data_r1d(2),-8.67_jprl)) error = .true.        
    if(.not.float_equal(out_data_arr(1)%data_r1d(3),274.5_jprl)) error = .true.

    if(trim(myfile%filename) /= trim(filename))then
        write(0,*) 'Test FAIL: Something went wrong with %get_vars()'
        write(0,*) "       out_data_arr(1)%data_r1d(:) : ",out_data_arr(1)%data_r1d(:)
        write(0,*) "       out_data_arr(2)%data_r1d(:) : ",out_data_arr(2)%data_r1d(:)
        write(0,*) "       out_data_arr(3)%data_r1d(:) : ",out_data_arr(3)%data_r1d(:)
        call ifsobs_abort()
    endif
    write(0,*) '      PASSED: successfully used get_vars() to access multiple variables from : ',trim(myfile%filename)
 
    deallocate(found_vars)
    deallocate(varnames)
    call out_data_arr(1)%final()
    call out_data_arr(2)%final()
    call out_data_arr(3)%final()
    deallocate(out_data_arr)

    rc = myfile%close()

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! First test with a multi-subset BUFR file
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    filename = "synop_multi_subset.bufr"

    write(0,*) '   Testing with multi-subset BUFR file: ',trim(filename)
    rc = myfile%open(trim(filename))

    if(rc /= 0) then
        write(0,*) 'Test FAIL: %open had a non-zero return code.'
        write(0,*) '    rc = ',rc
        call ifsobs_abort()
    endif

    if(trim(myfile%filename) /= trim(filename))then
        write(0,*) 'Test FAIL: Something went wrong with %open'
        write(0,*) '   Expected myfile%filename == ',trim(filename)
        write(0,*) '   But instead have the following : ',trim(myfile%filename)
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully opened netcdf file : ',trim(myfile%filename)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for bufr elements
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    error = .false.
    found = .false.
    found = myfile%get("latitude",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for bufr element "latitude" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                  error = .true.
    if(out_data%sizes(1) /= 12)              error = .true.
    if(size(out_data%data_r1d,dim=1) /= 12)  error = .true.
    if(.not.float_equal(out_data%data_r1d(1),69.6523_jprl)) error = .true.
    if(.not.float_equal(out_data%data_r1d(2),69.4552_jprl)) error = .true.
    if(.not.float_equal(out_data%data_r1d(3),63.4882_jprl)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for bufr element "latitude" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_r1d = ',out_data%data_r1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve bufr element : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_r1d(:)

    call out_data%final()

    rc = myfile%close()

contains

    function float_equal(val1,val2) result(equal)
        ! Floating point value comparison function
        !  returns True if the values are close to each other
        implicit none
        real(kind=jprl)         :: val1
        real(kind=jprl)         :: val2
        logical                 :: equal
        real(kind=jprl)         :: tolerance = 0.01

        equal = .false.

        equal = (abs(val1-val2) < tolerance)

    end function float_equal

end program
