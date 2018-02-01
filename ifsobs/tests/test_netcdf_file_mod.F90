program main
    use dbase_kinds_mod
    use data_container_mod
    use netcdf_file_mod
    use ifsobs_abort_mod
    use utilities_mod, only : float_equal

    implicit none

    character(len=strlen)              :: filename
    integer(kind=jpin)                 :: rc
    type(netcdf_file)                  :: myfile
    type(data_container)               :: out_data
    logical                            :: error
    logical                            :: found
    logical, allocatable               :: found_vars(:)
    character(len=strlen), allocatable :: varnames(:)
    type(data_container), allocatable  :: data_arr(:)

    write(0,*) 'Starting : Unit tests for netcdf_file_mod'

    ! Pick up input file name from user supplied argument
    call get_command_argument(1, filename)


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %open 
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    write(0,*) '   Testing %open() with filename: ',trim(filename)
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
    ! Test %get for netcdf variables
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get integer 1d variable
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("idx",out_data)
    
    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_integer).or.(out_data%is_real).or.(out_data%is_string)) error = .true.
    
    if(error)then
        write(0,*) 'Test FAIL: %get for integer variable "idx" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                 error = .true.
    if(out_data%sizes(1) /= 3)              error = .true.
    if(size(out_data%data_i1d,dim=1) /= 3)  error = .true.
    if(out_data%data_i1d(1) /= 5)           error = .true.
    if(out_data%data_i1d(2) /= 4)           error = .true.
    if(out_data%data_i1d(3) /= 3)           error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for integer variable "idx" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_i1d = ',out_data%data_i1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve integer variable : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_i1d(:)
 
    call out_data%final()

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get float 1d variable
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("lat",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for float variable "lat" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                 error = .true.
    if(out_data%sizes(1) /= 5)              error = .true.
    if(size(out_data%data_r1d,dim=1) /= 5)  error = .true.
    if(.not.float_equal(out_data%data_r1d(1),0.2_jprl))          error = .true.
    if(.not.float_equal(out_data%data_r1d(2),10.1_jprl))         error = .true.
    if(.not.float_equal(out_data%data_r1d(3),20.6_jprl))         error = .true.
    if(.not.float_equal(out_data%data_r1d(4),30.3_jprl))         error = .true.
    if(.not.float_equal(out_data%data_r1d(5),40.4_jprl))         error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for float variable "lat" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_r1d = ',out_data%data_r1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve float variable : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_r1d(:)

    call out_data%final()


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    ! Test %get character 1d variable
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("time",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_string).or.(out_data%is_integer).or.(out_data%is_real)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for character variable "time" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                 error = .true.
    if(out_data%sizes(1) /= 3)              error = .true.
    if(size(out_data%data_s1d,dim=1) /= 3)  error = .true.
    if(trim(out_data%data_s1d(1)) /= "2015-02-01")    error = .true.
    if(trim(out_data%data_s1d(2)) /= "2015-04-01")    error = .true.
    if(trim(out_data%data_s1d(3)) /= "2015-06-15")    error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for character variable "time" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_s1d = ',trim(out_data%data_s1d(1))
        write(0,*) '                     ',trim(out_data%data_s1d(2))
        write(0,*) '                     ',trim(out_data%data_s1d(3))
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve character variable : ',trim(out_data%name)
    write(0,*) '              data = ',trim(out_data%data_s1d(1))
    write(0,*) '                     ',trim(out_data%data_s1d(2))
    write(0,*) '                     ',trim(out_data%data_s1d(3))

    call out_data%final()


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get float 2d variable
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("temp",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for 2d float variable "temp" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 2)                 error = .true.
    if(out_data%sizes(1) /= 5)              error = .true.
    if(out_data%sizes(2) /= 3)              error = .true.
    if(size(out_data%data_r2d,dim=1) /= 5)  error = .true.
    if(size(out_data%data_r2d,dim=2) /= 3)  error = .true.

    if(.not.float_equal(out_data%data_r2d(1,1),-1.2_jprl))          error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for 2d float variable "temp" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_r2d = ',out_data%data_r2d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve 2d float variable : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_r2d(:,:)

    call out_data%final()

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get_vars()
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    allocate(found_vars(3))
    found_vars(:) = .false.

    allocate(varnames(3))
    varnames(1) = "time"
    varnames(2) = "temp"
    varnames(3) = "lat"

    found_vars = myfile%get_vars(varnames,data_arr)

    ! Check the data is as expected
    if(.not.all(found_vars))                   error = .true.
    if(data_arr(1)%name /= "time")             error = .true.
    if(data_arr(2)%name /= "temp")             error = .true.
    if(data_arr(3)%name /= "lat")              error = .true.
    if(size(data_arr(2)%data_r2d,dim=1) /= 5)  error = .true.
    if(size(data_arr(2)%data_r2d,dim=2) /= 3)  error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get_vars()  - returned data not as expected.'
        write(0,*) '        data_arr(2)%data_r2d(:,:) : ', data_arr(2)%data_r2d(:,:)
        call ifsobs_abort()
    endif
    write(0,*) '      PASSED: successfully used get_vars() to access multiple variables from : ',trim(myfile%filename)

    ! Tidy up
    call data_arr(1)%final()
    call data_arr(2)%final()
    call data_arr(3)%final()
    deallocate(data_arr)
    deallocate(varnames)
    deallocate(found_vars)


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for netcdf attributes
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for integer attribute
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("lat:myint_att",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_integer).or.(out_data%is_real).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for integer attribute "lat:myint_att" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                 error = .true.
    if(out_data%sizes(1) /= 1)              error = .true.
    if(size(out_data%data_i1d,dim=1) /= 1)  error = .true.
    if(out_data%data_i1d(1) /= 3)           error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for integer attribute "lat:myint_att" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_i1d = ',out_data%data_i1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve integer attribute : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_i1d(:)

    call out_data%final()


    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for float attribute
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("lat:myfloat_att",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for float attribute "lat:myfloat_att" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                               error = .true.
    if(out_data%sizes(1) /= 1)                            error = .true.
    if(size(out_data%data_r1d,dim=1) /= 1)                error = .true.
    if(.not.float_equal(out_data%data_r1d(1),2.1_jprl))   error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for float attribute "lat:myfloat_att" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_r1d = ',out_data%data_r1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve float attribute : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_r1d(:)

    call out_data%final()



    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for character attribute
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("lat:units",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_string).or.(out_data%is_integer).or.(out_data%is_real)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for character attribute "lat:units" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                               error = .true.
    if(out_data%sizes(1) /= 1)                            error = .true.
    if(size(out_data%data_s1d,dim=1) /= 1)                error = .true.
    if(trim(out_data%data_s1d(1)) /= "degrees_north")     error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for character attribute "lat:units" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_s1d = ',trim(out_data%data_s1d(1))
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve character attribute : ',trim(out_data%name)
    write(0,*) '               data: ',trim(out_data%data_s1d(1))

    call out_data%final()



    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for global attribute
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get(":a_global_att",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_integer).or.(out_data%is_real).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for global attribute ":a_global_att" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve global attribute : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_i1d(1)

    call out_data%final()

end program
