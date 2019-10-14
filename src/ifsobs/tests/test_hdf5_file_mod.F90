program main
    use dbase_kinds_mod
    use data_container_mod
    use hdf5_file_mod
    use ifsobs_abort_mod
    use utilities_mod, only : float_equal

    implicit none

    character(len=strlen)              :: filename
    integer(kind=jpin)                 :: rc
    type(hdf5_file)                     :: myfile
    type(data_container)               :: out_data
    logical                            :: error
    logical                            :: found
    logical, allocatable               :: found_vars(:)
    character(len=strlen), allocatable :: varnames(:)
    type(data_container), allocatable  :: data_arr(:)

    write(0,*) 'Starting : Unit tests for hdf5_file_mod'

    filename = "test_hdf5_file_mod_sample.h5"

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

    write(0,*) '      PASSED: successfully opened hdf file : ',trim(myfile%filename)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for hdf variables
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get integer 1d variable
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("/IntArr1D",out_data)
    
    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_integer).or.(out_data%is_real).or.(out_data%is_string)) error = .true.
    
    if(error)then
        write(0,*) 'Test FAIL: %get for integer variable "/seqno@hdr" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                 error = .true.
    if(out_data%sizes(1) /= 5)              error = .true.
    if(size(out_data%data_i1d,dim=1) /= 5)  error = .true.
    if(out_data%data_i1d(1) /= 0)           error = .true.
    if(out_data%data_i1d(2) /= 10)          error = .true.
    if(out_data%data_i1d(3) /= 20)          error = .true.
    if(out_data%data_i1d(4) /= 30)          error = .true.
    if(out_data%data_i1d(5) /= 40)          error = .true.


    if(error)then
        write(0,*) 'Test FAIL: %get for integer variable "/seqno@hdr" - returned data not as expected.'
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
    found = myfile%get("/FloatArr1D",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for float variable "/lat@hdr" had a problem'
        write(0,*) '    found : ',found
        write(0,*) '    out_data%is_integer : ',out_data%is_integer
        write(0,*) '    out_data%is_real    : ',out_data%is_real
        write(0,*) '    out_data%is_string  : ',out_data%is_string
        call ifsobs_abort()
    endif

    ! Check the data is as expected
    if(out_data%ndims /= 1)                                      error = .true.
    if(out_data%sizes(1) /= 5)                                   error = .true.
    if(size(out_data%data_r1d,dim=1) /= 5)                       error = .true.
    if(.not.float_equal(out_data%data_r1d(1),0.1_jprl))          error = .true.
    if(.not.float_equal(out_data%data_r1d(2),10.1_jprl))         error = .true.
    if(.not.float_equal(out_data%data_r1d(3),20.1_jprl))         error = .true.
    if(.not.float_equal(out_data%data_r1d(4),30.1_jprl))         error = .true.
    if(.not.float_equal(out_data%data_r1d(5),40.1_jprl))         error = .true.


    if(error)then
        write(0,*) 'Test FAIL: %get for float variable "/lat@hdr" - returned data not as expected.'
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
    found = myfile%get("/FixedStrArr",out_data)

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
    if(out_data%sizes(1) /= 5)              error = .true.
    if(size(out_data%data_s1d,dim=1) /= 5)  error = .true.
    if(trim(out_data%data_s1d(1)) /= "abcdefgh")    error = .true.
    if(trim(out_data%data_s1d(2)) /= "ijklmnop")    error = .true.
    if(trim(out_data%data_s1d(3)) /= "qrstuvwx")    error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for character variable "/FixedStrArr" - returned data not as expected.'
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
    found = myfile%get("2D/FloatArr2D",out_data)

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
    if(out_data%sizes(2) /= 6)              error = .true.
    if(size(out_data%data_r2d,dim=1) /= 5)  error = .true.
    if(size(out_data%data_r2d,dim=2) /= 6)  error = .true.

    if(.not.float_equal(out_data%data_r2d(1,1),0.1_jprl))          error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for 2d float variable "temp" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_r1d = ',out_data%data_r2d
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
    varnames(1) = "/IntArr1D"
    varnames(2) = "/FloatArr1D"
    varnames(3) = "/2D/IntArr2D"

    found_vars = myfile%get_vars(varnames,data_arr)

    ! Check the data is as expected
    if(.not.all(found_vars))                   error = .true.
    if(data_arr(1)%name /= "/IntArr1D")       error = .true.
    if(data_arr(2)%name /= "/FloatArr1D")         error = .true.
    if(data_arr(3)%name /= "/2D/IntArr2D")   error = .true.
    if(size(data_arr(1)%data_i1d,dim=1) /= 5)  error = .true.
    if(size(data_arr(2)%data_r1d,dim=1) /= 5)  error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get_vars()  - returned data not as expected.'
        write(0,*) '        data_arr(2)%data_r1d(:) : ', data_arr(2)%data_r1d(:)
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
    ! Test %get for hdf attributes
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for integer attribute
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("/IntArr1D:myattr",out_data)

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
        write(0,*) 'Test FAIL: %get for integer attribute "/IntArr1D:myattr" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_i1d = ',out_data%data_i1d
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve integer attribute : ',trim(out_data%name)
    write(0,*) '               data: ',out_data%data_i1d(:)

    call out_data%final()

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! Test %get for float attribute (and attribute tied to a group, rather than a dataset)
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("/:myfloatattr",out_data)

    ! Check for unexpected output
    if(.not.found) error = .true.
    if((.not.out_data%is_real).or.(out_data%is_integer).or.(out_data%is_string)) error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for float attribute "/:myfloatattr" had a problem'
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
    if(.not.float_equal(out_data%data_r1d(1),32.55_jprl)) error = .true.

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
    ! Test %get for fixed length string attribute
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    error = .false.
    found = .false.
    found = myfile%get("/:fixedStrAttr",out_data)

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
    if(out_data%ndims /= 1)                                                           error = .true.
    if(out_data%sizes(1) /= 1)                                                        error = .true.
    if(size(out_data%data_s1d,dim=1) /= 1)                                            error = .true.
    if(trim(out_data%data_s1d(1)) /= "Hello This Is A Fixed Length String Attribute") error = .true.

    if(error)then
        write(0,*) 'Test FAIL: %get for character attribute "/:mystrattr" - returned data not as expected.'
        write(0,*) ' out_data%ndims = ',out_data%ndims
        write(0,*) ' out_data%sizes = ',out_data%sizes
        write(0,*) ' out_data%data_s1d = ',trim(out_data%data_s1d(1))
        call ifsobs_abort()
    endif

    write(0,*) '      PASSED: successfully used %get to retrieve character attribute : ',trim(out_data%name)
    write(0,*) '               data: ',trim(out_data%data_s1d(1))

    call out_data%final()

end program
