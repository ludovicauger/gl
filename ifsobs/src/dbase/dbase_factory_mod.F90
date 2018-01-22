module dbase_factory_mod
    use dbase_kinds_mod
    use dbase_mod
    use ifsobs_abort_mod
    use ascii_dbase_mod
    use ifsobs_dbase_mod
#ifdef HAVE_ODB1
    use odb1_dbase_mod
#endif
#ifdef HAVE_ODB2
    use odb2_dbase_mod
    use odbserver_dbase_mod
#endif
#ifdef HAVE_NETCDF
    use netcdf_dbase_mod
#endif
#ifdef HAVE_HDF5
    use hdf_dbase_mod
#endif

    type dbase_factory
        !! Database factory: used to instantiate dbase class objects.
            character(len=20), private         :: factory_type               !! Descriptive name for database
            class(dbase), pointer, private     :: dbase_type                 !! The dbase object that gets created
        contains
            procedure                          :: init
            procedure                          :: create_dbase
            procedure                          :: final
    end type dbase_factory

contains

    subroutine init(this, string)
        !! Initialize the dbase_factory. Tells it to produce objects of the type specified by the input string.
        !! Example:
        !!    call my_factory%init("odb1")
        !!       ! The next time my_factory%create_dbase is called, it will produce an odb1_dbase object.
        implicit none
        class(dbase_factory), intent(inout) :: this
        character(len=*), intent(in)        :: string   !! String describing type of dbase that this factory produces ("odb1","odb2","netcdf" etc) 

        this%factory_type = trim(string)
        this%dbase_type => null()
    end subroutine init

    function create_dbase(this,nproc,procid)  result(ptr)
        !! Returns a pointer (class(dbase)) to a newly created database object of the type previously specified during %init().
        !!
        !! Example:
        !!   class(dbase),pointer   :: mydbase
        !!   call my_factory%init("odb1")
        !!   mydbase => my_factory%create_dbase()
        !!    ! mydbase now points to an odb1_dbase object (stored within the factory)
        !!
        !!  Note: if nproc or procid optional arguements are provided it creates a parallel/pooled database object.
        !!
        implicit none
        class(dbase_factory), intent(inout)         :: this
        integer(kind=jpin), intent(in), optional    :: nproc   !! Number of parallel processes
        integer(kind=jpin), intent(in), optional    :: procid  !! Id of this parallel process
        class(dbase), pointer                       :: ptr     !! Pointer to newly created dbase object

        if(trim(this%factory_type) == "odb1") then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
#ifdef HAVE_ODB1          
            allocate(odb1_dbase :: this%dbase_type)
            ptr => this%dbase_type
#else
            write(0,*) 'Error : dbase_factory_mod % create_dbase '
            write(0,*) '        Trying to create an ',trim(this%factory_type), ' dbase'
            write(0,*) '        However, the ',trim(this%factory_type),' library was not included in this installation of ifsobs'
            call ifsobs_abort()
#endif
        elseif(trim(this%factory_type) == "odb2") then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
#ifdef HAVE_ODB2          
            allocate(odb2_dbase :: this%dbase_type)
            ptr => this%dbase_type
#else
            write(0,*) 'Error : dbase_factory_mod % create_dbase '
            write(0,*) '        Trying to create an ',trim(this%factory_type), ' dbase'
            write(0,*) '        However, the ',trim(this%factory_type),' library was not included in this installation of ifsobs'
            call ifsobs_abort()
#endif
        elseif(trim(this%factory_type) == "odbserver") then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
#ifdef HAVE_ODB2          
            allocate(odbserver_dbase :: this%dbase_type)
            ptr => this%dbase_type
#else
            write(0,*) 'Error : dbase_factory_mod % create_dbase '
            write(0,*) '        Trying to create an ',trim(this%factory_type), ' dbase'
            write(0,*) '        However, the odb_api library was not included in this installation of ifsobs'
            call ifsobs_abort()
#endif
        elseif((trim(this%factory_type) == "ascii").or.(trim(this%factory_type) == "txt")) then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
            allocate(ascii_dbase :: this%dbase_type)
            ptr => this%dbase_type

        elseif((trim(this%factory_type) == "ifsobs").or.(trim(this%factory_type) == "iobs")) then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
            allocate(ifsobs_dbase :: this%dbase_type)
            ptr => this%dbase_type

        elseif((trim(this%factory_type) == "netcdf").or.(trim(this%factory_type) == "nc")) then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
#ifdef HAVE_NETCDF          
            allocate(netcdf_dbase :: this%dbase_type)
            ptr => this%dbase_type
#else
            write(0,*) 'Error : dbase_factory_mod % create_dbase '
            write(0,*) '        Trying to create an ',trim(this%factory_type), ' dbase'
            write(0,*) '        However, the ',trim(this%factory_type),' library was not included in this installation of ifsobs'
            call ifsobs_abort()
#endif
        elseif((trim(this%factory_type) == "hdf").or.(trim(this%factory_type) == "hdf5").or.(trim(this%factory_type) == "h5")) then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
#ifdef HAVE_HDF5
            allocate(hdf_dbase :: this%dbase_type)
            ptr => this%dbase_type
#else
            write(0,*) 'Error : dbase_factory_mod % create_dbase '
            write(0,*) '        Trying to create an ',trim(this%factory_type), ' dbase'
            write(0,*) '        However, the ',trim(this%factory_type),' library was not included in this installation of ifsobs'
            call ifsobs_abort()
#endif
        endif

        ! Store MPI processor info for this dbase object
        if(present(nproc))  ptr%nproc = nproc
        if(present(procid)) ptr%procid = procid

    end function create_dbase

    subroutine final(this)
        !! Destructor: frees up memory used by this dbase_factory.
        !! Example:
        !!    call my_factory%final()
        implicit none
        class(dbase_factory), intent(inout) :: this
        deallocate(this%dbase_type)          ! Free the memory
        nullify(this%dbase_type)
    end subroutine final


end module dbase_factory_mod
