module dbase_factory_mod
    use dbase_kinds_mod
    use dbase_mod
    use odb1_dbase_mod
!    use odb2_dbase_mod
    use ascii_dbase_mod
!    use netcdf_dbase_mod
!    use hdf_dbase_mod

    type dbase_factory
        private
            character(len=20)         :: factory_type               ! Descriptive name for database
            class(dbase), pointer     :: dbase_type                 ! The pointer to the dbase object that gets created
        contains
            procedure                 :: init
            procedure                 :: create_dbase
            procedure                 :: final
    end type dbase_factory

contains

    subroutine init(this, string)
        implicit none
        class(dbase_factory), intent(inout) :: this
        character(len=*), intent(in)        :: string

        this%factory_type = trim(string)
        this%dbase_type => null()
    end subroutine init

    function create_dbase(this,nproc,procid)  result(ptr)
        implicit none
        class(dbase_factory), intent(inout)         :: this
        integer(kind=jpin), intent(in), optional    :: nproc
        integer(kind=jpin), intent(in), optional    :: procid
        class(dbase), pointer :: ptr

        if(trim(this%factory_type) == "odb1") then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
            allocate(odb1_dbase :: this%dbase_type)
            ptr => this%dbase_type
!        elseif(trim(this%factory_type) == "odb2") then
!            if(associated(this%dbase_type))   deallocate(this%dbase_type)
!            allocate(odb2_dbase :: this%dbase_type)
!            ptr => this%dbase_type
        elseif((trim(this%factory_type) == "ascii").or.(trim(this%factory_type) == "txt")) then
            if(associated(this%dbase_type))   deallocate(this%dbase_type)
            allocate(ascii_dbase :: this%dbase_type)
            ptr => this%dbase_type
!        elseif((trim(this%factory_type) == "netcdf").or.(trim(this%factory_type) == "nc")) then
!            if(associated(this%dbase_type))   deallocate(this%dbase_type)
!            allocate(netcdf_dbase :: this%dbase_type)
!            ptr => this%dbase_type
!        elseif((trim(this%factory_type) == "hdf").or.(trim(this%factory_type) == "hdf5").or.(trim(this%factory_type) == "h5")) then
!            if(associated(this%dbase_type))   deallocate(this%dbase_type)
!            allocate(hdf_dbase :: this%dbase_type)
!            ptr => this%dbase_type
        endif

        ! Store MPI processor info for this dbase object
        if(present(nproc))  ptr%nproc = nproc
        if(present(procid)) ptr%procid = procid

    end function create_dbase

    subroutine final(this)
        implicit none
        class(dbase_factory), intent(inout) :: this
        deallocate(this%dbase_type)          !! Free the memory
        nullify(this%dbase_type)
    end subroutine final


end module dbase_factory_mod
