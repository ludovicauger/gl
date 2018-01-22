module map_dbase_mod
 use dbase_kinds_mod 
 use dbase_view_mod
 use ll_mod
 use ifsobs_abort_mod

 implicit none

 type dim_info
    character(len=1)    :: label    = ""
    integer(kind=jpin)  :: idi      = -1
    integer(kind=jpin)  :: dim_size = 0
    integer(kind=jpin)  :: icurrent = -1  ! stores current array index for this dimension (used while iterating through data)
 end type dim_info

contains

 subroutine dbase_map(mapping_filename,input_filenames,input_format,out_view)
    implicit none
    character(len=*), intent(in)                :: mapping_filename
    character(len=*), intent(in)                :: input_filenames(:)
    character(len=*), intent(in)                :: input_format
    type(dbase_view), intent(out)               :: out_view
    type(ll)                                    :: mappings_ll
    type(ll)                                    :: required_vars_ll
    type(ll)                                    :: vardata_ll
    type(ll)                                    :: dims_ll

    ! Parse mapping configuration file
    call parse_mapping_file(mapping_filename,mappings_ll,required_vars_ll,dims_ll)

    ! Extract required data from input data file
    call extract_data_from_input_file(input_filenames,input_format,required_vars_ll,vardata_ll)

    ! Create view from the data and the mappings
    call create_view(vardata_ll,mappings_ll,dims_ll,out_view)

    ! Tidy up
    call mappings_ll%destroy()
    call required_vars_ll%destroy()
    call vardata_ll%destroy()
    call dims_ll%destroy()

 end subroutine dbase_map

 subroutine create_view(vardata_ll,mappings_ll,dims_ll,view)
    use mappings_mod
    implicit none
    type(ll), intent(in)                :: vardata_ll
    type(ll), intent(in)                :: mappings_ll
    type(ll), intent(in)                :: dims_ll
    class(dbase_view), intent(out)      :: view
    type(dim_info), allocatable         :: global_dim_info(:)
    integer(kind=jpin)                  :: nreports
    integer(kind=jpin)                  :: ndatum

    write(0,*) 'Creating dbase_view'

    view%view_name = 'Mapped data'

    call set_view_colnames_and_coltypes(mappings_ll,view)

    ! Find nreports,ndatum,ndatum_rows and allocate view%data as required
    call find_data_dimensions(vardata_ll,mappings_ll,dims_ll,view,nreports,ndatum,global_dim_info)

    ! Fill the view with data from the variable arrays following the mapping rules
    call fill_view_data(vardata_ll,mappings_ll,view,global_dim_info,nreports,ndatum)

    if(allocated(global_dim_info)) deallocate(global_dim_info)

 end subroutine create_view

 subroutine fill_view_data(vardata_ll,mappings_ll,view,global_dim_info,nreports,ndatum)
    use mappings_mod
    implicit none
    type(ll), intent(in)                       :: vardata_ll
    type(ll), intent(in)                       :: mappings_ll
    type(dbase_view), intent(inout)            :: view
    type(dim_info), allocatable, intent(inout) :: global_dim_info(:)
    integer(kind=jpin), intent(in)             :: nreports
    integer(kind=jpin), intent(in)             :: ndatum
    integer(kind=jpin)                         :: icol,idatum
    integer(kind=jpin)                         :: ndatum_levels    
    type(ll_it)                                :: mappings_it
    type(ll_node), pointer                     :: this_node
    type(ll_it)                                :: cols_it
    type(ll_node), pointer                     :: col_mapping_node
    class(*), pointer                          :: poly_value
    type(ll)                                   :: mappings_this_datum

    write(0,*) 'Filling view with data'

    ! Iterate over datum rows   e.g. different observed variables at each pressure level
    idatum = 0
    ndatum_levels = mappings_ll%n

    mappings_it = mappings_ll%begin()
    do while(mappings_it%has_next())
        this_node => mappings_it%next()
        idatum = idatum + 1

        call this_node%get_generic(poly_value)
     
        select type(poly_value)
            type is (ll)
                mappings_this_datum = poly_value
            class default
                write(0,*) 'ERROR: Unexpected item type stored in mappings_ll list'
                write(0,*) '       Please check your code.'
                call ifsobs_abort()
        end select
        nullify(poly_value)        

        ! Loop over columns
        icol = 0
        cols_it = mappings_this_datum%begin()

        do while(cols_it%has_next())

            col_mapping_node => cols_it%next()
            icol = icol + 1
            call col_mapping_node%get_generic(poly_value)

            select type (poly_value)
                type is (autoinc_mapping)
                    call fill_view_autoinc(view,poly_value,nreports,ndatum,idatum,ndatum_levels,icol)
                type is (variable_mapping)
                    call fill_view_vardata(view,poly_value,vardata_ll,global_dim_info,nreports,ndatum,idatum,ndatum_levels,icol)
                type is (constant_mapping)
                    call fill_view_constant(view,poly_value,nreports,ndatum,idatum,ndatum_levels,icol)
                type is (function_mapping)
                    call fill_view_function(view,poly_value,vardata_ll,global_dim_info,nreports,ndatum,idatum,ndatum_levels,icol)
                class default
                   write(0,*) 'ERROR: Unexpected item type stored in mappings_ll list'
                   write(0,*) '       Please check your code.'
                   call ifsobs_abort()
            end select
        enddo

        call mappings_this_datum%destroy()
    enddo

 end subroutine fill_view_data

 subroutine fill_view_autoinc(view,this_mapping,nreports,ndatum,idatum_level,ndatum_levels,icol)
    use mappings_mod
    implicit none
    type(dbase_view), intent(inout)             :: view
    type(autoinc_mapping), intent(in)           :: this_mapping
    integer(kind=jpin), intent(in)              :: nreports
    integer(kind=jpin), intent(in)              :: ndatum
    integer(kind=jpin), intent(in)              :: idatum_level
    integer(kind=jpin), intent(in)              :: ndatum_levels
    integer(kind=jpin), intent(in)              :: icol
    integer(kind=jpin)                          :: idatum
    integer(kind=jpin)                          :: i,j
    integer(kind=jpin)                          :: irow
    
    irow = idatum_level
    idatum = 1
    do i=1,nreports
        do j=1,ndatum
    
            if(this_mapping%inc_by_report)then
                view%data(irow,icol) = i
            elseif(this_mapping%inc_by_row)then
                view%data(irow,icol) = idatum
            elseif(this_mapping%inc_by_datum)then
                view%data(irow,icol) = j
            endif

            irow = irow + ndatum_levels
            idatum = idatum + 1

        enddo
    enddo
   
 end subroutine fill_view_autoinc

 subroutine fill_view_constant(view,this_mapping,nreports,ndatum,idatum_level,ndatum_levels,icol)
    use mappings_mod
    implicit none
    type(dbase_view), intent(inout)             :: view
    type(constant_mapping), intent(in)          :: this_mapping
    integer(kind=jpin), intent(in)              :: nreports
    integer(kind=jpin), intent(in)              :: ndatum
    integer(kind=jpin), intent(in)              :: idatum_level
    integer(kind=jpin), intent(in)              :: ndatum_levels
    integer(kind=jpin), intent(in)              :: icol
    integer(kind=jpin)                          :: idatum
    integer(kind=jpin)                          :: i,j
    integer(kind=jpin)                          :: irow

    if(this_mapping%is_mdi) return

    irow = idatum_level
    idatum = 1
    do i=1,nreports
        do j=1,ndatum
            view%data(irow,icol) = this_mapping%value
            irow = irow + ndatum_levels
            idatum = idatum + 1
        enddo
    enddo

 end subroutine fill_view_constant

 subroutine fill_view_vardata(view,var_mapping,vardata_ll,global_dim_info,nreports,ndatum,idatum_level,ndatum_levels,icol)
    use mappings_mod
    use data_container_mod
    implicit none
    type(dbase_view), intent(inout)         :: view
    type(variable_mapping),intent(in)       :: var_mapping
    type(ll),intent(in)                        :: vardata_ll
    type(dim_info), allocatable, intent(inout) :: global_dim_info(:)
    integer(kind=jpin), intent(in)             :: nreports
    integer(kind=jpin), intent(in)             :: ndatum
    integer(kind=jpin), intent(in)             :: idatum_level
    integer(kind=jpin), intent(in)             :: ndatum_levels
    integer(kind=jpin), intent(in)             :: icol
    class(*),pointer                           :: this_dataset
    real(kind=jprl)                            :: value
    logical                                    :: value_set
    integer(kind=jpin)                         :: ireport
    integer(kind=jpin)                         :: idatum
    integer(kind=jpin)                         :: irow

    ! Find the required variable
    call vardata_ll%find_generic(trim(var_mapping%varname),this_dataset)

    irow = idatum_level
    do ireport=1,nreports
        do idatum=1,ndatum

            call increment_dim_indices(global_dim_info,ireport,idatum)

            value_set = .false.
       
            select type (this_dataset)
               type is (data_container)
                    value = extract_required_value(var_mapping,this_dataset,global_dim_info,ireport,idatum)
                    value_set = .true.
               class default
                   write(0,*) 'ERROR: Unexpected type found in vardata_ll linked list.'
                   write(0,*) '       Please check your code.'
                   call ifsobs_abort()
            end select
       
            if(value_set) view%data(irow,icol) = value
       
            irow = irow + ndatum_levels

        enddo
    enddo

 end subroutine fill_view_vardata

 subroutine increment_dim_indices(global_dim_info, ireport,idatum)
    ! Increments the indices associated with each dimension
    ! to be consistent with the supplied ireport and idatum.
    implicit none
    type(dim_info), allocatable, intent(inout)  :: global_dim_info(:)
    integer(kind=jpin), intent(in)              :: ireport
    integer(kind=jpin), intent(in)              :: idatum
    integer(kind=jpin)                          :: i_dim
    integer(kind=jpin)                          :: n_anon_so_far
    integer(kind=jpin)                          :: anon1_dimid
    integer(kind=jpin)                          :: icurrent_anon1
    integer(kind=jpin)                          :: size_anon1
    anon1_dimid    = -1
    n_anon_so_far  = 0

    do i_dim=1,size(global_dim_info,dim=1)
       if(global_dim_info(i_dim)%label == "r")then
          global_dim_info(i_dim)%icurrent = ireport

       elseif(global_dim_info(i_dim)%label == "d")then
          global_dim_info(i_dim)%icurrent = idatum

       elseif(global_dim_info(i_dim)%label == "c")then
          ! Do not change constant indices

       else       
          ! Collapse anonymous dimensions
          n_anon_so_far = n_anon_so_far + 1

          if(n_anon_so_far == 1)then
             anon1_dimid = i_dim
          elseif(n_anon_so_far == 2)then  
             icurrent_anon1 = floor(real(ireport-1)/real(global_dim_info(anon1_dimid)%dim_size))+1
             global_dim_info(i_dim)%icurrent       = icurrent_anon1
             size_anon1 = global_dim_info(anon1_dimid)%dim_size   
             global_dim_info(anon1_dimid)%icurrent = ireport - ((icurrent_anon1-1) * size_anon1)
          else
             write(0,*) "ERROR : map_dbase_mod % increment_dim_indices()"
             write(0,*) "        More than 2 anonymous dimensions are not supported."
             call ifsobs_abort()
          endif
       endif
    enddo

 end subroutine increment_dim_indices

 function extract_required_value(var_mapping,this_dataset,global_dim_info,ireport,idatum) result(value)
    use data_container_mod
    use mappings_mod
    type(variable_mapping), intent(in)          :: var_mapping
    type(data_container), intent(in)            :: this_dataset
    type(dim_info), allocatable, intent(in)     :: global_dim_info(:)
    integer(kind=jpin), intent(in)              :: ireport
    integer(kind=jpin), intent(in)              :: idatum
    integer(kind=jpin), allocatable             :: idx(:)
    integer(kind=jpin)                          :: i
    integer(kind=jpin)                          :: j
    real(kind=jprl)                             :: value

    value = ODB_MDI

    allocate(idx(var_mapping%ndims))
    idx(:) = -1

    do i=1,var_mapping%ndims
       ! TODO: consider using global_dim_info for finding all indices (remove ireport,idatum arguments)
       select case (var_mapping%dim_labels(i))
          case("r") 
             ! Set index of report dimension (if in this dataset)
             idx(i) = ireport
          case("d")
             ! Set index of datum dimension (if in this dataset)
             idx(i) = idatum
          case("c")
             ! Set index of constant dimensions (if in this dataset)
             idx(i) = var_mapping%const_dim_vals(i)
          case default
             ! Anonymous (collapsed dimensions)
             do j=1,size(global_dim_info,dim=1)
                if(global_dim_info(j)%label == var_mapping%dim_labels(i))then
                   idx(i) = global_dim_info(j)%icurrent
                endif
             enddo

       end select
    enddo


    select case (var_mapping%ndims)
       case (1)

           ! Extract the value (doing bounds check first)
           if((idx(1)>0).and.(idx(1)<=this_dataset%sizes(1)))then

              value = this_dataset%data_r1d(idx(1))

           else
              write(0,*) "ERROR : map_dbas_mod %extract_required_value()"
              write(0,*) "        Trying to read outside of dataset array bounds."
              write(0,*) "        Please check that your mapping file accurately describes the dataset dimensions." 
              write(0,*) "        Dataset : ",trim(var_mapping%varname)
              write(0,*) "        i = ",idx(1)
              write(0,*) "        dataset%sizes(1) = ",this_dataset%sizes(1)
              call ifsobs_abort() 
           endif

       case (2)

           ! Extract the value (doing bounds check first)
           if((idx(1)>0).and.(idx(1)<=this_dataset%sizes(1)).and. &
              (idx(2)>0).and.(idx(2)<=this_dataset%sizes(2)))then

              value = this_dataset%data_r2d(idx(1),idx(2))

           else
              write(0,*) "ERROR : map_dbas_mod %extract_required_value()"
              write(0,*) "        Trying to read outside of dataset array bounds."
              write(0,*) "        Please check that your mapping file accurately describes the dataset dimensions."
              write(0,*) "        Dataset : ",trim(var_mapping%varname)
              write(0,*) "        i = ",idx(1)
              write(0,*) "        j = ",idx(2)
              write(0,*) "        dataset%sizes(1) = ",this_dataset%sizes(1)
              write(0,*) "        dataset%sizes(2) = ",this_dataset%sizes(2)
              call ifsobs_abort()
           endif
 
       case (3)

           ! Extract the value (doing bounds check first)
           if((idx(1)>0).and.(idx(1)<=this_dataset%sizes(1)).and. &
              (idx(2)>0).and.(idx(2)<=this_dataset%sizes(2)).and. &
              (idx(3)>0).and.(idx(3)<=this_dataset%sizes(3)))then

              value = this_dataset%data_r3d(idx(1),idx(2),idx(3))

           else
              write(0,*) "ERROR : map_dbas_mod %extract_required_value()"
              write(0,*) "        Trying to read outside of dataset array bounds."
              write(0,*) "        Please check that your mapping file accurately describes the dataset dimensions."
              write(0,*) "        Dataset : ",trim(var_mapping%varname) 
              write(0,*) "        i = ",idx(1)
              write(0,*) "        j = ",idx(2)
              write(0,*) "        k = ",idx(3)
              write(0,*) "        dataset%sizes(1) = ",this_dataset%sizes(1)
              write(0,*) "        dataset%sizes(2) = ",this_dataset%sizes(2)
              write(0,*) "        dataset%sizes(3) = ",this_dataset%sizes(3)
              call ifsobs_abort()
           endif


       case default
           write(0,*) "ERROR : map_dbase_mod %extract_required_value()"
           write(0,*) "        Unsupported number of dimensions : ", var_mapping%ndims
           write(0,*) "        Dataset                          : ", trim(var_mapping%varname)
           call ifsobs_abort()
    end select

    deallocate(idx)

 end function extract_required_value

 subroutine fill_view_function(view,func_mapping,vardata_ll,global_dim_info,nreports,ndatum,idatum_level,ndatum_levels,icol)
    use mappings_mod
    use data_container_mod
    use mapping_aux_funcs
    implicit none
    type(dbase_view), intent(inout)         :: view
    type(function_mapping),intent(inout)    :: func_mapping
    type(ll),intent(in)                     :: vardata_ll
    type(dim_info), allocatable, intent(in) :: global_dim_info(:)
    integer(kind=jpin), intent(in)          :: nreports
    integer(kind=jpin), intent(in)          :: ndatum
    integer(kind=jpin), intent(in)          :: idatum_level
    integer(kind=jpin), intent(in)          :: ndatum_levels
    integer(kind=jpin), intent(in)          :: icol
    class(*),pointer                        :: this_dataset
    class(*),pointer                        :: this_argument_mapping
    real(kind=jprl)                         :: value
    logical                                 :: value_set
    integer(kind=jpin)                      :: i,j,k
    integer(kind=jpin)                      :: irow
    type(ll_it)                             :: it
    type(ll_node),pointer                   :: this_node
    integer(kind=jpin)                      :: n_var_args
    real(kind=jprl),allocatable             :: var_arg_vals(:)
    type(data_container),allocatable        :: datasets(:)
    type(variable_mapping),allocatable      :: var_mappings(:)

    ! Extract required variable datasets into an array
    n_var_args = 0
    it = func_mapping%function_arguments%begin()
    do while(it%has_next())
        this_node => it%next()
        call this_node%get_generic(this_argument_mapping)
        select type(this_argument_mapping)
            type is (variable_mapping)
                n_var_args = n_var_args + 1                
        end select 
    enddo
    allocate(var_arg_vals(n_var_args))
    allocate(datasets(n_var_args))
    allocate(var_mappings(n_var_args))

    ! Put the required variable datasets into an array
    i = 0
    it = func_mapping%function_arguments%begin()
    do while(it%has_next())
        this_node => it%next()
        call this_node%get_generic(this_argument_mapping)
        select type(this_argument_mapping)
            type is (variable_mapping)
                i = i + 1
                if(vardata_ll%has_key(trim(this_argument_mapping%varname)))then
                    call vardata_ll%find_generic(trim(this_argument_mapping%varname),this_dataset)
                    var_mappings(i) = this_argument_mapping
                else
                    write(0,*) 'ERROR : requested dataset is not available ; ',trim(this_argument_mapping%varname)
                    call vardata_ll%print()
                    call ifsobs_abort()
                endif

                select type (this_dataset)
                    type is (data_container)
                        datasets(i) = this_dataset
                    class default
                        write(0,*) 'ERROR: unexpected type in vardata_ll.'
                        write(0,*) '       Please check your code.'
                        call ifsobs_abort()
                end select
       end select
    enddo

    irow = idatum_level
    do i=1,nreports
        do j=1,ndatum

            var_arg_vals(:) = ODB_MDI
            value_set = .false.

            do k=1,n_var_args
                var_arg_vals(k) = extract_required_value(var_mappings(k),datasets(k),global_dim_info,i,j)
            enddo

            ! Call required function, passing in arguments
            !***************************************************************************
            ! Add user new defined function calls here
            !***************************************************************************
            !***************************************************************************
            !***************************************************************************
            select case(trim(func_mapping%function_name))
                case("test_double")
                    value = test_double(var_arg_vals)
                    value_set = .true.
                case("calc_date")
                    value = calc_date(var_arg_vals) 
                    value_set = .true.
                case("calc_time")
                    value = calc_time(var_arg_vals)
                    value_set = .true.
                case("calc_diff")
                    if(.not.any(var_arg_vals == ODB_MDI))then
                        value = calc_diff(var_arg_vals)
                        value_set = .true.
                    endif
                case("extract_hhmmss_gruan")
                    ! Hard-wired to get input string agrument; as string too long to fit in real
                    value = extract_hhmmss_gruan(datasets(1)%data_s1d(1))
                    value_set = .true.
                case("extract_yyyymmdd_gruan")
                    ! Hard-wired to get input string argument; as string too long to fit in real
                    value = extract_yyyymmdd_gruan(datasets(1)%data_s1d(1))
                    value_set = .true.
                case("mtg_proxy_date")
                    ! Hard-wired to get input string argument; as string too long to fit in real
                    value = mtg_proxy_date(datasets(1)%data_s1d(1))
                    value_set = .true.
                case("mtg_proxy_time")
                    ! Hard-wired to get input string argument; as string too long to fit in real
                    value = mtg_proxy_time(datasets(1)%data_s1d(1))
                    value_set = .true.
                case("mtg_extract_satid")
                    ! Hard-wired to get input string argument; as string too long to fit in real
                    value = mtg_extract_satid(datasets(1)%data_s1d(1))
                    value_set = .true.
                case default
                    write(0,*) 'ERROR: function not found : ',trim(func_mapping%function_name)
                    call ifsobs_abort()
            end select
            !***************************************************************************
            !***************************************************************************
            !***************************************************************************

            if(value_set) view%data(irow,icol) = value

            irow = irow + ndatum_levels

        enddo
    enddo

    deallocate(var_arg_vals)
    deallocate(datasets)
    deallocate(var_mappings)

    ! Tidy up
    call func_mapping%function_arguments%destroy()

 end subroutine fill_view_function

 subroutine find_data_dimensions(vardata_ll,mappings_ll,dims_ll,view,nreports,ndatum,global_dim_info)
    implicit none
    type(ll), intent(in)                     :: vardata_ll
    type(ll), intent(in)                     :: mappings_ll
    type(ll), intent(in)                     :: dims_ll
    type(dbase_view), intent(inout)          :: view
    integer(kind=jpin), intent(out)          :: nreports
    integer(kind=jpin), intent(out)          :: ndatum
    type(dim_info), allocatable, intent(out) :: global_dim_info(:)
    integer(kind=jpin)                       :: ndatum_rows

    ! Find info for all dimensions used in all datasets
    call find_dim_sizes(global_dim_info,dims_ll,vardata_ll,mappings_ll) 

    ! Find nreports (from data)
    nreports = find_nreports(global_dim_info)
    if(nreports == 0) nreports = 1

    ! Find ndatum (from data)
    ndatum = find_ndatum(global_dim_info)
    if(ndatum == 0) ndatum = 1

    ! Find ndatum_rows
    ndatum_rows = mappings_ll%n

    write(0,*) 'nreport     : ',nreports
    write(0,*) 'ndatum      : ',ndatum
    write(0,*) 'ndatum_rows : ',ndatum_rows

    view%nrows = ndatum*nreports*ndatum_rows
    write(0,*) 'nrows required : ',view%nrows

    ! Allocate the data array
    allocate(view%data(view%nrows,view%ncols))

    call view%fill_mdi()

 end subroutine find_data_dimensions

 subroutine find_dim_sizes(global_dim_info,dims_ll,vardata_ll,mappings_ll)
    use mappings_mod
    use data_container_mod
    implicit none
    type(dim_info), allocatable, intent(inout)    :: global_dim_info(:)
    type(ll), intent(in)                          :: dims_ll
    type(ll), intent(in)                          :: vardata_ll
    type(ll), intent(in)                          :: mappings_ll
    type(ll_it)                                   :: dims_it
    type(ll_node), pointer                        :: this_node
    integer(kind=jpin)                            :: i_dim
    integer(kind=jpin)                            :: i_size
    integer(kind=jpin)                            :: idx_dim ! the index of the required dimension within the dataset
    character(len=strlen)                         :: name_of_var_containing_dim

    allocate(global_dim_info(dims_ll%n))

    ! Fill in the dimension labels
    i_dim = 1
    dims_it = dims_ll%begin()
    do while(dims_it%has_next())
        this_node => dims_it%next()
        global_dim_info(i_dim)%label = trim(this_node%key)
        i_dim = i_dim + 1
    enddo

    ! Loop over all dimensions
    do i_dim=1,size(global_dim_info,dim=1)

       ! Find a dataset which uses that dimension (using mappings info)
       name_of_var_containing_dim = find_variable_using_dim(global_dim_info(i_dim)%label,mappings_ll,idx_dim)

       ! Find the size of that dimension from the data container
       i_size = find_size_of_dim(global_dim_info(i_dim)%label,name_of_var_containing_dim, idx_dim, vardata_ll)

       global_dim_info(i_dim)%dim_size = i_size

    enddo

 end subroutine find_dim_sizes

 function find_variable_using_dim(dim_label,mappings_ll,i_dim) result(varname)
    ! Finds the name of a dataset which uses the supplied dimension (dim_label)
    !  and also saves the index of that dimension (i_dim) within the dataset
    use mappings_mod
    implicit none
    character(len=1), intent(in)        :: dim_label
    type(ll), intent(in)                :: mappings_ll
    integer(kind=jpin), intent(out)     :: i_dim       ! index of dimension within the dataset
    character(len=strlen)               :: varname     ! name of a dataset which contains this dimension
    type(ll_node), pointer              :: this_node
    type(ll)                            :: mappings_this_datum_ll
    class(*),pointer                    :: node_value
    class(*),pointer                    :: this_mapping
    type(ll_it)                         :: mappings_it

    ! Extract the mappings list (list of lists)
    this_node => mappings_ll%next
    call this_node%get_generic(node_value)
    select type (node_value)
         type is (ll)
             mappings_this_datum_ll = node_value
         class default
             write(0,*) 'ERROR : map_dbase_mod % find_variable_using_dim()'
             write(0,*) '        Unexpected type stored in linked list.'
             write(0,*) '        Please check your code.'
             call ifsobs_abort()
    end select

    ! Find a dataset which contains the required dimension
    mappings_it = mappings_this_datum_ll%begin()
    do while(mappings_it%has_next())
        this_node => mappings_it%next()
        call this_node%get_generic(this_mapping)

        ! Is this a variable mapping?
        select type (this_mapping)
            type is (variable_mapping)
                do i_dim=1,this_mapping%ndims

                   if(this_mapping%dim_labels(i_dim) == dim_label)then
                       varname = trim(this_mapping%varname)

                       call mappings_this_datum_ll%destroy()
                       return   ! Will return varname, and i_dim
                    endif

                enddo
        end select
    enddo

    ! If successful, will have already returned
    write(0,*) "ERROR : map_dbase_mod % find_variable_using_dim()"
    write(0,*) "        Could not find a dataset which used dimension : ",dim_label
    write(0,*) "        Please check your code."
    call ifsobs_abort()

 end function find_variable_using_dim

 function find_size_of_dim(dim_label,varname, idx_required_dim, vardata_ll) result(i_size)
    ! Finds the size of the dimension named by dim_label, using the data in the datasets (vardata_ll)
    !  and the (previously found) index of that dimension within the dataset (described by idx_required_dim) 
    use data_container_mod
    implicit none
    character(len=1), intent(in)             :: dim_label
    character(len=*), intent(in)             :: varname
    integer(kind=jpin), intent(in)           :: idx_required_dim  ! index of required dimension within dataset
    type(ll), intent(in)                     :: vardata_ll
    integer(kind=jpin)                       :: i_size
    class(*), pointer                        :: this_dataset

    call vardata_ll%find_generic(trim(varname),this_dataset)

    i_size = -1

    ! Extract size of data associated with this dimension
    select type(this_dataset)
        type is (data_container)

            ! Extract the size of the required dimension
            i_size = this_dataset%sizes(idx_required_dim)

    end select

    if(i_size == -1)then
       write(0,*) "ERROR : map_dbase_mod % find_size_of_dim()"
       write(0,*) "        Could not find the dimension: ",dim_label
       write(0,*) "        In dataset : ",trim(varname)
       call ifsobs_abort()
    endif
 
 end function find_size_of_dim

 function find_nreports(global_dim_info) result(nreports)
    implicit none
    type(dim_info), allocatable         :: global_dim_info(:)
    integer(kind=jpin)                  :: nreports
    integer(kind=jpin)                  :: i_dim

    ! Look for explicit "r" dimension
    do i_dim=1,size(global_dim_info,dim=1)
       if(global_dim_info(i_dim)%label == "r")then
          nreports = global_dim_info(i_dim)%dim_size
          return 
       endif
    enddo

    ! Couldn't find an explicit "r" dimension so have to infer from anonymous dimensions instead
    nreports = 1
    do i_dim=1,size(global_dim_info,dim=1)
       if((global_dim_info(i_dim)%label /= "r").and. &
          (global_dim_info(i_dim)%label /= "d").and. &
          (global_dim_info(i_dim)%label /= "c"))then
          nreports = nreports * global_dim_info(i_dim)%dim_size
       endif
    enddo

 end function find_nreports

 function find_ndatum(global_dim_info) result(ndatum)
    implicit none
    type(dim_info), allocatable     :: global_dim_info(:)
    integer(kind=jpin)              :: ndatum
    integer(kind=jpin)              :: i_dim

    ! Look for explicit "d" dimension
    do i_dim=1,size(global_dim_info,dim=1)
       if(global_dim_info(i_dim)%label == "d")then
          ndatum = global_dim_info(i_dim)%dim_size
          return
       endif
    enddo
   
    ! Couldn't find an explicit "d" dimension
    ndatum = 1 

 end function find_ndatum

 subroutine set_view_colnames_and_coltypes(mappings_ll,view)
    use mappings_mod
    implicit none
    type(ll),intent(in)                 :: mappings_ll
    type(dbase_view), intent(inout)     :: view
    type(ll_node),pointer               :: this_node
    class(*),pointer                    :: node_value
    type(ll)                            :: col_mappings_ll
    type(ll_it)                         :: col_mappings_it
    type(ll_node),pointer               :: this_col_node
    integer(kind=jpin)                  :: i
    integer(kind=jpin)                  :: rc

    ! Mappings are stored in a linked list:
    !    -one list item per datum mapping level
    !    -the value of this list item is itself a linked list of mapping structures.
    !        -one per column
    !          -the value of each mapping is of class(mapping),
    !           but the exact type depends on the type of mapping.
    this_node => mappings_ll%next
    call this_node%get_generic(node_value)
    select type (node_value)
         type is (ll)
             col_mappings_ll = node_value
         class default
             write(0,*) 'ERROR : unexpected type stored in linked list.'
             write(0,*) '        Please check your code.'
             call ifsobs_abort()
    end select

    ! Setup view
    view%ncols = col_mappings_ll%n

    rc = view%set_ncols(view%ncols)

    i=0
    col_mappings_it = col_mappings_ll%begin()
    do while(col_mappings_it%has_next())
        i = i + 1
        this_col_node => col_mappings_it%next()
        call this_col_node%get_generic(node_value)
        select type (node_value)
            class is (mapping)
                view%columns(i)%name      = trim(node_value%colname)
                view%columns(i)%data_type = node_value%coltype
            class default
                write(0,*) 'ERROR: unexpected type stored in linked list.'
                write(0,*) '       Please check your code.'
                call ifsobs_abort()
        end select
    enddo 

    call view%postproc_columns()
    call col_mappings_ll%destroy()

 end subroutine set_view_colnames_and_coltypes

 subroutine extract_data_from_input_file(infiles,informat,required_vars_ll,vardata_ll)
    use mappings_mod
#ifdef HAVE_HDF5
    use hdf5_file_mod
#endif
#ifdef HAVE_NETCDF
    use netcdf_file_mod
#endif
#ifdef HAVE_ECCODES
    use bufr_file_mod
#endif
    use abstract_data_file_mod
    use data_container_mod
    implicit none
    character(len=*), intent(in)            :: infiles(:)
    character(len=*), intent(in)            :: informat
    type(ll), intent(in)                    :: required_vars_ll
    type(ll), intent(out)                   :: vardata_ll 
    type(ll_it)                             :: var_it
    type(ll_node),pointer                   :: this_node
    character(len=strlen), allocatable      :: required_variables(:)
    integer(kind=jpin)                      :: rc
    class(abstract_data_file), allocatable  :: data_file
    type(data_container), allocatable       :: datac_arr(:)
    type(data_container)                    :: this_data
    integer(kind=jpin)                      :: i
    integer(kind=jpin)                      :: ifile
    integer(kind=jpin)                      :: n_to_get
    logical, allocatable                    :: vars_found(:)
    logical, allocatable                    :: vars_found_this_file(:)
    integer(kind=jpin)                      :: ivar

    n_to_get = required_vars_ll%n

    allocate(vars_found(n_to_get))
    vars_found(:) = .false.

    allocate(vars_found_this_file(n_to_get))
    vars_found_this_file(:) = .false.

    allocate(datac_arr(n_to_get))

    allocate(required_variables(n_to_get))
    required_variables(:) = ""


    ! Make array of variable names
    var_it = required_vars_ll%begin()
    ivar = 1
    do while(var_it%has_next())
       this_node => var_it%next()
       required_variables(ivar) = trim(this_node%key)
       ivar = ivar + 1
    enddo

    do ifile = 1,size(infiles)

       if(allocated(data_file)) deallocate(data_file)

       select case(trim(informat))

#ifdef HAVE_HDF5
           case('hdf','HDF','hdf5','HDF5','h5','H5')
               allocate(hdf5_file    :: data_file)
#endif
#ifdef HAVE_NETCDF
           case('netcdf','NETCDF','nc','NC')
               allocate(netcdf_file :: data_file)
#endif
#ifdef HAVE_ECCODES
           case('bufr','BUFR')
               allocate(bufr_file   :: data_file)
#endif
           case default
               write(0,*) 'ABORT: map_dbase_mod % extract_data_from_input_file'
               write(0,*) '      Input format not yet supported : ',trim(informat)
               call ifsobs_abort()
       end select
   
       write(0,*) 'Reading data from input file : ',trim(infiles(ifile))
       rc = data_file%open(trim(infiles(ifile)))

       ! Extract the data from the data file into a data container
       vars_found_this_file = data_file%get_vars(required_variables,datac_arr,scaleoff=.true.)

       vars_found = ( vars_found .or. vars_found_this_file)

       ! Loop through required variables
       do ivar=1,n_to_get

           if(vars_found(ivar))then
   
              ! Prepare output data container
              this_data%sizes   = datac_arr(ivar)%sizes
              this_data%name    = datac_arr(ivar)%name
              this_data%ndims   = datac_arr(ivar)%ndims
              this_data%is_real = .true.
      
              ! Do type conversion from whatever type was in the data file to real array
              ! Data from daya file is datac_arr,
              !  and output is put in this_data (data container) always in real arrays as this is what the view needs.
              if(datac_arr(ivar)%is_integer)then
                  select case(datac_arr(ivar)%ndims)
                      case (1)
                          allocate(this_data%data_r1d(datac_arr(ivar)%sizes(1)))
                          this_data%data_r1d(:)   = real(datac_arr(ivar)%data_i1d(:),jprl)
                      case (2)
                          allocate(this_data%data_r2d(datac_arr(ivar)%sizes(1),datac_arr(ivar)%sizes(2)))
                          this_data%data_r2d(:,:) = real(datac_arr(ivar)%data_i2d(:,:),jprl)
                      case (3)
                          allocate(this_data%data_r3d(datac_arr(ivar)%sizes(1),datac_arr(ivar)%sizes(2),datac_arr(ivar)%sizes(3)))
                          this_data%data_r3d(:,:,:) = real(datac_arr(ivar)%data_i3d(:,:,:),jprl)
                  end select
              elseif(datac_arr(ivar)%is_real)then
                  ! Just copy data arrays if already real
                  select case(this_data%ndims)
                      case (1)
                          allocate(this_data%data_r1d(datac_arr(ivar)%sizes(1)))
                          this_data%data_r1d(:)   = datac_arr(ivar)%data_r1d(:)
                      case (2)
                          allocate(this_data%data_r2d(datac_arr(ivar)%sizes(1),datac_arr(ivar)%sizes(2)))
                          this_data%data_r2d(:,:) = datac_arr(ivar)%data_r2d(:,:)
                      case (3)
                          allocate(this_data%data_r3d(datac_arr(ivar)%sizes(1),datac_arr(ivar)%sizes(2),datac_arr(ivar)%sizes(3)))
                          this_data%data_r3d(:,:,:) = datac_arr(ivar)%data_r3d(:,:,:)
                  end select
              elseif(datac_arr(ivar)%is_string)then
                  this_data%is_string = .true.
                  select case(this_data%ndims)
                      case (1)
                          allocate(this_data%data_r1d(datac_arr(ivar)%sizes(1)))
                          allocate(this_data%data_s1d(datac_arr(ivar)%sizes(1)))
                          do i = 1, datac_arr(ivar)%sizes(1)
                              ! Only transfer first JPRL (8) characters
                              this_data%data_r1d(i) = transfer(datac_arr(ivar)%data_s1d(i)(1:jprl),this_data%data_r1d(1))
                              ! Also copy original (unmodified string across as might be needed in some contexts e.g. function arguments)
                              this_data%data_s1d(i) = datac_arr(ivar)%data_s1d(i) 
                          enddo
                      case default
                          write(0,*) 'ABORT: map_dbase % extract_data_from_input_file'
                          write(0,*) '       Not implemented yet : ',this_data%ndims,'dimensional arrays of character variables'
                          call ifsobs_abort()
                  end select
              endif
      
              ! Store data container in linked list
              if(.not. vardata_ll%has_key(trim(required_variables(ivar)))) call vardata_ll%append(trim(required_variables(ivar)),this_data)
      
              ! Tidy up ready for next variable
              call this_data%final()
              call datac_arr(ivar)%final()
   
          endif
       enddo

       if(allocated(datac_arr))          deallocate(datac_arr)

       rc = data_file%close()

    enddo

    if(allocated(required_variables)) deallocate(required_variables)

    ! Check that all the required datasets were found
    if(.not.all(vars_found))then
       write(0,*) "ABORT : map_dbase_mod % extract_data_from_input_file"
       write(0,*) "        Not all datasets were found in the provided input files"
       var_it = required_vars_ll%begin()
       ivar = 0
       do while(var_it%has_next())
          this_node => var_it%next()
          ivar = ivar + 1
          if(.not.vars_found(ivar))  write(0,*) "     Dataset not found : ",trim(this_node%key)
       enddo
       write(0,*) "Please check your mapping configuration file."
       call ifsobs_abort()
    endif

    deallocate(vars_found)
    deallocate(vars_found_this_file)

 end subroutine extract_data_from_input_file

 subroutine parse_mapping_file(filename,mappings_ll,required_vars_ll,dims_ll)
    use mapping_parser_mod

    implicit none

    character(len=strlen),intent(in)        :: filename
    type(ll), intent(out)                   :: mappings_ll
    type(ll), intent(out)                   :: required_vars_ll
    type(ll), intent(out)                   :: dims_ll
    character(len=short_strlen),allocatable :: tokens(:,:)

    write(0,*) 'Parsing mapping configuration file : ',trim(filename)

    ! Tokenizer: reads file and returns 2d character array of tokens
    call mapping_tokenizer(filename,tokens)

    ! Lexical analysis: interprets the tokens and provides mappings_ll tree
    call mappings_lexer(tokens,mappings_ll,required_vars_ll,dims_ll)

    ! Tidy up
    if(allocated(tokens)) deallocate(tokens)

 end subroutine parse_mapping_file

end module map_dbase_mod
