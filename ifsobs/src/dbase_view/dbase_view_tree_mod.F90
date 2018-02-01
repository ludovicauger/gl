module dbase_view_tree_mod

    use dbase_kinds_mod
    use dbase_view_mod

    use yomhook   ,only : lhook, dr_hook

    implicit none

    ! Container for pointer to node (allows you to specify an array of pointers)
    type tree_nodes
        class(tree_node), pointer               :: node => null()
    end type tree_nodes

    type tree_node
        type(dbase_view)                        :: view
        class(tree_node), pointer               :: parent_node => null()
        class(tree_nodes), allocatable          :: children(:)   ! array of pointers to child nodes
        integer(kind=jpin)                      :: nchildren
        integer(kind=jpin), allocatable         :: i_offset(:)   ! column index for link offset for each child table
        integer(kind=jpin), allocatable         :: i_len(:)      ! column index for link offset for each child table
    contains
        procedure                               :: flatten
        procedure                               :: find_view
        procedure,private                       :: count_columns
        procedure,private                       :: count_child_rows
        procedure,private                       :: setup_columns
        procedure,private                       :: copy_data_to_flatview
        procedure                               :: finalize => finalize_dbase_view_tree
    end type tree_node

    ! Stores indices for common columns in two views
    type colindex_cache
        character(len=strlen)                   :: tablename = ""
        integer(kind=jpin)                      :: n_common_columns = 0
        integer(kind=jpin),allocatable          :: idx_in_table_a(:)
        integer(kind=jpin),allocatable          :: idx_in_table_b(:)
        type(colindex_cache), pointer           :: next => null()
    contains
        procedure                               :: final
    end type colindex_cache

contains

    subroutine flatten(this,flatview,ignore)
        class(tree_node),intent(in)             :: this
        class(abstract_dbase_view), intent(out) :: flatview
        character(len=*), intent(in), optional  :: ignore
        type(dbase_view)                        :: one_row_tmp
        type(dbase_view)                        :: one_row
        integer(kind=jpin)                      :: ncols
        integer(kind=jpin)                      :: icol, ibit, irow_flat
        logical                                 :: llignore_requested
        logical, allocatable                    :: llmodified_cols(:)
        logical, allocatable                    :: flatview_set(:,:)
        integer(kind=jpin)                      :: i
        integer(kind=jpin)                      :: rc
        real(kind=jprl)                         :: zhook,zhook2

        call dr_hook('dbase_view_tree:flatten',0,zhook)

        if(present(ignore))then
            llignore_requested = .true.
        else
            llignore_requested = .false.
        endif

        ! Find out how many columns in total there will be in output view (excluding odb1 link columns)
        ncols = 0
        call this%count_columns(ncols)

        ! Construct one_row view (with all column names, type etc)
        one_row_tmp%view_name = "one_row"
        one_row_tmp%ncols = ncols
        one_row_tmp%nrows = 1
        rc = one_row_tmp%set_ncols(ncols)
        allocate(one_row_tmp%data(1,ncols))

        icol = 1
        ibit = 1
        call this%setup_columns(one_row_tmp,icol,ibit)

        call one_row_tmp%fill_mdi()
        call one_row_tmp%trim_links(one_row)

        ! Construct output flatview column data
        flatview%view_name = ""
        flatview%ncols = one_row%ncols
        rc = flatview%set_ncols(one_row%ncols)

        do i=1,flatview%ncols
           flatview%columns(i)%name          = one_row%columns(i)%name
           flatview%columns(i)%data_type     = one_row%columns(i)%data_type
           flatview%columns(i)%table         = one_row%columns(i)%table
           flatview%columns(i)%bitfield_meta = one_row%columns(i)%bitfield_meta
        enddo

        ! Count how many rows there will be in flatview (so that you can allocate the data array)
        flatview%nrows = 0 ! start counting at zero
        call dr_hook('dbase_view_tree:count_child_rows',0,zhook2)
        call this%count_child_rows(1,this%view%nrows,flatview%nrows,ignore)
        call dr_hook('dbase_view_tree:count_child_rows',1,zhook2)
        allocate(flatview%data(flatview%nrows,0:flatview%ncols))
        call flatview%fill_mdi()
        flatview%data(:,0) = 0.0_jprl

        allocate(flatview_set(flatview%nrows, flatview%ncols))  ! Mask to say which elements have been updated
        flatview_set(:,:) = .false.
        ! Iterate over rows, following links and copying data to output view as required
        irow_flat = 1
        allocate(llmodified_cols(one_row%ncols))
        llmodified_cols(:) = .false.
        call dr_hook('dbase_view_tree:copy_data_to_flatview',0,zhook2)
        call this%copy_data_to_flatview(1,this%view%nrows,one_row,flatview,flatview_set,irow_flat,llmodified_cols,ignore=ignore)
        call dr_hook('dbase_view_tree:copy_data_to_flatview',1,zhook2)

        deallocate(llmodified_cols)
        deallocate(flatview_set)

        call dr_hook('dbase_view_tree:flatten',1,zhook)

    end subroutine flatten

    recursive subroutine count_columns(this,ncols)
        class(tree_node),intent(in)             :: this
        integer(kind=jpin),intent(inout)        :: ncols
        integer(kind=jpin)                      :: i

        ncols = ncols + this%view%ncols

        ! Drill down into any child nodes and accumulate the number of columns
        if(this%nchildren > 0)then
            do i = 1,this%nchildren
                call this%children(i)%node%count_columns(ncols)
            enddo
        endif
    end subroutine count_columns

    recursive subroutine setup_columns(this,view,icol,ibit)
        class(tree_node), intent(in)              :: this
        class(abstract_dbase_view), intent(inout) :: view
        integer(kind=jpin), intent(inout)         :: icol,ibit
        integer(kind=jpin)                        :: i,j

        do j=1,this%view%ncols
           view%columns(icol+j-1)%name          = this%view%columns(j)%name
           view%columns(icol+j-1)%data_type     = this%view%columns(j)%data_type
           view%columns(icol+j-1)%table         = this%view%columns(j)%table
           view%columns(icol+j-1)%bitfield_meta = this%view%columns(j)%bitfield_meta
        enddo

        icol = icol + this%view%ncols

        ! Drill down into any child nodes and accumulate the column metadata
        if(this%nchildren > 0)then
            do i = 1,this%nchildren
                call this%children(i)%node%setup_columns(view,icol,ibit)
            enddo
        endif
    end subroutine setup_columns

    recursive subroutine count_child_rows(this,parentlink_offset,parentlink_len,child_rows_beneath,ignore)
        ! Counts how many linked rows in child tables beneath this tree node
        class(tree_node), intent(in)                :: this
        integer(kind=jpin), intent(in)              :: parentlink_offset, parentlink_len
        integer(kind=jpin), intent(inout)           :: child_rows_beneath
        character(len=*), intent(in), optional      :: ignore
        integer(kind=jpin)                          :: childlink_offset, childlink_len
        integer(kind=jpin)                          :: max_child_rows, nrows_child
        integer(kind=jpin)                          :: i,j
        logical                                     :: llignore_requested

        if(present(ignore))then
            llignore_requested = .true.
        else
            llignore_requested = .false.
        endif

        child_rows_beneath = 0

        ! Loop over rows in this table linked from the parent table row
        do i=parentlink_offset, parentlink_offset + parentlink_len-1

            max_child_rows = 0 
            ! Loop over all child tables linked from this table, and find out which has the most child rows
            do j=1,this%nchildren

                ! Ignore branch of tree if requested
                if(llignore_requested)then
                    if(trim(this%children(j)%node%view%view_name) == trim(ignore)) cycle
                endif

                ! If this child has children then need to drill down counting linked rows in each table beneath
                if(this%children(j)%node%nchildren>0)then
                    childlink_offset = this%view%data(i,this%i_offset(j))+1
                    childlink_len = this%view%data(i,this%i_len(j))

                    call this%children(j)%node%count_child_rows(childlink_offset,childlink_len,nrows_child,ignore)

                ! If this child is the end of the branch, just count rows using link.lens
                else  
                    childlink_len = this%view%data(i,this%i_len(j))
                    nrows_child =  childlink_len
                endif

                ! Find out the maximum number of rows from any of the child tables
                max_child_rows = max(max_child_rows,nrows_child)

            enddo ! child nodes

            ! Accumulate the number of child rows so far
            child_rows_beneath = child_rows_beneath + max_child_rows

        enddo ! rows

    end subroutine count_child_rows

    recursive subroutine copy_data_to_flatview(this,parentlink_offset,parentlink_len,one_row,flatview,flatview_set,irow_flat,llmodified_cols,ignore,idx_cache_in)
        class(tree_node), intent(in)                         :: this
        integer(kind=jpin), intent(in)                       :: parentlink_offset, parentlink_len
        type(dbase_view), intent(inout)                      :: one_row
        class(abstract_dbase_view), intent(inout)            :: flatview
        logical, allocatable,intent(inout)                   :: flatview_set(:,:)
        integer(kind=jpin), intent(inout)                    :: irow_flat
        logical, intent(inout)                               :: llmodified_cols(:)
        character(len=*), intent(in), optional               :: ignore
        class(colindex_cache),pointer,intent(inout),optional :: idx_cache_in
        class(colindex_cache),pointer                        :: idx_cache
        integer(kind=jpin)                                   :: childlink_offset, childlink_len
        integer(kind=jpin)                                   :: i,j,irow_flat_child
        integer(kind=jpin)                                   :: n_to_copy
        integer(kind=jpin),allocatable                       :: indices_copy_from(:), indices_copy_to(:)
        logical                                              :: llignore_requested, llhave_idx_cache
        logical, allocatable                                 :: llmodified_cols_child(:)

        if(present(ignore))then
            llignore_requested = .true.
        else
            llignore_requested = .false.
        endif

        ! As an optimization, the column indices for common columns in the two views can be stored to avoid costly repeat calculation
        if(present(idx_cache_in))then
            llhave_idx_cache = .true.
        else
            llhave_idx_cache = .false.
        endif

        ! Find indices of matching columns in one_row view and tree node view
        !  -uses indices stored in cache (if available)
        !  -or calculates the indices and stores in cache for later re-use
        if(.not.present(idx_cache_in))then
          allocate(idx_cache)
        endif

        call get_common_col_idx_cache(this%view,one_row,n_to_copy,indices_copy_from,indices_copy_to,idx_cache,idx_cache_in,llhave_idx_cache)

        ! Update list of columns updated so far (an optimization to prevent loop searching for non-MDI data later on)
        do j=1,n_to_copy
            llmodified_cols(indices_copy_to(j)) = .true. ! Store which columns have been modified
        enddo
        
        ! Loop over rows in this table linked from the parent table row
        do i=parentlink_offset, parentlink_offset + parentlink_len-1


            if(.not.allocated(llmodified_cols_child)) allocate(llmodified_cols_child(size(llmodified_cols,dim=1)))
            llmodified_cols_child = llmodified_cols

            ! Copy columns from this table into one_row
            one_row%data(1,indices_copy_to) = this%view%data(i,indices_copy_from)

            ! Loop over all child tables linked from this table, and find out which has the most child rows
            if(this%nchildren > 0)then
                do j=1,this%nchildren
                    irow_flat_child = irow_flat ! Reset for each child

                    ! Ignore branch of tree if requested
                    if(llignore_requested)then
                        if(trim(this%children(j)%node%view%view_name) == trim(ignore)) cycle
                    endif

                    ! If this child has children then need to drill down counting linked rows in each table beneath
                    childlink_offset = this%view%data(i,this%i_offset(j))+1
                    childlink_len = this%view%data(i,this%i_len(j))

                    if(llignore_requested)then
                        call this%children(j)%node%copy_data_to_flatview(childlink_offset,childlink_len,one_row,flatview,flatview_set,irow_flat_child,llmodified_cols_child,ignore=ignore,idx_cache_in=idx_cache)
                    else
                        call this%children(j)%node%copy_data_to_flatview(childlink_offset,childlink_len,one_row,flatview,flatview_set,irow_flat_child,llmodified_cols_child,idx_cache_in=idx_cache)
                    endif                        
                enddo ! child nodes

            ! If this child is the end of the branch, then actually copy non-mdi data from one_row into flatview
            else
                irow_flat_child = irow_flat ! Reset for each child
                ! Copy modified columns into the output view
                where(.not.flatview_set(irow_flat_child,:)) flatview%data(irow_flat_child,1:flatview%ncols) = one_row%data(1,1:one_row%ncols)
                where(llmodified_cols_child.and.(.not.flatview_set(irow_flat_child,:))) flatview_set(irow_flat_child,:) = .true.

                irow_flat_child = irow_flat_child + 1
            endif
            irow_flat = irow_flat_child
        enddo ! rows

        if(allocated(indices_copy_from))          deallocate(indices_copy_from)
        if(allocated(indices_copy_to))            deallocate(indices_copy_to)
        if(allocated(llmodified_cols_child))      deallocate(llmodified_cols_child)

        ! Only deallocate idx_cache at the entrance level of the recursion
        if(.not.present(idx_cache_in))then
             call idx_cache%final()
             deallocate(idx_cache)
             nullify(idx_cache)
        endif

    end subroutine copy_data_to_flatview
    
    recursive subroutine find_view(this,required_viewname,node_ptr,found)
        ! Returns a pointer to the node in the tree which contains the requested view
        class(tree_node), intent(in), target        :: this
        character(len=*), intent(in)                :: required_viewname
        class(tree_node), pointer                   :: node_ptr
        logical,intent(inout),optional              :: found
        logical                                     :: llfound
        integer(kind=jpin)                          :: i
        real(kind=jprl)                             :: zhook
        call dr_hook('tree:find_view',0,zhook)

        if(present(found))then
            llfound = found
        else
            llfound = .false.
        endif

        if(trim(this%view%view_name) == trim(required_viewname))then
            node_ptr => this
            llfound = .true.
        endif
 
        if(this%nchildren>0)then
            do i=1,this%nchildren
                if(.not.llfound)  call this%children(i)%node%find_view(required_viewname,node_ptr,found=llfound)
            enddo
        endif
        call dr_hook('tree:find_view',1,zhook)
   
    end subroutine find_view


    recursive subroutine finalize_dbase_view_tree(this)
        class(tree_node), intent(inout)           :: this
        integer(kind=jpin)                        :: i

        if(this%nchildren>0)then
            do i=1,this%nchildren
                call this%children(i)%node%finalize()
                deallocate(this%children(i)%node)
                nullify(this%children(i)%node)
            enddo
        endif
        call this%view%destroy()

        if(allocated(this%children))     deallocate(this%children)
        if(allocated(this%i_offset))     deallocate(this%i_offset)
        if(allocated(this%i_len))        deallocate(this%i_len)
        nullify(this%parent_node)
        this%nchildren = 0

    end subroutine finalize_dbase_view_tree

    subroutine get_common_col_idx_cache(view_a,view_b,n_to_copy,indices_copy_from,indices_copy_to,idx_cache,idx_cache_in,llhave_idx_cache)
        ! This procedure is not a type bound
        class(abstract_dbase_view), intent(in)               :: view_a
        class(abstract_dbase_view), intent(inout)            :: view_b
        class(colindex_cache),pointer, intent(inout)         :: idx_cache, idx_cache_in
        integer(kind=jpin),intent(inout)                     :: n_to_copy
        integer(kind=jpin),allocatable, intent(inout)        :: indices_copy_from(:), indices_copy_to(:)
        logical, intent(in)                                  :: llhave_idx_cache
        logical                                              :: ll_colindices_found

        ! Note; could have just used copy_common_columns_from each time, but very costly, so just calculating the indices once and reusing.
        ll_colindices_found = .false.

        if(llhave_idx_cache)then

            idx_cache => idx_cache_in

            ! Search to see if these indices are already in the cache (note, assumes already pointed at first entry in cache)
            do 
                if(trim(idx_cache%tablename) == trim(view_a%view_name))then
                    ! Found the info we need so copy it
                    n_to_copy = idx_cache%n_common_columns
                    if(.not.allocated(indices_copy_from)) allocate(indices_copy_from(size(idx_cache%idx_in_table_a,dim=1)))
                    indices_copy_from = idx_cache%idx_in_table_a
                    if(.not.allocated(indices_copy_to)) allocate(indices_copy_to(size(idx_cache%idx_in_table_b,dim=1)))
                    indices_copy_to   = idx_cache%idx_in_table_b
                    ll_colindices_found = .true.
                    exit
                else
                    if(associated(idx_cache%next))then
                        idx_cache => idx_cache%next
                    else
                        exit
                    endif
                endif
            enddo
        endif

        ! If column indices for this table not found in cache, or if cache not available then find indices and store in cache
        if(.not.ll_colindices_found)then
            call view_b%find_common_column_idx(view_a,n_to_copy,indices_copy_from,indices_copy_to)

            ! If this cache node is already filled then move onto the next node to store the indices for this table 
            if(allocated(idx_cache%idx_in_table_a))then
                allocate(idx_cache%next)
                idx_cache => idx_cache%next
            endif
 
            idx_cache%tablename = trim(view_a%view_name)
            idx_cache%n_common_columns = n_to_copy
            allocate(idx_cache%idx_in_table_a(n_to_copy))
            allocate(idx_cache%idx_in_table_b(n_to_copy))
            idx_cache%idx_in_table_a = indices_copy_from
            idx_cache%idx_in_table_b = indices_copy_to
            idx_cache%next => null()
        endif
    end subroutine get_common_col_idx_cache

    recursive subroutine final(this)
       class(colindex_cache), intent(inout)   :: this

       if(associated(this%next))then
           call this%next%final()
           deallocate(this%next)
           nullify(this%next)
       endif
        
       if(allocated(this%idx_in_table_a)) deallocate(this%idx_in_table_a)
       if(allocated(this%idx_in_table_b)) deallocate(this%idx_in_table_b)
       this%tablename = ""
       this%n_common_columns = 0

    end subroutine final

end module dbase_view_tree_mod

