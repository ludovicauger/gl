function b2o_next_message(handle, status) result(has_next)

    use b2o_internal, ignore => b2o_next_message

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(b2o_int), intent(out):: status
    logical :: has_next
<<<<<<< HEAD
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_next_message"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    has_next = .true.
    status = B2O_SKIP_MESSAGE

    if (handle%is_first_message) then
        handle%is_first_message = .false.
        status = B2O_SUCCESS
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

    do while (status == B2O_SKIP_MESSAGE)

        call b2o_decode_message(handle, status)

        if (status == B2O_SKIP_MESSAGE) then
            call b2o_log(handle, B2O_DEBUG, "Message skipped...")
            cycle
        else if (status /= B2O_SUCCESS) then
            has_next = .false.
            if (lhook) call dr_hook(hook_label, 1, hook_handle)
            return
        end if

        call b2o_convert_message(handle, status)

        if (status == B2O_SUCCESS .and. handle%reports == 0) then
            call b2o_log(handle, B2O_DEBUG, "No valid reports after conversion")
            status = B2O_SKIP_MESSAGE
        end if

        if (status == B2O_SUCCESS) then
            call b2o_check_latlon(handle, status)
        end if

        if (status == B2O_SKIP_MESSAGE) then
            call b2o_log(handle, B2O_DEBUG, "Message skipped...")
        else if (status == B2O_SUCCESS) then
            call b2o_amend_odb_codes(handle)
            call b2o_amend_links(handle)
            call b2o_amend_sequence_number(handle)
            call b2o_amend_subset_number(handle)
            call b2o_amend_entry_number(handle)
        end if

        call codes_release(handle%bufr_id)

    end do

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function


subroutine b2o_decode_message(handle, status)

    use b2o_accessor, only : b2o_new_accessor
    use b2o_internal, ignore => b2o_decode_message

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(b2o_int), intent(out) :: status

<<<<<<< HEAD
    integer(kind=b2o_int) :: bytes
    real(kind=b2o_hookt) :: hook_handle
    character(len=128) :: message
    character(len=*), parameter :: hook_label = "b2o_read_message"
=======
    integer(b2o_int) :: compressed_data
    real(b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_decode_message"
>>>>>>> mf-CY46T1_bf.02

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call codes_bufr_new_from_file(handle%file_id, handle%bufr_id, status)

    if (status /= CODES_SUCCESS) then
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

<<<<<<< HEAD
    call pbbufr(handle%unit, handle%buffer, handle%buffer_capacity, handle%buffer_size, status)

    select case (status)
    case ( 0) ; status = B2O_SUCCESS
    case (-1) ; status = B2O_END_OF_FILE
    case (-2) ; status = B2O_IO_ERROR
    case default
        write (message, "(a,i0)") "Call to pbbufr() failed with error code ", status
        call b2o_log(handle%context, B2O_ERROR, message)
        call b2o_exit(status)
    end select

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

!> Decode BUFR message into fully expanded form (i.e. relevant information
!> from all sections, expanded values, names and units).

subroutine b2o_expand_message(handle, status)

    use b2o_internal, ignore => b2o_expand_message

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status

    type(b2o_context_t), pointer :: context
    type(b2o_options_t), pointer :: options
    integer(kind=b2o_int) :: i
    integer(kind=b2o_int) :: length
    real(kind=b2o_hookt) :: hook_handle
    character(len=128) :: message
    character(len=*), parameter :: hook_label = "b2o_expand_message"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    context => handle%context
    options => handle%options

    status = B2O_SUCCESS
=======
    handle%message_number = handle%message_number + 1
    handle%subset_number = 0
>>>>>>> mf-CY46T1_bf.02

    call codes_set(handle%bufr_id, "unpack", 1, status)

    if (status /= CODES_SUCCESS) then
        call b2o_log(handle, B2O_WARNING, "Could not unpack BUFR message")
        status = B2O_SKIP_MESSAGE
        call codes_release(handle%bufr_id)
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

    call codes_get(handle%bufr_id, "dataSubCategory", handle%subtype)
    call codes_get(handle%bufr_id, "numberOfSubsets", handle%reports)

    call b2o_new_accessor(handle%bufr_id, handle%accessor)

    handle%thinning = handle%options%thinning

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine


function b2o_next_subset(handle) result(has_next)

    use b2o_internal, ignore => b2o_next_subset

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    logical :: has_next
<<<<<<< HEAD
    integer(kind=b2o_int) :: status
    real(kind=b2o_hookt) :: hook_handle
=======
    integer(b2o_int) :: subsets
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_next_subset"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    call codes_get(handle%bufr_id, "numberOfSubsets", subsets)

    handle%subset_number = handle%subset_number + 1
    has_next = handle%subset_number <= subsets

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function
<<<<<<< HEAD

subroutine b2o_unbox_subset(handle, status)

    use b2o_internal, ignore => b2o_unbox_subset

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
    type(b2o_context_t), pointer :: context
    character(len=128) :: message
    real(kind=b2o_hookt) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_unbox_subset"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    context => handle%context

    status = 0

    call bubox(handle%subset_number, handle%suplementary_info, handle%kel, &
        & handle%expanded_descriptors, handle%expanded_names, handle%expanded_units, &
        & kvals, handle%expanded_values, handle%kbox, handle%kapp, handle%klen, &
        & handle%unboxed_descriptors, handle%unboxed_values, handle%unboxed_names, &
        & handle%unboxed_units, status) 

    if (status /= 0) then
        write (message, "(a,i0)") "Could not unbox subset - bubox() failed with error code ", status
        call b2o_log(context, B2O_ERROR, message)
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        call b2o_exit(B2O_DECODING_ERROR)
    else
        write (message, "(a,i0,'.',i0,a,i0,a,i0,a)") "Unboxing subset: ", handle%message_number, &
            & handle%subset_number, " (", handle%kbox, " elements, ", handle%kapp, " groups)"
        ! call b2o_log(context, B2O_DEBUG, message)
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine
=======
>>>>>>> mf-CY46T1_bf.02
