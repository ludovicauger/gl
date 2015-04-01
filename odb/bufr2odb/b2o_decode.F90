function b2o_next_message(handle, status) result(has_next)

    use b2o_internal, ignore => b2o_next_message

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(out):: status
    logical :: has_next
    real(kind=b2o_double) :: hook_handle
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

        call b2o_expand_message(handle, status)

        if (status /= B2O_SUCCESS) then
            has_next = .false.
            if (lhook) call dr_hook(hook_label, 1, hook_handle)
            return
        end if

        call b2o_convert_message(handle, status)

        if (status == B2O_SKIP_MESSAGE) then
            call b2o_log(handle, B2O_DEBUG, "Message skipped...")
        end if

    end do

    call b2o_amend_odb_codes(handle)
    call b2o_amend_links(handle)
    call b2o_amend_sequence_number(handle)
    call b2o_amend_subset_number(handle)
    call b2o_amend_entry_number(handle)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_read_message(handle, status)

    use b2o_internal, ignore => b2o_read_message

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status

    type(b2o_context_t), pointer :: context
    real(kind=b2o_double) :: hook_handle
    character(len=128) :: message
    character(len=*), parameter :: hook_label = "b2o_read_message"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    context => handle%context

    status = B2O_SUCCESS
    ! TODO: Use handle%buffer_capacity_in_bytes instead of JBYTE constant
    call pbbufr(handle%unit, handle%buffer, jbyte, handle%buffer_size, status)

    select case (status)
    case ( 0) ; status = B2O_SUCCESS
    case (-1) ; status = B2O_END_OF_FILE
    case (-2) ; status = B2O_IO_ERROR
    case (-3) ! TODO: Increase the size of buffer dynamically
        call b2o_log(context, B2O_ERROR, &
            & "The size of internal buffer is not sufficient for a product")
        call b2o_exit(status)
    case default
        write (message, "(a,i0)") "Call to pbbufr() failed with error code ", status
        call b2o_log(context, B2O_ERROR, message)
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
    real(kind=b2o_double) :: hook_handle
    character(len=128) :: message
    character(len=*), parameter :: hook_label = "b2o_expand_message"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    context => handle%context
    options => handle%options

    status = B2O_SUCCESS

    call b2o_read_message(handle, status)

    if (status /= B2O_SUCCESS) then
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        return
    end if

    handle%ksec1(7) = 0
    handle%message_number = handle%message_number + 1

    length = handle%buffer_size / B2O_BYTES_PER_WORD + 1 ! length of BUFR message in words

    ! Expand Section 0, Section 1 and Section 2.
    call bus012(length, handle%buffer, handle%suplementary_info, handle%ksec0, &
        & handle%ksec1, handle%ksec2, status)

    if (status /= 0) then
        write (message, "(a,i0)") "Call to bus012() failed with error code ", status
        call b2o_log(handle, B2O_ERROR, message)
        call b2o_exit(status)
    endif

    handle%kel = kelem
    if (handle%suplementary_info(6) > 1) then
        handle%kel = jwork / handle%suplementary_info(6)
        if (handle%kel > kelem) handle%kel = kelem
    endif

    write (message, "(a,i0,a,i0,a)") "Expanding message: ", handle%message_number, &
       & " (", handle%buffer_size, " bytes)"
    call b2o_log(context, B2O_DEBUG, message)

    status = 0
    call bufrex(length, handle%buffer, handle%suplementary_info, handle%ksec0, &
        & handle%ksec1, handle%ksec2, handle%ksec3, handle%ksec4, &
        & handle%kel, handle%expanded_names, handle%expanded_units, kvals, &
        & handle%expanded_values, handle%cvals, status) 

    if (status /= 0) then
        write (message, "(a,i0,a,i0)") "Could not expand message no. ", handle%message_number, &
            & " - bufrex() failed with error code ", status
        call b2o_log(handle, B2O_ERROR, message)
        call b2o_exit(status)
    endif

    call busel(handle%ktdlen, handle%ktdlst, handle%ktdexl, &
        & handle%expanded_descriptors, status)

    if (status /= 0) then
        write (message, "(a,i0)") "Call to busel() failed: ", status
        call b2o_log(handle, B2O_ERROR, message)
        call b2o_exit(status)
    endif

    ! Expand local (RDB) information from Section 2.
    call buukey(handle%ksec1, handle%ksec2, handle%rdb_info, handle%suplementary_info, status)

    if (status /= 0) then
        write (message, "(a,i0)") "Call to buukey() failed: ", status
        call b2o_log(handle, B2O_ERROR, message)
        call b2o_exit(status)
    endif

    handle%subtype = handle%ksec1(7)
    handle%subsets = handle%ksec3(3)
    handle%thinning = options%thinning

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

function b2o_next_subset(handle) result(has_next)

    use b2o_internal, ignore => b2o_next_subset

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    logical :: has_next
    integer(kind=b2o_int) :: status
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_next_subset"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    if (handle%is_first_subset) then

        has_next = .true.
        handle%is_first_subset = .false.

    else if (handle%subset_number > handle%ksec3(3)) then

        has_next = .false.

    else if (handle%subset_number > 1) then

        call b2o_unbox_subset(handle, status)
        has_next = (status == B2O_SUCCESS)

    end if

    handle%subset_number = handle%subset_number + 1

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end function

subroutine b2o_unbox_subset(handle, status)

    use b2o_internal, ignore => b2o_unbox_subset

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
    type(b2o_context_t), pointer :: context
    character(len=128) :: message
    real(kind=b2o_double) :: hook_handle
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
        call b2o_log(context, B2O_DEBUG, message)
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine
