subroutine b2o_convert_message(handle, status)

    use b2o_internal, ignore => b2o_convert_message

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    integer(kind=b2o_int), intent(out) :: status
    type(b2o_context_t), pointer :: context
    type(b2o_table_t),  pointer :: table
    integer(kind=b2o_int) :: rows, columns
    real(kind=b2o_double), dimension(:,:), pointer :: data
    character(len=64) :: message
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_convert_message"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    context => handle%context

    ! Initialize state in case we prematurely exited from subset loop.

    handle%is_first_subset = .true.
    handle%subset_number = 1

    ! Unbox the first subset. This will allow us to access any BUFR element by
    ! its descriptor right from the start of conversion subroutine.

    call b2o_unbox_subset(handle, status)

    ! Continue with conversion only if we succeeded unboxing the first subset.

    if (status == B2O_SUCCESS) then
        call b2o_convert_proc(handle, status)
    end if

    if (status == B2O_UNSUPPORTED_SUBTYPE) then
        write (message, "(a,i0)") "Unsupported subtype: ", handle%subtype
        call b2o_log(context, B2O_ERROR, message)
        if (lhook) call dr_hook(hook_label, 1, hook_handle)
        call b2o_exit(status)
    end if

    table => handle%tables

    do while (associated(table).and.(status == B2O_SUCCESS))

        if (.not.table%is_used) then
            table => table%next
            cycle
        end if

        data => table%data
        rows = table%rows
        columns = table%columns

        where (abs(data(1:rows, 1:columns)-BUFR_MISSING_REAL)/BUFR_MISSING_REAL < 1.d-03)
            data(1:rows, 1:columns) = ODB_MISSING_REAL
        end where

        table => table%next

    end do

    handle%is_prepared = .false.

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_convert_proc(handle, status)

    use b2o_internal, ignore => b2o_convert_proc

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    integer(kind=b2o_int), intent(inout) :: status
    real(kind=b2o_double) :: hook_handle
    character(len=*), parameter :: hook_label = "b2o_convert_proc"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    status = B2O_SUCCESS

    select case (handle%subtype)
    case (1,3)     ; call b2o_convert_synop_land(handle, status)
    case (9,11,13,19,21:23)
                     call b2o_convert_synop_ship(handle, status)
    case (28)      ; call b2o_convert_snow(handle, status)
    case (49)      ; call b2o_convert_ssmis_1d(handle, status)
    case (54:55)   ; call b2o_convert_atovs(handle, status)
    case (57)      ; call b2o_convert_airs(handle, status)
    case (59)      ; call b2o_convert_amsre_1d(handle, status)
    case (60)      ; call b2o_convert_amsr2_1d(handle, status)
#ifdef BOM
    case (60:61)   ; call b2o_convert_atovs(handle, status)
    case (84:86)   ; call b2o_convert_satob(handle, status)
#endif
    case (65:75)   ; call b2o_convert_satem(handle, status)
    case (82:83,87); call b2o_convert_satob(handle, status)
    case (89)      ; call b2o_convert_grad(handle, status)
    case (91:92)   ; call b2o_convert_pilot(handle, status)
    case (95:96)   ; call b2o_convert_windprofiler(handle, status)
    case (101:106) ; call b2o_convert_temp(handle, status)
    case (109)     ; call b2o_convert_temp_hires(handle, status)
    case (110)     ; call b2o_convert_pgps(handle, status)
    case (111)     ; call b2o_convert_temp_hires(handle, status)
    case (112,113) ; call b2o_convert_pilot(handle, status)
    case (122)     ; call b2o_convert_scat(handle, status)
    case (125)     ; call b2o_convert_rain_rates(handle, status)
    case (126)     ; call b2o_convert_rain_gauges(handle, status)
    case (127)     ; call b2o_convert_ssmi(handle, status)
    case (129)     ; call b2o_convert_tmi_1d(handle, status)
    case (135,138) ; call b2o_convert_oscat(handle, status)
    case (137)     ; call b2o_convert_qscat(handle, status)
    case (139)     ; call b2o_convert_ascat(handle, status)
    case (140,147) ; call b2o_convert_metar(handle, status)
    case (142:146) ; call b2o_convert_aircraft(handle, status)
    case (148:149) ; call b2o_convert_aircraft(handle, status)
    case (153)     ; call b2o_convert_mwri_1d(handle, status)
    case (154)     ; call b2o_convert_fy3(handle, status)
    case (156)     ; call b2o_convert_windsat(handle, status)
    case (164)     ; call b2o_convert_paob(handle, status)
    case (165)     ; call b2o_convert_ims(handle, status)
    case (170,172) ; call b2o_convert_synop_land(handle, status)
    case (176,178) ; call b2o_convert_synop_land(handle, status)
    case (180)     ; call b2o_convert_synop_ship(handle, status)
    case (189)     ; call b2o_convert_msg(handle, status)
    case (190)     ; call b2o_convert_asr(handle, status)
    case (201)     ; call b2o_convert_atms(handle, status)
    case (202)     ; call b2o_convert_cris(handle, status)
    case (203)     ; call b2o_convert_smos(handle, status)
    case (205,206) ; call b2o_convert_reo3(handle, status)
    case (207)     ; call b2o_convert_modisaer(handle, status)
    case (208)     ; call b2o_convert_gch1(handle, status)
    case (209)     ; call b2o_convert_gch2(handle, status)
    case (212)     ; call b2o_convert_meris(handle, status)
    case (215)     ; call b2o_convert_gch3(handle, status)
    case (224)     ; call b2o_convert_gmi(handle, status)
    case (228)     ; call b2o_convert_gch4(handle, status)
    case (229)     ; call b2o_convert_gch5(handle, status)
    case (240)     ; call b2o_convert_iasi(handle, status)
    case (250)     ; call b2o_convert_radio_lat_long(handle, status)
    case default   ; status = B2O_UNSUPPORTED_SUBTYPE
    end select 

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine b2o_convert_proc
