#include "b2o_debug.h"

subroutine b2o_check_latlon(handle, status)

    use b2o_internal

    type(b2o_handle_t), intent(in) :: handle
    integer(b2o_int), intent(out) :: status
    type(b2o_table_t), pointer :: hdr
    real(b2o_double), dimension(:), pointer :: lats, lons

    hdr => b2o_table_lookup(handle%tables, "hdr", used_only=.true.)
    call b2o_assert(associated(hdr))

    lats => hdr%data(1:handle%reports,hdr_lat)
    lons => hdr%data(1:handle%reports,hdr_lon)

    status = B2O_SUCCESS

    if (any(lats == ODB_MISSING_REAL)) then
        call b2o_log(handle, B2O_WARNING, "Missing latitude")
        status = B2O_SKIP_MESSAGE
        return
    end if

    if (any(lons == ODB_MISSING_REAL)) then
        call b2o_log(handle, B2O_WARNING, "Missing longitude")
        status = B2O_SKIP_MESSAGE
        return
    end if

    if (any(b2o_round(lats) < -90.d0) .or. any(b2o_round(lats) > 90.d0)) then
        call b2o_log(handle, B2O_WARNING, "Latitude out of range <-90, 90>")
        status = B2O_SKIP_MESSAGE
        return
    endif

    if (any(b2o_round(lons) < -180.d0) .or. any(b2o_round(lons) > 180.d0)) then
        call b2o_log(handle, B2O_WARNING, "Longitude out of range <-180, 180>")
        status = B2O_SKIP_MESSAGE
        return
    endif

end subroutine

subroutine b2o_amend_odb_codes(handle)

    use odbmap_reportype, only : find_obstype_codetype, find_reportype
    use b2o_internal, ignore => b2o_amend_odb_codes

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_table_t), pointer :: table
    integer(b2o_int) :: j, rows
    integer(b2o_int) :: bufrtype
    integer(b2o_int) :: subtype
#ifdef WMONUMB
    integer(b2o_int) :: subtype1,subtype2
#endif
    integer(b2o_int) :: obstype
    integer(b2o_int) :: codetype
    integer(b2o_int) :: sensor
    integer(b2o_int) :: satid
    integer(b2o_int) :: satinst
    integer(b2o_int) :: reportype
    integer(b2o_int) :: groupid
    integer(b2o_int) :: length
    logical :: opened
    logical :: has_sat_table
<<<<<<< HEAD
    real(kind=b2o_double), dimension(:,:), pointer :: hdr, sat
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double), dimension(:,:), pointer :: hdr, sat
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_amend_odb_codes"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    table => b2o_table_lookup(handle%tables, "hdr", used_only=.true.)
    call b2o_assert(associated(table))

    hdr => table%data
    rows = table%rows

    table => b2o_table_lookup(handle%tables, "sat", used_only=.true.)
    has_sat_table = associated(table)

    if (has_sat_table) then
        sat => table%data
    end if

    opened = .false.
    do j = 1, rows

        bufrtype = int(hdr(j,hdr_bufrtype))
        subtype = int(hdr(j,hdr_subtype))
        obstype = int(hdr(j,hdr_obstype))
        codetype = int(hdr(j,hdr_codetype))
        groupid = int(hdr(j,hdr_groupid))
        reportype = int(hdr(j,hdr_reportype))

        if (bufrtype == ODB_MISSING_INT) call codes_get(handle%bufr_id, "dataCategory", bufrtype)
        if (subtype == ODB_MISSING_INT) call codes_get(handle%bufr_id, "dataSubCategory", subtype)
#ifdef WMONUMB
        subtype1=subtype
        subtype2=handle%ksec1(17)
        if (bufrtype == 0 .and. subtype1 >= 0 .and. subtype1 <= 2)    subtype=170
        if (bufrtype == 0 .and. subtype1 == 150 .and. subtype2 == 6)  subtype=170  ! err. French SYNOPs
        if (bufrtype == 0 .and. subtype1 == 151 .and. subtype2 == 6)  subtype=170  ! err. French SYNOPs
        if (bufrtype == 0 .and. subtype1 == 180 .and. subtype2 == 6)  subtype=170  ! err. French SYNOPs
        if (bufrtype == 0 .and. subtype1 == 181 .and. subtype2 == 6)  subtype=170  ! err. French SYNOPs
        if (bufrtype == 0 .and. subtype1 == 242 .and. subtype2 == 6)  subtype=170  ! err. French SYNOPs
        if (bufrtype == 0 .and. subtype1 == 255 .and. subtype2 >= 0 .and. subtype2 <= 2) then
            subtype=170
        endif
        if (bufrtype == 1 .and. subtype1 == 255)   subtype=subtype2
        if (bufrtype == 1 .and. subtype == 0)      subtype=11
        if (bufrtype == 1 .and. subtype1 == 255 .and. subtype2 == 0) subtype=11
        if (bufrtype == 1 .and. subtype1 == 25)    subtype=21
        if (bufrtype == 31 .and. subtype1 == 3)    subtype=21
        if (bufrtype == 2 .and. subtype1 == 255) then
          if (subtype2 == 1)  subtype=112  ! BUFR land pilot
          if (subtype2 == 2)  subtype=113  ! BUFR ship pilot
          if (subtype2 == 4)  subtype=109
          if (subtype2 == 5)  subtype=111
          if (subtype2 == 6)  subtype=111
        endif
        if (bufrtype == 2 .and. subtype1 == 1)  subtype=112 ! BUFR land pilot
        if (bufrtype == 2 .and. subtype1 == 2)  subtype=113 ! BUFR ship pilot
        if (bufrtype == 2 .and. subtype1 == 4)  subtype=109 !may be problematic if TAC-BUFR ?
        if (bufrtype == 2 .and. subtype1 == 5)  subtype=111 ! TEMP SHIP
        if (bufrtype == 2 .and. subtype1 == 6)  subtype=111 ! MOBILE TEMP
        if (bufrtype == 2 .and. subtype1 == 0) then
          if (subtype2 == 1) subtype=112 ! BUFR land pilot
          if (subtype2 == 2) subtype=113 ! BUFR ship pilot
          if (subtype2 == 4) subtype=109 !may be problematic if TAC-BUFR ?
          if (subtype2 == 5) subtype=111 ! TEMP SHIP
        endif
        if (bufrtype == 3 .and. subtype1 == 14 .and. subtype2 == 50) subtype=250 ! radio occultation data
        if (bufrtype == 3 .and. subtype1 == 222) subtype=240  ! IASI from EUMETCast
        if (bufrtype == 4 .and. subtype1 == 255) subtype=146 ! Wigos-AMDAR code (at least at DMI)
        if (bufrtype == 4 .and. subtype1 == 4)   subtype=149
        if (bufrtype == 5 .and. subtype1 == 10)  subtype=87  ! Meteosat-10 AMV 
        if (bufrtype == 12.and. subtype1 == 122) subtype=139 ! ASCAT via KNMI ftp
        if (bufrtype == 21.and. subtype1 == 61)  subtype=201 ! NPP ATMS (preprocessed by AAPP)
#endif

        if (obstype == ODB_MISSING_INT .and. codetype == ODB_MISSING_INT) then
            call find_obstype_codetype(bufrtype, subtype, obstype, codetype, handle%allsky)
        end if

        if (has_sat_table) then
            sensor = int(hdr(j,hdr_sensor))
            satid = int(sat(j,sat_satellite_identifier))
        else
            sensor = ODB_MISSING_INT
            satid = ODB_MISSING_INT
        end if

        if (groupid == ODB_MISSING_INT .and. reportype == ODB_MISSING_INT) then

            satinst = ODB_MISSING_INT
            length = ODB_MISSING_INT

            ! Take into account accumulation length (for rain gauges).
            if (subtype == 126 .and. b2o_is_defined(handle, "blockNumber")) then
                length = b2o_get_int(handle, "blockNumber") * 3600
            end if

            call find_reportype(groupid, satid, bufrtype, subtype, obstype, &
                    & codetype, sensor, reportype, satinst, &
                    & iaccumulation_length=length)
        end if

        hdr(j,hdr_bufrtype) = bufrtype
        hdr(j,hdr_subtype) = subtype
        hdr(j,hdr_obstype) = obstype
        hdr(j,hdr_codetype) = codetype
        hdr(j,hdr_reportype) = reportype
        hdr(j,hdr_groupid) = groupid

        if (has_sat_table) then
            if (sat(j,sat_satellite_instrument) == ODB_MISSING_INT .and. satinst /= -1) then
                sat(j,sat_satellite_instrument) = satinst
            end if
        end if

        if (reportype == ODB_MISSING_INT) then

            if (.not.opened) then
                open(unit=88, form='formatted', file='unknown_reportype', &
                    & status='unknown', position='append')
            end if

            write (88,*) '************************************************'
            write (88,*) '*                                              *'
            write (88,*) '* ERROR! Your reportype is unknown!            *'
            write (88,*) '* Bufrtype  = ', bufrtype
            write (88,*) '* Subtype   = ', subtype
            write (88,*) '* Obstype   = ', obstype
            write (88,*) '* Codetype  = ', codetype
            write (88,*) '* Sensor    = ', sensor
            write (88,*) '* Satellite instrument = ', satinst
            write (88,*) '* Satellite identifier = ', satid
            write (88,*) '* YOUR DATA CANNOT BE USED IN IFS              *'
            write (88,*) '* To fix your problem:                         *'
            write (88,*) '*  - Remove this data from your bufr file      *'
            write (88,*) '*  - Add a new reportype in the ODB governance *'
            write (88,*) '*    database                                  *'
            write (88,*) '*                                              *'
            write (88,*) '* PLEASE CONTACT THE ODB GOVERNANCE GROUP      *'
            write (88,*) '*                                              *'
            write (88,*) '************************************************'

            opened = .true.
        end if
    end do

    if (opened) close(88)

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_amend_sequence_number(handle)

    use b2o_internal, ignore => b2o_amend_sequence_number

    implicit none
    type(b2o_handle_t), intent(inout), target :: handle
    type(b2o_context_t), pointer :: context
    type(b2o_table_t), pointer :: table
<<<<<<< HEAD
    integer(kind=b2o_int) :: i, seqno, seqno_offset
    real(kind=b2o_hookt) :: hook_handle
=======
    integer(b2o_int) :: i, seqno_offset
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_amend_sequence_number"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    table => b2o_table_lookup(handle%tables, "hdr", used_only=.true.)
    call b2o_assert(associated(table))

    context => handle%context

    if (table%data(1,hdr_seqno) == ODB_MISSING_INT) then

        seqno_offset = 0
        if (associated(context%subsets_per_pool)) then
            seqno_offset = sum(context%subsets_per_pool(1:context%pool_number-1))
        end if

        do i = 1, table%rows
            table%data(i,hdr_seqno) = handle%seqno + seqno_offset
            handle%seqno = handle%seqno + 1
        end do

    else ! overriden seqno (e.g. in radio_lat_long)

        seqno_offset = handle%seqno - 1
        do i = 1, table%rows
            table%data(i,hdr_seqno) = table%data(i,hdr_seqno) + seqno_offset
            handle%seqno = handle%seqno + 1
        end do

    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_amend_entry_number(handle)

    use b2o_internal, ignore => b2o_amend_entry_number

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_table_t), pointer :: table
<<<<<<< HEAD
    integer(kind=b2o_int) :: entryno
    integer(kind=b2o_int) :: i, j, k
    real(kind=b2o_hookt) :: hook_handle
=======
    integer(b2o_int) :: entryno
    integer(b2o_int) :: i, j, k
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_amend_entry_number"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    table => b2o_table_lookup(handle%tables, "body", used_only=.true.)
    call b2o_assert(associated(table))

    if (table%data(1,body_entryno) == ODB_MISSING_INT) then
        k = 1
        do i = 1, handle%reports
            entryno = 1
            do j = 1, handle%entries(i)
                table%data(k,body_entryno) = entryno
                entryno = entryno + 1
                k = k + 1
            end do
        end do
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_amend_subset_number(handle)

    use b2o_internal, ignore => b2o_amend_subset_number

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_table_t), pointer :: table
    integer(b2o_int) :: i, n_input_subsets
    logical :: already_set
<<<<<<< HEAD
    real(kind=b2o_hookt) :: hook_handle
=======
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_amend_subset_number"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    table => b2o_table_lookup(handle%tables, "hdr", used_only=.true.)
    call b2o_assert(associated(table))

    ! Set the subset number only if there is more than one subset
    ! in the current message. Be careful not to override subset numbers
    ! that were set explicitly in the corverter (e.g. IMS thinning).

    already_set = any(table%data(1:handle%reports,hdr_subsetno) /= ODB_MISSING_INT)

    ! Note that the number of subsets might have been modified (e.g. GPSRO batching).
    call codes_get(handle%bufr_id, "numberOfSubsets", n_input_subsets)

    if (n_input_subsets > 1 .and..not.already_set) then
        do i = 1, handle%reports
            table%data(i,hdr_subsetno) = i
        end do
    end if

    if (lhook) call dr_hook(hook_label, 1, hook_handle)

end subroutine

subroutine b2o_amend_links(handle)

    use b2o_internal, ignore => b2o_amend_links

    implicit none
    type(b2o_handle_t), intent(inout) :: handle
    type(b2o_table_t), pointer :: parent, child
    type(b2o_link_t), pointer :: link
<<<<<<< HEAD
    integer(kind=b2o_int) :: j, length, last_length
    real(kind=b2o_hookt) :: hook_handle
=======
    integer(b2o_int) :: j
    real(b2o_double) :: hook_handle
>>>>>>> mf-CY46T1_bf.02
    character(len=*), parameter :: hook_label = "b2o_amend_links"

    if (lhook) call dr_hook(hook_label, 0, hook_handle)

    link => handle%links
    do while (associated(link))

        parent => link%parent
        child => link%child

        if (.not.(associated(parent).and.associated(child))) exit

        if (parent%is_used.and.child%is_used) then

            select case(child%kind)
            case (B2O_KIND_HEADER)
                do j = 1, parent%rows
                    parent%data(j,link%offset_index) = link%offset
                    parent%data(j,link%length_index) = 1
                    link%offset = link%offset + 1
                end do
            case (B2O_KIND_BODY)
                do j = 1, parent%rows
                    parent%data(j,link%offset_index) = link%offset
                    parent%data(j,link%length_index) = handle%entries(j)
                    link%offset = link%offset + handle%entries(j)
                end do
            case default
                call b2o_assert(.false.)
            end select

        end if
        link => link%next
    end do

    if (lhook) call dr_hook(hook_label, 1, hook_handle)
    
end subroutine
