MODULE adm_write_ascii_data
  !  #[ Description
  !---------------------------------------------------
  ! a module to manage the writing and reading of the
  ! ascii data produced for the ADM_gs2 test database
  ! (format is as suggested in the email by Ad Stoffelen
  !  d.d. 19-04-2004 to Ines Leike)
  !---------------------------------------------------
  !    Written by:  J. de Kloe, KNMI.
  !    created:     06-Oct-2004
  !
  ! Modifications:
  ! 01-Apr-2005 J. de Kloe   small fileformat change
  ! 10-Sep-2013 J. de Kloe   contributed to the L2BP software package
  ! 10-Sep-2013 J. de Kloe   updated to use 8 byte reals and added ParKind1
  ! 11-Sep-2013 J. de Kloe   replace all stops by proper error_flag checks
  ! 25-Feb-2014 J. de Kloe   some clean-ups
  !
  !---------------------------------------------------
  !  #]
  !  #[ Modules used

  ! support modules
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE LunManager, only: get_lun, free_lun
  USE numerics, only: r8_, missing_indicator_integer, &
                      missing_indicator_real, missing_int, missing_real
  USE ErrorHandler, only: no_error, error_opening_file, error_programming, &
                          error_writing_file
  !  #]
  !  #[ Variables and parameters
  IMPLICIT NONE

  logical, save, private :: verbose         = .false.

  character, parameter :: sep_space = ' '
  character, parameter :: sep_comma = ','

  character, save :: separator = sep_space

  TYPE asciidata_file_descriptor
     private
     logical            :: file_is_open
     integer            :: fileunit
     character(len=256) :: opened_filename
     logical            :: use_readmode
     logical            :: use_writemode
     logical            :: use_append
     character(len=15)  :: openmode
     logical            :: allow_overwrite
  END TYPE asciidata_file_descriptor

  TYPE max_charsize_item_type
     integer :: abbrev
     integer :: name
     integer :: phys_unit
     integer :: dataformat
     integer :: data
  END TYPE max_charsize_item_type

  integer, parameter :: datatype_real     = 1
  integer, parameter :: datatype_integer  = 2
  integer, parameter :: datatype_real_exp = 3

  TYPE output_item_type
     character(len=10) :: abbrev      ! filled by: add_item_to_list
     character(len=40) :: name        ! filled by: add_item_to_list
     character(len=10) :: phys_unit   ! filled by: add_item_to_list
     character(len=10) :: dataformat  ! filled by: add_item_to_list
     character(len=10) :: data        
     integer           :: datatype    ! guessed by: add_item_to_list
     integer           :: format_size ! guessed by: add_item_to_list
     integer           :: int_data
     real(r8_)         :: real_data
     integer           :: missing_int_data
     real(r8_)         :: missing_real_data
  END TYPE output_item_type
  
  TYPE output_list_type
     integer :: list_size
     integer :: nr_of_added_items
     TYPE(output_item_type), dimension(:), pointer :: item
     TYPE(max_charsize_item_type) :: max_item_charsize
  END TYPE output_list_type

  !  #]
  !  #[ interface statements
  ! overload the subroutine fill_list_item to accept 2 types of numbers
  interface fill_list_item
     module procedure fill_list_item_int,fill_list_item_real
  end interface
  !  #]
CONTAINS ! routines to handle the data in this module
  !-------------------------------- general code for this module
  subroutine init_adm_write_module(set_verbose,set_separator)
    !  #[
    logical, intent(in) :: set_verbose
    character, optional :: set_separator

    IF (set_verbose) THEN
       print *,"setting verbose switch"
       verbose = .true.
    ELSE
       ! don't print this, since the user wants non-verbose !!
       !print *,"unsetting verbose switch"
       verbose = .false.
    END IF

    if (present(set_separator)) then
       separator = set_separator
    end if

  end subroutine init_adm_write_module
    !  #]
  !-------------------------------- ascii file descriptor related code
  subroutine init_asciidata_file_descriptor(fd)
    !  #[
    TYPE(asciidata_file_descriptor), intent(out) :: fd

    ! set all elements of this structy to a default value
    fd%file_is_open    = .false.
    fd%fileunit        = -1
    fd%opened_filename = ""
    fd%use_readmode    = .false.
    fd%use_writemode   = .false.
    fd%use_append      = .false.
    fd%openmode        = ""
    fd%allow_overwrite = .false.
    
  end subroutine init_asciidata_file_descriptor
    !  #]
  subroutine open_ascii_file(fd, filename, error_flag, readmode, writemode,&
                             overwrite, append)
    !  #[
    ! subroutine parameters
    character(len=*),  intent(in) :: filename
    integer,           intent(out) :: error_flag
    logical, optional, intent(in) :: readmode
    logical, optional, intent(in) :: writemode
    logical, optional, intent(in) :: overwrite
    logical, optional, intent(in) :: append
    TYPE(asciidata_file_descriptor), intent(out) :: fd

    ! local parameters and variables
    character(len=8) :: open_status, open_action, open_position
    logical          :: exists

    error_flag = no_error

    ! init
    call init_asciidata_file_descriptor(fd)

    ! handle optional parameters
    IF (present(readmode)) THEN
       IF (readmode) THEN
          fd%use_readmode = .true.
          fd%openmode     = "reading"
          open_status  = 'old' 
          open_action  = 'read' 
       ELSE
          fd%use_readmode = .false.
       END IF
    END IF

    IF (present(writemode)) THEN
       IF (writemode) THEN
          fd%use_writemode = .true.
          fd%openmode      = "writing"
          open_status   = 'new'
          open_action   = 'write' 
       ELSE
          fd%use_writemode = .false.
       END IF
    END IF

    IF (present(overwrite)) THEN
       IF (overwrite) THEN
          fd%allow_overwrite = .true.
          IF (fd%use_writemode) THEN
             fd%openmode      = "(over)writing"
             open_status = 'replace'
             open_action = 'write' 
          ELSE
             print *,"overwrite setting has no effect when reading a file"
          END IF
       ELSE
          fd%allow_overwrite = .false.
       END IF
    END IF

    open_position = 'unused'
    IF (present(append)) THEN
       IF (append) THEN
          fd%use_append = .true.
          IF (fd%use_writemode) THEN
             fd%openmode      = "appending"

             ! check if there is an existing file to append to
             inquire(file=filename,exist=exists)
             IF (exists) THEN
                open_status   = 'old'
                open_action   = 'write' 
                open_position = 'append'
             ELSE
                open_status   = 'new'
                open_action   = 'write' 
             ENDIF
          ELSE
             print *,"append setting has no effect when reading a file"
          END IF
       ELSE
          fd%use_append = .false.
       END IF
    END IF

    IF ( (.not. fd%use_readmode) .and. (.not. fd%use_writemode) ) THEN
       print *,"ERROR: wrong usage of subroutine open_ascii_file()"
       print *,"one of the optional parameters: readmode OR writemode"
       print *,"should be applied."
       print *,"The overwrite and append switches are optional."
       print *,"Usage: call open_ascii_file(ascii_file_descriptor,filename "
       print *,"                            [,readmode] [,writemode]"
       print *,"                            [,overwrite] [,append])"
       print *,"quitting the program ..."
       error_flag = error_opening_file
       return
    END IF

    IF (fd%use_writemode) THEN
       IF (fd%file_is_open .and. .not. fd%use_append) THEN
          print *,"WARNING: file ",trim(fd%opened_filename)
          print *,"is already open for ",trim(fd%openmode)
          print *,"Opening multiple output files is not yet implemented"
          print *,"quitting the program ..."
          error_flag = error_opening_file
          return
       END IF
    END IF

    IF (verbose) print *,'opening file: ',trim(filename),&
                         ' for ',trim(fd%openmode),&
                         ' ADM_gs2 testdatabase results'

    fd%fileunit = get_lun()

    IF (open_position .eq. "unused") THEN
       open(unit=fd%fileunit,file=trim(filename),&
            status=open_status,action=open_action,&
            form="FORMATTED",ERR=99)
    ELSE
       open(unit=fd%fileunit,file=trim(filename),&
            status=open_status,action=open_action,&
            position=open_position,&
            form="FORMATTED",ERR=99)
    END IF

    ! success
    fd%file_is_open = .true.
    IF (len(filename) .le. len(fd%opened_filename)) THEN
       fd%opened_filename = filename
    ELSE
       fd%opened_filename = "filename is too long to be stored"
    END IF

    return

    !*** display error and stop if no file could be made
99  print *,"ERROR in subroutine open_ascii_file()"
    PRINT *,"while creating the output file:  ",trim(filename)
    print *,"there is probably already a file with this name !!"
    print *,"*** ... quitting ... ***"
    error_flag = error_opening_file
    return

  end subroutine open_ascii_file
    !  #]
  subroutine close_ascii_file(fd, error_flag)
    !  #[
    TYPE(asciidata_file_descriptor), intent(inout) :: fd
    integer, intent(out) :: error_flag

    error_flag = no_error

    IF (.not. fd%file_is_open) THEN
       print *,"ERROR: no file seems to be open for writing"
       print *,"so closing it makes no sence ..."
       print *,"quitting the program ..."
       error_flag = error_programming
       return
    END IF
    
    IF (verbose) print *,"closing file: ",trim(fd%opened_filename)

    close(fd%fileunit)
    CALL free_lun(fd%fileunit)

    fd%fileunit        = -1
    fd%opened_filename = ""
    fd%file_is_open    = .false.

    return

  end subroutine close_ascii_file
    !  #]
  !-------------------------------- item list related code
  subroutine init_list_item(item)
    !  #[
    TYPE(output_item_type) :: item
    item%abbrev        = ""
    item%name          = ""
    item%phys_unit     = ""
    item%dataformat    = ""
    item%data          = ""
    item%datatype      = -1
    item%format_size   = -1
    item%int_data      = missing_indicator_integer
    item%real_data     = missing_indicator_real
    item%missing_int_data  = 0  ! 0 means no missing nr is used
    item%missing_real_data = 0. ! 0. means no missing nr is used
  end subroutine init_list_item
    !  #]
  subroutine init_max_charsize_item_type(max_item_charsize)
    !  #[
    TYPE(max_charsize_item_type), intent(out) :: max_item_charsize

    max_item_charsize%abbrev        = -1
    max_item_charsize%name          = -1
    max_item_charsize%phys_unit     = -1
    max_item_charsize%dataformat    = -1
    max_item_charsize%data          =  1 ! to enable printing in case of no data

  end subroutine init_max_charsize_item_type
    !  #]
  subroutine init_output_list(list, nr_of_items)
    !  #[
    TYPE(output_list_type), intent(out) :: list
    integer, intent(in)                 :: nr_of_items

    ! local variables
    integer :: i

    IF (verbose) &
         print *,"initialising list to hold ",nr_of_items," items"
    
    list%nr_of_added_items = 0
    list%list_size = nr_of_items
    allocate(list%item(nr_of_items))
    DO i=1,nr_of_items
       call init_list_item(list%item(i))
    END DO

    call init_max_charsize_item_type(list%max_item_charsize)

  end subroutine init_output_list
    !  #]
  subroutine destroy_output_list(list)
    !  #[
    TYPE(output_list_type), intent(out) :: list

    if (associated(list%item)) deallocate(list%item)
    list%nr_of_added_items = -1
    list%list_size         = -1
  end subroutine destroy_output_list
    !  #]
  subroutine add_item_to_list(list,item_nr,name,abbrev,phys_unit,dataformat,&
                              error_flag, missing_int, missing_real)
    !  #[
    TYPE(output_list_type), intent(inout) :: list
    integer,          intent(in) :: item_nr
    character(len=*), intent(in) :: abbrev
    character(len=*), intent(in) :: name
    character(len=*), intent(in) :: phys_unit
    character(len=*), intent(in) :: dataformat
    integer, intent(out) :: error_flag

    integer,   optional, intent(in) :: missing_int
    real(r8_), optional, intent(in) :: missing_real

    ! local variables
    integer :: format_size 
    character(len=25) :: tmp_data

    error_flag = no_error

    ! check if item_nr has a valid value
    IF ( (item_nr .le. 0) .or. (item_nr .gt. list%list_size) ) THEN
       print *,"invalid value for item_nr : ",item_nr
       print *,"for the current list, it should be"
       print "(a,i3,a)","in the range [1 ... ",list%list_size,"]"
       error_flag = error_programming
       return
    END IF

    ! check if this item is already in use
    IF (len_trim(list%item(item_nr)%abbrev) .ne. 0) THEN
       print *,"ERROR in subroutine add_item_to_list():"
       print *,"this list item is already in use,"
       print *,"redefining it is not allowed in the current implementation."

       !print *,"item_nr,name,abbrev,phys_unit,dataformat = "
       !print *,item_nr,name,abbrev,phys_unit,dataformat
       !print *,"list%item(item_nr)%abbrev = ",list%item(item_nr)%abbrev
       !print *,"len_trim(list%item(item_nr)%abbrev) = ",&
       !     len_trim(list%item(item_nr)%abbrev)
       error_flag = error_programming
       return
    END IF

    list%item(item_nr)%abbrev        = abbrev
    list%item(item_nr)%name          = name
    list%item(item_nr)%phys_unit     = phys_unit
    list%item(item_nr)%dataformat    = dataformat

! "e8.1e3"

    select case (list%item(item_nr)%dataformat(1:1))
    case('i','I')
       list%item(item_nr)%datatype = datatype_integer
    case('f','F')
       list%item(item_nr)%datatype = datatype_real 
    case('e','E')
       list%item(item_nr)%datatype = datatype_real_exp
    case default
       print *,"ERROR in add_item_to_list():"
       print *,"datatype for this format is not yet implemented:",&
            trim(dataformat)
       print *,"if needed, use this as a testcase to do so ..."
       error_flag = error_programming
       return
    end select

    ! copy this size from the format description
    format_size = -1
    if (list%item(item_nr)%datatype .eq. datatype_integer) then
       ! pos 1 .eq. 'i' .or. 'I'
       ! pos 2 and maybe pos3 .eq. the size
       if (len_trim(dataformat) .eq. 2) then
          format_size = ichar(dataformat(2:2)) - ichar('0')
       end if
       if (len_trim(dataformat) .eq. 3) then
          format_size = 10 * (ichar(dataformat(2:2)) - ichar('0')) + &
                             (ichar(dataformat(3:3)) - ichar('0'))
       endif
    end if

    if (list%item(item_nr)%datatype .eq. datatype_real) then
       ! pos 1 .eq. 'f' or 'F'
       ! pos 2 and maybe 3 .eq. the size
       ! pos 3 or 4 eq. '.'
       if (dataformat(3:3) .eq. '.') then
          format_size = ichar(dataformat(2:2)) - ichar('0')
       end if
       if (dataformat(4:4) .eq. '.') then
          format_size = 10 * (ichar(dataformat(2:2)) - ichar('0')) + &
                             (ichar(dataformat(3:3)) - ichar('0'))
       end if
    end if

    if (list%item(item_nr)%datatype .eq. datatype_real_exp) then
       ! pos 1 .eq. 'e' or 'E'
       ! pos 2 may be 'n' for enginering, (not yet implemented)
       !           or 's' for scientific  (not yet implemented)
       ! if only 'e' is given:
       !    pos 2 and maybe 3 .eq. the size
       !    pos 3 or 4 eq. '.'
       ! if only 'en' ot 'es' is given:
       !    pos 3 and maybe 4 .eq. the size
       !    pos 4 or 5 eq. '.'
       if ( (dataformat(2:2) .ne. 's') .and. &
            (dataformat(2:2) .ne. 'n')       ) then
          if (dataformat(3:3) .eq. '.') then
             format_size = ichar(dataformat(2:2)) - ichar('0')
          end if
          if (dataformat(4:4) .eq. '.') then
             format_size = 10 * (ichar(dataformat(2:2)) - ichar('0')) + &
                                (ichar(dataformat(3:3)) - ichar('0'))
          end if
       else
          if (dataformat(4:4) .eq. '.') then
             format_size = ichar(dataformat(3:3)) - ichar('0')
          end if
          if (dataformat(5:5) .eq. '.') then
             format_size = 10 * (ichar(dataformat(3:3)) - ichar('0')) + &
                                (ichar(dataformat(4:4)) - ichar('0'))
          end if
       end if
    end if

    IF ((format_size .le. -1) .or. (format_size .gt. 99)) THEN
       print *,"ERROR in fill_list_item_int():"
       print *,"could not determine the size of this format..."
       print *,"format: ",list%item(item_nr)%dataformat
       error_flag = error_programming
       return
    END IF
    !print *,"found formatsize = ",format_size," format: ",trim(dataformat)
    list%item(item_nr)%format_size = format_size

    if (present(missing_int)) then
       if (list%item(item_nr)%datatype .eq. datatype_integer) then
          ! 0 means no missing nr is used
          list%item(item_nr)%missing_int_data  = missing_int

          write(tmp_data,"("//list%item(item_nr)%dataformat//")") missing_int
          list%max_item_charsize%data = &
               max(list%max_item_charsize%data, len_trim(tmp_data) )

       else
          print *,"ERROR in add_item_to_list()"
          print *,"adding an integer missing specification is only possible"
          print *,"for integer data !!!"
          print *,"missing_int = ",missing_int
          error_flag = error_programming
          return
       end if
    end if

    if (present(missing_real)) then
       if ( (list%item(item_nr)%datatype .eq. datatype_real) .or. &
            (list%item(item_nr)%datatype .eq. datatype_real_exp)   ) then
          ! 0. means no missing nr is used
          list%item(item_nr)%missing_real_data  = missing_real 

          write(tmp_data,"("//list%item(item_nr)%dataformat//")") missing_real
          list%max_item_charsize%data = &
               max(list%max_item_charsize%data, len_trim(tmp_data) )

       else
          print *,"ERROR in add_item_to_list()"
          print *,"adding a real missing specification is only possible"
          print *,"for real data !!!"
          print *,"missing_real = ",missing_real
          error_flag = error_programming
          return
       end if
    end if

    ! determine max size of name, abbrev etc. 
    ! to enable neater printing in columns
    
    list%max_item_charsize%abbrev = &
         max(list%max_item_charsize%abbrev, len_trim(abbrev))
    list%max_item_charsize%name = &
         max(list%max_item_charsize%name, len_trim(name))
    list%max_item_charsize%phys_unit = &
         max(list%max_item_charsize%phys_unit, len_trim(phys_unit))
    list%max_item_charsize%dataformat = &
         max(list%max_item_charsize%dataformat, len_trim(dataformat))

    list%nr_of_added_items = list%nr_of_added_items + 1

  end subroutine add_item_to_list
    !  #]
  subroutine fill_list_item_int(list,item_nr, value_in, error_flag)
    !  #[
    TYPE(output_list_type), intent(inout) :: list
    integer, intent(in) :: item_nr
    integer, intent(in) :: value_in
    integer, intent(out) :: error_flag

    ! local variables
    integer :: temp_value

    error_flag = no_error
    temp_value = value_in

    ! check whether this item was already defined
    IF (len_trim(list%item(item_nr)%abbrev) .eq. 0) THEN
       print *,"ERROR in fill_list_item_int()"
       print *,"an item must be defined first with the"
       print *,"subroutine add_item_to_list() before using it !!!"
       print *,"item_nr = ",item_nr
       error_flag = error_programming
       return
    END IF

    ! check if add_item_to_list guessed the type correctly
    IF (list%item(item_nr)%datatype .ne. datatype_integer) THEN
       print *,"ERROR in fill_list_item_int():"
       print *,"the type for this item does not seem to be integer !!"
       error_flag = error_programming
       return
    END IF

    ! check if the data has the default missing value, and change it into
    ! the specified missing value, if defined
    IF (missing_int(value_in)) THEN
       IF (list%item(item_nr)%missing_int_data .eq. 0) THEN
          print *,"ERROR in fill_list_item_int()"
          print *,"no missing value for this item has been defined,"
          print *,"so using missing values is not yet possible"
          error_flag = error_programming
          return
       END IF

       IF (verbose) print *,"converting integer to missing integer value"
       temp_value = list%item(item_nr)%missing_int_data
    END IF

    IF (verbose) print *,"adding integer to the list"
    write(list%item(item_nr)%data,&
         "("//list%item(item_nr)%dataformat//")") temp_value
    list%item(item_nr)%int_data = temp_value

    list%max_item_charsize%data = &
         max(list%max_item_charsize%data, len_trim(list%item(item_nr)%data) )
    
  end subroutine fill_list_item_int
    !  #]
  subroutine fill_list_item_real(list,item_nr, value_in, error_flag)
    !  #[
    TYPE(output_list_type), intent(inout) :: list
    integer,   intent(in) :: item_nr
    real(r8_), intent(in) :: value_in
    integer, intent(out) :: error_flag

    ! local variables
    real(r8_) :: temp_value
    real(r8_), parameter :: eps = 1.e-10_r8_

    temp_value = value_in
    error_flag = no_error

    ! check whether this item was already defined
    IF (len_trim(list%item(item_nr)%abbrev) .eq. 0) THEN
       print *,"ERROR in fill_list_item_real()"
       print *,"an item must be defined first with the"       
       print *,"subroutine add_item_to_list() before using it !!!"
       print *,"item_nr = ",item_nr
       error_flag = error_programming
       return
    END IF

    ! check if add_item_to_list guessed the type correctly
    IF ( (list%item(item_nr)%datatype .ne. datatype_real) .and. &
         (list%item(item_nr)%datatype .ne. datatype_real_exp)   ) THEN
       print *,"ERROR in fill_list_item_real():"
       print *,"the type for this item does not seem to be real !!"
       print *,"or real with exponent !!"
       error_flag = error_programming
       return
    END IF

    ! check if the data has the default missing value, and change it into
    ! the specified missing value, if defined
    IF (missing_real(value_in)) THEN
       IF (abs(list%item(item_nr)%missing_real_data) .lt. eps) THEN
          print *,"ERROR in fill_list_item_real()"
          print *,"no missing value for this item has been defined,"
          print *,"so using missing values is not yet possible"
          error_flag = error_programming
          return
       END IF

       IF (verbose) print *,"converting real to missing real value"
       temp_value = list%item(item_nr)%missing_real_data
    END IF

    IF (verbose) print *,"adding real to the list"
    write(list%item(item_nr)%data,&
          "("//list%item(item_nr)%dataformat//")") temp_value
    list%item(item_nr)%real_data = temp_value

    list%max_item_charsize%data = &
         max(list%max_item_charsize%data, len_trim(list%item(item_nr)%data) )

  end subroutine fill_list_item_real
    !  #]
  subroutine print_all_list_items(list, error_flag)
    !  #[
    TYPE(output_list_type), intent(in) :: list    
    integer, intent(out) :: error_flag

    ! local variables
    integer :: i

    error_flag = no_error
    
    print "(a,i3,a)","this list contains ",list%nr_of_added_items," items"
    DO i=1,list%list_size
       ! check if this item is in use, if not don't print it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          write(*,"(i3,a)",advance='NO') i," : "
          call print_list_item(list,i,error_flag)
          if (error_flag .ne. no_error) return
       END IF
    END DO
  end subroutine print_all_list_items
    !  #]
  subroutine print_list_item(list,item_nr,error_flag)
    !  #[
    TYPE(output_list_type), intent(in) :: list
    integer, intent(in) :: item_nr
    integer, intent(out) :: error_flag

    ! local variables
    integer            :: formatsize
    character(len=256) :: printformat
    character(len=256) :: missing_data_str
    integer            :: tmp_size1, tmp_size2, tmp_size3
    integer            :: tmp_size4, tmp_size5, tmp_size6
    character(len=1), dimension(:), allocatable :: temp_string

    error_flag = no_error

    ! construct the appropriate format
    tmp_size1 = len(" : ")
    tmp_size2 = len(" = ")
    tmp_size3 = len(" [") 
    tmp_size4 = len("] (") 
    tmp_size5 = len(") (missing = ")
    tmp_size6 = len(")") 
    formatsize = list%max_item_charsize%name       + tmp_size1 + &
                 list%max_item_charsize%abbrev     + tmp_size2 + &
                 list%max_item_charsize%phys_unit  + tmp_size3 + &
                 list%max_item_charsize%data       + tmp_size4 + &
                 list%max_item_charsize%dataformat + tmp_size5 + &
                 list%max_item_charsize%data       + tmp_size6

    allocate(temp_string(formatsize))

    write(printformat,"(12(a2,i2.2),a1)",err=998) &
         "(a",list%max_item_charsize%name,&
         ",a",tmp_size1,&         
         ",a",list%max_item_charsize%abbrev,&
         ",a",tmp_size2,&
         ",a",list%max_item_charsize%data,&
         ",a",tmp_size3,&
         ",a",list%max_item_charsize%phys_unit,&
         ",a",tmp_size4,&
         ",a",list%max_item_charsize%dataformat,&
         ",a",tmp_size5,&
         ",a",list%max_item_charsize%data,&
         ",a",tmp_size6,&
         ")"
         
    missing_data_str="undefined"
    if (list%item(item_nr)%datatype .eq. datatype_integer) then
       write(missing_data_str,&
            "("//list%item(item_nr)%dataformat//")",err=999) &
            list%item(item_nr)%missing_int_data
    end if
    if ( (list%item(item_nr)%datatype .eq. datatype_real) .or. &
         (list%item(item_nr)%datatype .eq. datatype_real_exp)  ) then
       write(missing_data_str,&
            "("//list%item(item_nr)%dataformat//")",err=999) &
            list%item(item_nr)%missing_real_data
    end if

    print printformat,trim(list%item(item_nr)%name),          " : ",&
                      trim(list%item(item_nr)%abbrev),        " = ",&
                      trim(list%item(item_nr)%data),          " [", &
                      trim(list%item(item_nr)%phys_unit),     "] (",&
                      trim(list%item(item_nr)%dataformat),    ") (missing = ", &
                      trim(missing_data_str),                 ")"

    return

998 print *,"Error writing to printformat ..."
    error_flag = error_programming
    return

999 print *,"Error writing to missing_data_str ..."
    error_flag = error_programming
    return

  end subroutine print_list_item
    !  #] 
  !-------------------------------- combined list and filedescriptor code
  subroutine write_list_header(fd, list, error_flag)
    !  #[
    TYPE(asciidata_file_descriptor), intent(in) :: fd
    TYPE(output_list_type),          intent(in) :: list    
    integer, intent(out) :: error_flag
    
    ! local variables
    integer :: i
    logical :: is_first_item_to_be_printed
    character(len=256) :: missing_data_str

    error_flag = no_error
    
    ! test if the file is open
    IF (.not. fd%file_is_open) THEN
       print *,"Error: in write_list_header:"
       print *,"Error: file has not yet been opened"
       print *,"Error: so writing is not possible"
       error_flag = error_programming
       return
    END IF

    ! test if the file is open for writing
    IF (fd%use_readmode) THEN
       print *,"Error: in write_list_header:"
       print *,"Error: file is opened in readmode"
       print *,"Error: so writing is not possible"
       error_flag = error_programming
       return
    END IF

    ! first write the nr of items to the file
    write(fd%fileunit,"(a,i3)",err=999) &
         "# nr. of items: ",list%nr_of_added_items

    ! then write all item abbreviations to the file
    write(fd%fileunit,"(a)",advance='NO',err=999) "# items: "
    is_first_item_to_be_printed = .true.
    DO i=1,list%list_size
       ! check if this item is in use, if not don't print it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          IF (is_first_item_to_be_printed) THEN
             is_first_item_to_be_printed = .false.
          ELSE
             ! for all but the first item, add a comma and a space
             write(fd%fileunit,"(a)",advance='NO',err=999) ", "
          END IF
          write(fd%fileunit,"(a)",advance='NO',err=999) &
               trim(list%item(i)%abbrev)
       END IF
    END DO
    ! end the line
    write(fd%fileunit,"(a)",err=999) " "

    ! then write all physics-units to the file
    write(fd%fileunit,"(a)",advance='NO',err=999) "# unit: "
    is_first_item_to_be_printed = .true.
    DO i=1,list%list_size
       ! check if this item is in use, if not don't print it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          IF (is_first_item_to_be_printed) THEN
             is_first_item_to_be_printed = .false.
          ELSE
             ! for all but the first item, add a comma and a space
             write(fd%fileunit,"(a)",advance='NO',err=999) ", "
          END IF
          write(fd%fileunit,"(a)",advance='NO',err=999) &
               trim(list%item(i)%phys_unit)
       END IF
    END DO
    ! end the line
    write(fd%fileunit,"(a)",err=999) " "

    ! then write all formats to the file
    write(fd%fileunit,"(a)",advance='NO',err=999) "# format: ("
    is_first_item_to_be_printed = .true.
    DO i=1,list%list_size
       ! check if this item is in use, if not don't print it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          IF (is_first_item_to_be_printed) THEN
             is_first_item_to_be_printed = .false.
          ELSE
             ! for all but the first item, add a comma
             ! and a 1x descriptor to read the separator
             ! (usually a space or a comma)
             write(fd%fileunit,"(a)",advance='NO',err=999) ",1x,"
          END IF
          write(fd%fileunit,"(a)",advance='NO',err=999) &
               trim(list%item(i)%dataformat)
       END IF
    END DO
    ! end the line
    write(fd%fileunit,"(a)",err=999) ")"

    ! then write all missing definitions to the file
    write(fd%fileunit,"(a)",advance='NO',err=999) "# missing values: "
    is_first_item_to_be_printed = .true.
    DO i=1,list%list_size
       ! check if this item is in use, if not don't print it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          IF (is_first_item_to_be_printed) THEN
             is_first_item_to_be_printed = .false.
          ELSE
             ! for all but the first item, add a comma and a space
             write(fd%fileunit,"(a)",advance='NO',err=999) ", "
          END IF

          missing_data_str="undefined"
          if (list%item(i)%datatype .eq. datatype_integer) then
             write(missing_data_str,"("//list%item(i)%dataformat//")",err=998) &
                  list%item(i)%missing_int_data
          end if
          if ( (list%item(i)%datatype .eq. datatype_real) .or. &
               (list%item(i)%datatype .eq. datatype_real_exp)  ) then
             write(missing_data_str,"("//list%item(i)%dataformat//")",err=998) &
                 list%item(i)%missing_real_data
          end if

          write(fd%fileunit,"(a)",advance='NO',err=999) trim(missing_data_str)
       END IF
    END DO
    ! end the line
    write(fd%fileunit,"(a)",err=999) " "

    ! write the separator character used for writing this list
    write(fd%fileunit,"(a24,a1,a1)",err=999) &
         "# separator character: '",separator,"'"

    return

998 print *,"Error writing to missing_data_str ..."
    error_flag = error_programming
    return

999 print *,"Error writing to file ..."
    error_flag = error_writing_file
    return

  end subroutine write_list_header
    !  #]
  subroutine write_all_list_items(fd, list, error_flag)
    !  #[
    TYPE(asciidata_file_descriptor), intent(in) :: fd
    TYPE(output_list_type),          intent(in) :: list    
    integer, intent(out) :: error_flag

    ! local variables
    integer :: i
    logical :: is_first_printed_item

    error_flag = no_error

    ! test if the file is open
    IF (.not. fd%file_is_open) THEN
       print *,"Error: in write_all_list_items:"
       print *,"Error: file has not yet been opened"
       print *,"Error: so writing is not possible"
       error_flag = error_programming
       return
    END IF

    ! test if the file is open for writing
    IF (fd%use_readmode) THEN
       print *,"Error: in write_all_list_items:"
       print *,"Error: file is opened in readmode"
       print *,"Error: so writing is not possible"
       error_flag = error_programming
       return
    END IF

    is_first_printed_item = .true.
    DO i=1,list%list_size
       ! check if this item is in use, if not don't print it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          if (.not. is_first_printed_item) then 
             write(fd%fileunit,"(a)",advance='NO',err=999) separator
          end if
          write(fd%fileunit,"(a)",advance='NO',err=999) trim(list%item(i)%data)
          is_first_printed_item = .false.
       END IF
    END DO
    ! end the line
    write(fd%fileunit,"(a)",err=999) " "

    return

999 print *,"Error writing to file ..."
    error_flag = error_writing_file
    return

  end subroutine write_all_list_items
    !  #]
  subroutine write_text(fd,text,error_flag)
    !  #[
    TYPE(asciidata_file_descriptor), intent(in) :: fd
    character(len=*), intent(in) :: text
    integer, intent(out) :: error_flag

    error_flag = no_error

    ! test if the file is open
    IF (.not. fd%file_is_open) THEN
       print *,"Error: in write_text:"
       print *,"Error: file has not yet been opened"
       print *,"Error: so writing is not possible"
       error_flag = error_programming
       return
    END IF

    ! test if the file is open for writing
    IF (fd%use_readmode) THEN
       print *,"Error: in write_text:"
       print *,"Error: file is opened in readmode"
       print *,"Error: so writing is not possible"
       error_flag = error_programming
       return
    END IF

    write(fd%fileunit,"(a)",err=999) trim(text)

    return

999 print *,"Error writing to file ..."
    error_flag = error_writing_file
    return

  end subroutine write_text
    !  #]
  subroutine read_all_list_items(fd, list, error_flag)
    !  #[
    TYPE(asciidata_file_descriptor), intent(in)    :: fd
    TYPE(output_list_type),          intent(inout) :: list    
    integer, intent(out) :: error_flag

    ! local variables
    integer :: i
    character(len=256) :: line_of_data
    !character(len=256) :: format_line ! not used
    integer            :: temp_int
    real(r8_)          :: temp_real
    integer            :: startpos, endpos
    character(len=256) :: data_item
    real(r8_), parameter :: eps = 1.e-10_r8_

    error_flag = no_error
    
    ! test if the file is open
    IF (.not. fd%file_is_open) THEN
       print *,"Error: in read_all_list_items:"
       print *,"Error: file has not yet been opened"
       print *,"Error: so reading is not possible"
       error_flag = error_programming
       return
    END IF

    ! test if the file is open for reading
    IF (.not. fd%use_readmode) THEN
       print *,"Error: in read_all_list_items:"
       print *,"Error: file is not opened in readmode"
       print *,"Error: so reading is not possible"
       error_flag = error_programming
       return
    END IF

    readloop: DO
       ! read one line of ascii data
       read(fd%fileunit,"(a)") line_of_data

       ! check for comment character, and if present skip the line
       ! and read a next one
       IF (line_of_data(1:1) .eq. '#') THEN
          read(fd%fileunit,"(a)") line_of_data
       ELSE
          exit readloop
       END IF
    END DO readloop

    print *,"line_of_data = ",line_of_data

    ! now we have 1 line of data in ascii format, so use the 
    ! format description in the list to extract the actual data from it
    
    startpos = 1
    DO i=1,list%list_size
       ! check if this item is in use, if not don't read it
       IF (len_trim(list%item(i)%abbrev) .ne. 0) THEN
          !startpos
          endpos = startpos + list%item(i)%format_size - 1
          data_item = line_of_data(startpos:endpos)
          
          select case(list%item(i)%datatype)
          case(datatype_integer)
             read(data_item,"("//list%item(i)%dataformat//")") temp_int
             if (verbose) &
                  print *,"data_item = ",trim(data_item),&
                          " temp_int = ",temp_int

             ! see if the data had the missing value, and convert to the
             ! default missing values
             if (temp_int .eq. list%item(i)%missing_int_data) then
                print *,"missing value detected"
                list%item(i)%int_data = missing_indicator_integer
             else
                list%item(i)%int_data = temp_int
             end if

          case(datatype_real,datatype_real_exp)
             read(data_item,"("//list%item(i)%dataformat//")") temp_real
             if (verbose) &
                  print *,"data_item = ",trim(data_item),&
                          " temp_real = ",temp_real

             ! see if the data had the missing value, and convert to the
             ! default missing values
             if (abs(temp_real-list%item(i)%missing_real_data) .lt. eps) then
                print *,"missing value detected"
                list%item(i)%real_data = missing_indicator_real
             else
                list%item(i)%real_data = temp_real
             end if

          end select


          ! save position for reading the next item
          ! add 1, because items are always separated by 
          ! a space or a comma
          startpos = startpos + list%item(i)%format_size+1
       END IF
    END DO


  end subroutine read_all_list_items
    !  #]
  !-------------------------------- end of the module
END MODULE adm_write_ascii_data
