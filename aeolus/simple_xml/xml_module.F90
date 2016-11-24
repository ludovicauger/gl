module XML_module
  !  #[ Description:

  ! A module to
  ! -read and write xml formatted data
  ! -provide a tree-data structure to store this data
  ! intended to be a simple replacement for the ee_cfi_filehandling
  ! software which is not portable enough due to missing source code.
  !
  ! created:     21-May-2005, by: J. de Kloe, KNMI
  !
  ! Modifications:
  ! 20-Feb-2006 J. de Kloe  adapted to enable having a single newline
  !                         as node text
  ! 21-Feb-2006 J. de Kloe  added xml_tree_read_string_attribute()
  ! 03-Mar-2006 J. de Kloe  renamed set_node_attr to
  !                         xml_tree_add_and_set_attribute
  ! 05-Apr-2006 J. de Kloe  added handling for xml-comments like
  !                         <!-- comment -->
  ! 05-Apr-2006 J. de Kloe  removed some bugs found while parsing 
  !                         the JobOrder.xml file
  ! 13-Apr-2006 J. de Kloe  removed a small bug, in case an attribute is
  !                         not found, in get_attr_value_from_node()
  ! 26-Apr-2006 J. de Kloe  Default Do_Allow_xmlns_Attr set to .TRUE.
  !                         to enable JobOrder processing, and
  !                         re-order to_uppercase(trim(.)) (pgf90 bugfix)
  ! 12-May-2006 D. Tan      Null use of ParKind1 module
  ! 07-Sep-2006 J. de Kloe  made xmlns:/xsi: attribute exception more 
  !                         general
  ! 07-Sep-2006 J. de Kloe  rephrased an error message in case a file
  !                         cannot be opened
  ! 09-Mar-2007 D. Tan      Update ee_mph_name, ee_sph_name, make public
  ! 08-May-2007 J. de Kloe  added routine xml_check_node_exists
  ! 06-Jun-2007 J. de Kloe  added path parameter to xml_set_fixed_header
  !                         and xml_add_SPH_item
  ! 20-Jul-2007 J. de Kloe  added xml_tree_set_schema() subroutine
  ! 23-Jul-2007 J. de Kloe  changed xml_tree_set_schema to use
  !                         "xsi:schemaLocation" rather than 
  !                         "xsi:noNamespaceSchemaLocation" to have
  !                         output identical to what ee_cfi generates
  ! 23-Jul-2007 J. de Kloe  reversed the order in which the schema
  !                         attributes "xmlns:xsi" and "xsi:schemaLocation"
  !                         are defined.
  ! 24-jul-2007 J. de Kloe  disable xml_tree_set_schema routine, to let 
  !                         the code produce the same output as when
  !                         using the ee_cfi_software with disabled
  !                         schema handling (to let it be compatible 
  !                         with ee_cfi v3.4A for now)
  ! 01-Nov-2007 J. de Kloe  change empty tag handling to ESA default
  !                         add namespace handling and changed schema
  !                         setting routines, changed add_attr_to_node
  !                         to allow adding attributes in normal order
  !                         (used to be only possible in reversed order)
  ! 12-Nov-2007 J. de Kloe  implemented routine xml_tree_get_namespace
  ! 27-Nov-2007 J. de Kloe  adapted error handling for routine 
  !                         xml_tree_get_namespace to be more similar
  !                         to the one in ee_cfi_wrapper_module
  ! 16-Jan-2008 J. de Kloe  phase out integer kind i_ 
  ! 03-Jul-2008 J. de Kloe  added setting the error_flag for an error
  !                         condition in xml_load_file
  ! 01-Oct-2008 J. de Kloe  make a string truncation explicit to prevent
  !                         a warning from the gfortran compiler
  ! 08-Apr-2011 J. de Kloe  add phys_unit handling to xml_add_SPH_item
  ! 07-Jul-2011 J. de Kloe  add some code to display the path of the
  !                         xml_node in case an error occurs in the
  !                         add_attr_to_node subroutine
  ! 19-Feb-2014 J. de Kloe  remove private declarations inside types
  !                         since these generate warnings for some
  !                         fortran compilers 
  !                         (it is not allowed according to F90 standard)
  ! 17-Mar-2014 J. de Kloe  phase out verbosity module
  ! 20-Mar-2014 J. de Kloe  add some logmsg calls
  ! 02-Dec-2014 J. de Kloe  implement xml_tree_set_schema_version
  ! 02-Jul-2015 J. de Kloe  introduce proper logging on errors
  ! 11-Jan-2016 M. Rennie   Cater for tag_names smaller than 3 characters
  ! 15-Jan-2016 J. de Kloe  merge with some fixes from my side
  ! 09-Aug-2016 J. de Kloe  implement workaround_long_path
  !                         in get_xml_node and xml_node_get_string
  !
  !  #]
  !  #[ Known problems/limitations:
  !
  !   Use of the <![CDATA[...]]> tag is not implemented.
  !   The ThinLayer uses this tag in its product report file to contain
  !   strings that may contain all sorts of characters, including < and >.
  !   However, since we don't have to write or read these reports in the
  !   L2BP Fortran code (we use python for that) I have not yet put any 
  !   effort in implementing this. JK
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE LunManager, only: get_lun, free_lun, fileunit_stdout
  USE ErrorHandler, only: no_error, error_reading_file, error_opening_file,&
                          error_allocate, error_programming, error_xml
  USE c_support, only: get_filesize
  USE Compiler_Features, only: retchar,tabchar,newline
  USE logging, only: logmsg, log_error, log_warn, &
       CheckIfFatalErrorOccurred, GetFatalError
  !  #]
  !  #[ types, variables and parameters

  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  ! seems not to work correctly for Fortran90
  !private

  integer, parameter :: max_str_len = 512
  ! should be large enough for all string variables.
  ! the only exception being comment sections in xml, which might have
  ! an arbitrary size

  ! see section 3.1.2 of the explorer_file_handling reference manual
  ! used for checking only, not for dimensioning variables
  ! note also, that each of these checks occurs only once in a 
  ! strategic place, so they should be easy to maintain/update
  integer, parameter :: max_node_val_len = 512
  integer, parameter :: max_attr_val_len = 512
  integer, parameter :: max_path_len     = 256
  integer, parameter :: max_err_msg_len  = 512 ! not yet used
  integer, parameter :: max_node_name_len = 64
  integer, parameter :: max_attr_name_len = 64

  type node_attr_type
     ! regrettably private components is public types are not allowed 
     ! according to the F90 standard ...
     !private
     character, dimension(:), pointer :: name
     character, dimension(:), pointer :: value
     type(node_attr_type), pointer :: next_attr
  end type node_attr_type

  type xml_node_type
     ! regrettably private components is public types are not allowed 
     ! according to the F90 standard ...
     !private
     character, dimension(:), pointer :: name
     character, dimension(:), pointer :: value
     type(node_attr_type),    pointer :: first_attr
     type(node_attr_type),    pointer :: last_attr
     type(xml_node_type),     pointer :: parent
     type(xml_node_type),     pointer :: first_child
     type(xml_node_type),     pointer :: next_sibling
     type(xml_node_type),     pointer :: root_node
     logical :: is_root_node
     ! the next item is only used for the xml_root
     type(xml_node_type),     pointer :: last_visited_node
  end type xml_node_type

  ! Earth Explorer specific string constants
  character(len=*), parameter :: ee_root_name = "Earth_Explorer_File"
  character(len=*), parameter :: ee_h_name    = "Earth_Explorer_Header"
  character(len=*), parameter :: ee_fh_name   = "Fixed_Header"
  character(len=*), parameter :: ee_vh_name   = "Variable_Header"
  character(len=*), parameter :: ee_mph_name  = "Main_Product_Header"
  character(len=*), parameter :: ee_sph_name  = "Specific_Product_Header"

  character(len=*), parameter :: uri_ns_header = "http://www.esa.int/schemas/ae/"

  integer, parameter :: elem_is_undefined  = -1
  integer, parameter :: elem_is_xml_def    =  1
  integer, parameter :: elem_is_node_start =  2 
  integer, parameter :: elem_is_node_end   =  3
  integer, parameter :: elem_is_empty_node =  4 
  integer, parameter :: elem_is_node_text  =  5
  integer, parameter :: elem_is_comment    =  6
  integer, parameter :: eof_reached        = 99

  character, parameter :: space = ' '

  ! a value to remember the module status
  logical, save :: module_is_initialised = .false.

  ! should tag names be handled case-sensitive or not?
  ! remember: the ee_cfi xml handling is also case-sensitive
  logical, save :: TagNamesCaseSensitive = .true.

  ! should empty tags <tag/> be used or not ?
  ! (using a tag pair with empty content like: <tag></tag>)
  ! ee_cfi file convention is not to use empty tags
  logical, save :: DoUseEmptyTags = .false.
!  logical, save :: DoUseEmptyTags = .true.

  logical, save :: suppress_empty_tag_strings = .false.

  ! the JobOrder file (and maybe others) seem to use some attribute names
  ! having a colon ':' in it. This switch allows this for 2 exceptions only.
  ! "xmlns:xsi" and "xsi:noNamespaceSchemaLocation"
  logical, save :: Do_Allow_xmlns_Attr = .true.

  ! debug output or not
  ! for now, this one is decoupled from the DEBUG setting in the logging module
  logical, save :: debug = .false.
  !logical, save :: debug = .true.

  !  #]
  !  #[ Module interface
  ! specify which routines are public, so are part of the interface
  ! to this module
  ! public parameters
  public :: max_str_len, ee_root_name, ee_fh_name, &
            ee_mph_name, ee_sph_name, ee_h_name, ee_vh_name, &
            uri_ns_header
  ! public types
  public :: xml_node_type
  ! public functions/subroutines
  public :: Init_XML, Close_XML, delete_xml_tree, &
            create_xml_tree, xml_tree_add_child, &
            xml_tree_set_string_node_value, &
            xml_tree_add_and_set_attribute, &
            xml_tree_print, xml_tree_write, &
            xml_load_file, create_ee_xml_tree, xml_set_fixed_header, &
            xml_tree_create_header, add_ee_orbit_change, &
            xml_node_get_string, check_length_xml_item, check_string_length, &
            xml_tree_read_string_attribute, xml_add_SPH_item, &
            xml_check_node_exists, &
            xml_tree_set_namespace, xml_tree_get_namespace,&
            xml_tree_set_schemalocation, &
            xml_tree_set_no_ns_schemaloc
  ! to be phased out: xml_tree_set_schema
  !  #]
contains
  !----------------------------------------
  ! init and close the module
  subroutine Init_XML(error_flag, debugoutput, &
                      CaseSensitiveTagNames, UseEmptyTags, Allow_xmlns_Attr)
    !  #[

    integer, intent(out) :: error_flag
    logical, optional, intent(in) :: debugoutput
    logical, optional, intent(in) :: CaseSensitiveTagNames
    logical, optional, intent(in) :: UseEmptyTags
    logical, optional, intent(in) :: Allow_xmlns_Attr

    ! the error flag is not (yet) used here, but is defined to keep this
    ! routine compatible with the one in the ee_cfi_wrapper module
    error_flag = no_error

    if (present(debugoutput)) debug = debugoutput

    if (present(CaseSensitiveTagNames)) &
         TagNamesCaseSensitive = CaseSensitiveTagNames

    ! should empty tags <tag/> be used or not ?
    ! (using a tag pair with empty content like: <tag></tag>)
    ! ee_cfi file convention is not to use empty tags
    if (present(UseEmptyTags)) DoUseEmptyTags = UseEmptyTags

    ! allow xml-namespace attributes containing a colonm ':'
    if (present(Allow_xmlns_Attr)) Do_Allow_xmlns_Attr = Allow_xmlns_Attr

    if (debug) print *,"SimpleXML module has been initialised"

    ! this was default, but since the ee_cfi library seems not to
    ! to this, set it to false for now.
    ! (if needed it can be made an optional input for this init routine)
    suppress_empty_tag_strings = .false.

    module_is_initialised = .true.

  end subroutine Init_XML
    !  #]
  subroutine Close_XML
    !  #[

    if (.not. module_is_initialised) then
       if (debug) print *,"Module was not initialised, nothing to do"
    end if

    if (debug) print *,"closing SimpleXML module"
    module_is_initialised = .false.

  end subroutine Close_XML
    !  #]
  !----------------------------------------
  ! create and delete a tree
  subroutine delete_xml_tree(xml_tree, error_flag)
    !  #[
    type(xml_node_type), pointer :: xml_tree
    integer, intent(out) :: error_flag

    error_flag = no_error

    if (.not. associated(xml_tree) ) then
       call logmsg(log_error,"ERROR in delete_xml_tree: "//&
            "xml_tree seems not associated ...")
       error_flag=error_programming
       return
    end if

    if (.not. xml_tree%is_root_node) then
       call logmsg(log_error,"ERROR in delete_xml_tree: "//&
            "this node is not the root of the tree !!!")
       error_flag=error_programming
       return
    end if

    if (debug) print *,"deleting xml_tree"
    call DeleteNode(xml_tree,error_flag)
    if (error_flag .ne. no_error) return
    deallocate(xml_tree)
    if (debug) print *,"xml_tree has been deleted"

  end subroutine Delete_xml_tree
    !  #]
  subroutine create_xml_tree(xml_tree, error_flag)
    !  #[ ! allocate and init the root-node
    type(xml_node_type), pointer :: xml_tree ! result
    integer, intent(out) :: error_flag

    ! local variables
    integer :: status

    error_flag = no_error

    if (debug) print *,"creating xml_tree"

    allocate(xml_tree, STAT=status)
    if (status .ne. 0) then
       call logmsg(log_error,"Allocation error in function create_xml_tree")
       nullify(xml_tree)
       error_flag = error_allocate
       return
    end if

    call InitNode(xml_tree, error_flag)
    if (error_flag .ne. no_error) return

    xml_tree%is_root_node = .true.
    if (debug) print *,"done creating xml_tree"

    ! we have a tree now with only one element,
    ! so let the last_visited pointer point to this root node
    xml_tree%last_visited_node => xml_tree

    ! dito for the pointer to the root node
    xml_tree%root_node => xml_tree

  end subroutine create_xml_tree
    !  #]
  !----------------------------------------
  ! add nodes, add a text value
  subroutine xml_tree_add_child(xml_tree,path,name,error_flag)
    !  #[
    type(xml_node_type), pointer  :: xml_tree
    character(len=*), intent(in)  :: path
    character(len=*), intent(in)  :: name
    integer,      intent(out) :: error_flag
   
    ! local variables
    type(xml_node_type), pointer :: xml_node

    error_flag = no_error

    if (debug) then
       print *,"adding child:"
       print *,"path = ",trim(path)
       print *,"name = ",trim(name)
    end if

    if (.not. associated(xml_tree)) then
       error_flag = error_programming
       return
    end if

    xml_node => get_xml_node(xml_tree, path)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (.not. associated(xml_node)) then
       call logmsg(log_error,"ERROR in xml_tree_add_child: "//&
            "the xml_node pointer seems not associated...")
       error_flag = error_programming
       return
    end if
    call add_child_to_node(xml_node,name,error_flag)

  end subroutine xml_tree_add_child
    !  #]
  subroutine xml_tree_set_string_node_value(xml_tree,path,text,error_flag)
    !  #[

    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: text
    integer,         intent(out) :: error_flag
   
    ! local variables
    type(xml_node_type), pointer :: xml_node
    integer :: n, j, status
    logical :: text_found
    character(len=50) :: txt_max_node_val_len
    
    error_flag = no_error

    if (debug) then
       print *,"setting node text:"
       print *,"path = [",trim(path),"]"
       print *,"text = [",trim(text),"]"
    end if

    if (.not. associated(xml_tree)) then
       call logmsg(log_error,"ERROR in xml_tree_set_string_node_value: "//&
            "the xml_tree pointer seems not associated...")
       error_flag = error_programming
       return
    end if

    xml_node => get_xml_node(xml_tree, path)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (.not. associated(xml_node)) then
       call logmsg(log_error,"ERROR in xml_tree_set_string_node_value: "//&
            "the xml_node pointer seems not associated...")
       error_flag = error_programming
       return
    end if

    ! for now, check the rule that a node with children can
    ! not have a text value
    if (associated(xml_node%first_child)) then
       ! at this point the "text" string may only contain
       ! spaces and newlines, used for nicer formatting of the xml file

       text_found = .false.
       testtextloop: DO j=1,len_trim(text)
          ! take anything except space, tab, cr and newline to be text
          if ( (text(j:j) .ne. space)   .and. &
               (text(j:j) .ne. tabchar) .and. &
               (text(j:j) .ne. retchar) .and. &
               (text(j:j) .ne. newline)      ) then
             text_found = .true.
             exit testtextloop
          end if
       END DO testtextloop

       if (text_found) then
          call logmsg(log_error,"ERROR in xml_tree_set_string_node_value: "//&
               "double contents !! "//&
               "for now, the rule is that a node with children can "//&
               "not have a text value...")
          error_flag = error_programming
          return
       end if

       return
    end if
    
    ! deallocate the name in case it should be reset
    if (associated(xml_node%value)) then
       deallocate(xml_node%value)
       nullify(xml_node%value)
    end if

    n = len_trim(text)

    ! zero length is allowed, but the node should just remain empty
    ! in this case, so nothing more to do
    if (n .eq. 0) return

    ! check for the ee_cfi imposed maximum
    if (n .gt. max_node_val_len) then
       write(txt_max_node_val_len,*,err=999) max_node_val_len
       call logmsg(log_error,"Error in xml_tree_set_string_node_value: "//&
            "node content string should not be larger than "//&
            trim(adjustl(txt_max_node_val_len))//&
            " characters (this is an ee_cfi constraint!)")
       error_flag = error_xml
       return
    end if

    ! allocate space for the text string
    allocate(xml_node%value(n), STAT=status)
    if (status .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! copy the name from the string to the char array
    xml_node%value(1:n) = string2chararray(text)

    return

999 call logmsg(log_error,"ERROR in xml_tree_set_string_node_value: "//&
         "could not convert integer max_node_val_len to string.")
    error_flag = error_programming
    return
    
  end subroutine xml_tree_set_string_node_value
    !  #]
  !----------------------------------------
  ! add attributes to, or read from a node and
  subroutine xml_tree_add_and_set_attribute(xml_tree,path,attr_name,&
                                            attr_value,error_flag,at_end)
    !  #[ add a new attribute and fill it

    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: attr_name
    character(len=*),    intent(in)  :: attr_value
    integer,             intent(out) :: error_flag
    logical,   optional, intent(in)  :: at_end

    ! local variables
    type(xml_node_type), pointer :: xml_node

    error_flag = no_error

    if (debug) then
       print *,"setting node attribute:"
       print *,"path = ",trim(path)
       print *,"attribute name  = [",trim(attr_name),"]"
       print *,"attribute value = [",trim(attr_value),"]"
    end if

    if (.not. associated(xml_tree)) then
       error_flag = error_programming
       return
    end if

    xml_node => get_xml_node(xml_tree, path)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if

    call check_xml_attr_name(attr_name, error_flag)
    if (error_flag .ne. no_error) return

    call add_attr_to_node(xml_node,attr_name,attr_value,error_flag,at_end)

  end subroutine xml_tree_add_and_set_attribute

    !  #]
  subroutine xml_tree_read_string_attribute(xml_tree,path,attr_name,&
                                            attr_value,error_flag,silent,&
                                            workaround_long_path)
    !  #[ read an attribute value
    ! Reading attributes is not yet fully implemented in this module.
    !  especially extending the path with @attr_name
    !  is not yet implemented

    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: attr_name
    character(len=*),    intent(out) :: attr_value
    integer,             intent(out) :: error_flag
    logical, optional,   intent(in)  :: silent
    logical, optional,   intent(in)  :: workaround_long_path

    ! local variables
    type(xml_node_type), pointer :: xml_node

    error_flag = no_error

    if (debug) then
       print *,"reading node attribute string:"
       print *,"path = ",trim(path)
       print *,"attribute name  = [",trim(attr_name),"]"
!       print *,"attribute value = [",trim(attr_value),"]"
    end if

    if (.not. associated(xml_tree)) then
       error_flag = error_programming
       return
    end if

    xml_node => get_xml_node(xml_tree, path, &
                             workaround_long_path=workaround_long_path)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if

    call get_attr_value_from_node(xml_node,attr_name,attr_value,error_flag,&
                                  silent)

    if (debug) print *,"attribute value = [",trim(attr_value),"]"

  end subroutine xml_tree_read_string_attribute
    !  #]
  !----------------------------------------
  ! read a given element
  subroutine xml_node_get_string(xml_tree,path,node_value,error_flag, &
                                 workaround_long_path)
    !  #[

    type(xml_node_type), pointer     :: xml_tree   ! input
    character(len=*),    intent(in)  :: path       ! input
    character(len=*),    intent(out) :: node_value ! result
    integer,             intent(out) :: error_flag ! result
    logical,   optional, intent(in)  :: workaround_long_path
    
    ! local variables
    type(xml_node_type), pointer :: xml_node
    character(len=50) :: txt_len_node_value
    character(len=50) :: txt_size_node_value
    
    error_flag = no_error

    if (debug) then
       print *,"getting xml element:"
       print *,"path = ",trim(path)
    end if
    
    if (.not. associated(xml_tree)) then
       error_flag = error_programming
       return
    end if

    xml_node => get_xml_node(xml_tree, path, &
                             workaround_long_path=workaround_long_path)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if
    
    node_value(:) = ' '
    if (associated(xml_node%value)) then
       ! check whether the string fits in the available output string
       if (size(xml_node%value) .gt. len(node_value)) then
          write(txt_len_node_value,*,err=998) len(node_value)
          write(txt_size_node_value,*,err=999) size(xml_node%value)
          call logmsg(log_error,"ERROR in xml_get_node_string: "//&
               "the value of this node does not fit in the "//&
               "provided output string !!! "//&
               "size(xml_node%value) = "//trim(adjustl(txt_size_node_value))//&
               " len(node_value)      = "//trim(adjustl(txt_len_node_value))//&
               " path = "//trim(path)//&
               "trim(xml_node%value) = "//&
               trim(chararray2string(xml_node%value)))
          error_flag = error_reading_file
          return
       end if
       node_value = chararray2string(xml_node%value)
    ELSE
       ! in this case the result is an empty string, which is a VALID result
    end if

    if (debug) print *,"trim(node_value) = ",trim(node_value)

    return

998 call logmsg(log_error, "ERROR in xml_node_get_string: "//&
         "could not convert integer len(node_value) to string")
    error_flag = error_programming
    return

999 call logmsg(log_error, "ERROR in xml_node_get_string: "//&
         "could not convert integer size(xml_node%value) to string")
    error_flag = error_programming
    return
    
  end subroutine xml_node_get_string
    !  #]
  subroutine xml_check_node_exists(xml_tree,path,exists,error_flag)
    !  #[

    type(xml_node_type), pointer     :: xml_tree   ! input
    character(len=*),    intent(in)  :: path       ! input
    logical,             intent(out) :: exists     ! output
    integer,             intent(out) :: error_flag ! result
    
    ! local variables
    type(xml_node_type), pointer :: xml_node

    if (debug) then
       print *,"getting xml element:"
       print *,"path = ",trim(path)
    end if
    
    if (.not. associated(xml_tree)) then
       error_flag = error_programming
       return
    end if

    exists = .true.

    xml_node => get_xml_node(xml_tree, path, fail_silently=.true.)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (.not. associated(xml_node)) exists = .false.

  end subroutine xml_check_node_exists
    !  #]
  !----------------------------------------
  ! write to screen or file, read from file
  subroutine xml_tree_print(xml_tree, error_flag)
    !  #[
    type(xml_node_type),   pointer     :: xml_tree
    integer,               intent(out) :: error_flag

    write(fileunit_stdout,"(a)") "<?xml version=""1.0""?>"
    call write_node(fileunit_stdout, xml_tree, error_flag)
    
  end subroutine xml_tree_print
    !  #]
  subroutine xml_tree_write(xml_tree, file_name, error_flag)
    !  #[

    type(xml_node_type),   pointer     :: xml_tree
    character(len=*),      intent(in)  :: file_name
    integer,               intent(out) :: error_flag

    ! local variable
    integer :: fileunit

    fileunit = get_lun()
    if (fileunit .lt. 0) then
       ! no fileunits available, so report an error
       error_flag = error_opening_file
       return
    end if

    ! open the output file
    open(UNIT=fileunit, FILE=file_name, FORM='formatted', &
         status="replace", err=999)
    write(fileunit,"(a)") "<?xml version=""1.0""?>"
    call write_node(fileunit, xml_tree, error_flag)
    close(UNIT=fileunit)
    call free_lun(fileunit)
    return

999 call logmsg(log_error,"ERROR in xml_tree_write: "//&
         " could not open outputfile: "//trim(file_name))
    error_flag = error_opening_file
    return

  end subroutine xml_tree_write
    !  #]
  subroutine xml_load_file(filename, xml_tree, error_flag)
    !  #[
    character(len=*),    intent(in)  :: filename   ! input
    type(xml_node_type), pointer     :: xml_tree   ! result
    integer,             intent(out) :: error_flag ! result

    ! local variables
    integer :: status, ios
    integer :: filesize
    integer :: fileunit
    integer :: bufferpos
    integer :: type
    character(len=1), dimension(:), pointer :: buffer
    character(len=max_str_len*10) :: text
    character(len=max_str_len*10) :: save_text
    character(len=max_str_len)    :: path       ! ee_cfi maximum is 256
    character(len=max_str_len)    :: node_text  ! ee_cfi maximum is 512
    character(len=max_str_len)    :: attr_name  ! ee_cfi maximum is 64
    character(len=max_str_len)    :: attr_value ! ee_cfi maximum is ??
    character(len=max_str_len)    :: remaining_text
    character(len=256) :: txt_filesize
    logical :: first_node

    ! init to null which will be returned in case of errors
    nullify(xml_tree)
    error_flag = no_error
    save_text(:) = ' '

    ! read the full xml file in a text buffer for easier parsing
    filesize = get_filesize(filename)
    if (filesize .le. 0) then
       write(txt_filesize,*,err=997) filesize
       call logmsg(log_error,"could not open the file: "//trim(filename)//&
            " to retrieve its size (or size equals zero). "//&
            " Reported filesize = "//trim(adjustl(txt_filesize)))
       error_flag = error_reading_file       
       return
    end if
    allocate(buffer(filesize),STAT=status)
    if (status .ne. 0) then
       call logmsg(log_error,"Allocation error in read_xml_file(): "//&
            "could not get memory to store the comple file. "//&
            "if this file is very big, increase the limit settings ...")
       error_flag = error_allocate
       return
    end if

    if (debug) print *,"opening xml file: ",trim(filename)
    fileunit = get_lun()
    if (fileunit .lt. 0) then
       call logmsg(log_error,"ERROR in read_xml_file: "//&
            "no more free fileunits seem available ...")
       deallocate(buffer)
       error_flag = error_reading_file
       return ! return if no fileunits available 
    end if

    open(unit=fileunit,file=filename,status="old",&
         action="read",access="direct",form="unformatted",&
         recl=filesize,ERR=999)
    read(fileunit,rec=1, iostat=ios) buffer
    if (ios .ne. 0) goto 998 
    close(unit=fileunit)
    call free_lun(fileunit)

    if (debug) then
       print *,"successfully read ",filesize," bytes into memory"
       !print *,"BUFFER = "
       !print "(a)",chararray2string(buffer)
    end if

    ! parse the file
    bufferpos = 1 ! start at the beginning of the buffer
    first_node = .true.
    readloop: DO
       call read_next_element(buffer, filesize, bufferpos, text, type, &
                              error_flag)
       if (error_flag .ne. no_error) then
          call logmsg(log_error,"parsing error in xml_load_file!")
          deallocate(buffer)
          return
       end if

       if (debug) then
          print *,"inside readloop: type = ",type,&
               " trim(text) = ",trim(text),&
               " bufferpos = ",bufferpos
       end if

       select case (type)
       case(elem_is_undefined)
          !  #[
          call logmsg(log_error,"undefined element type in xml_load_file!")
          error_flag = error_programming
          deallocate(buffer)
          return
          !  #]
       case(elem_is_xml_def)
          !  #[
          if (debug) print *,"xml_def:    ",trim(text)
          !  #]
       case(elem_is_node_start)
          !  #[
          if (debug) print *,"node_start: ",trim(text)
          if (first_node) then
             first_node = .false.
             ! this is by definition the root node
             call create_xml_tree(xml_tree, error_flag)             
             if ( (.not. associated(xml_tree) ) .or. &
                  ( error_flag .ne. no_error  )      ) then 
                deallocate(buffer)
                return
             end if

             ! also the root may have attributes
             ! (for example xmlns:xsi !) so split it as well
             call split_node_text(text, node_text, remaining_text)

             call set_node_name(xml_tree, name=trim(node_text), &
                                error_flag=error_flag)
             if (error_flag .ne. no_error) return

          ELSE
             call split_node_text(text, node_text, remaining_text)

             ! this is a normal node, so add "./"
             path = "./"
             call xml_tree_add_child(xml_tree,path,trim(node_text),error_flag)
             if (error_flag .ne. no_error) then
                deallocate(buffer)
                return
             end if
          end if

          if (len_trim(remaining_text) .ne. 0) then
             if (debug) then
                print *,"some attributes seem to be present"
                print *,"remaining_text = ",trim(remaining_text)
             end if
             attr_loop: DO
                text = remaining_text
                call split_attr_text(text, attr_name, attr_value, &
                                     remaining_text)
                path = "./"
                ! the at_end flag makes sure the attributes are
                ! stored in the same order as they are read from the
                ! file. This is especially important for the
                ! xmlns:xsi and xsi:schemaLocation attributes
                ! that may be present in the root node
                call xml_tree_add_and_set_attribute(xml_tree,path,&
                     attr_name,attr_value,error_flag,at_end=.true.)
                if (error_flag .ne. no_error) then
                   deallocate(buffer)
                   return
                end if

                if (len_trim(remaining_text) .eq. 0) exit attr_loop
             END DO attr_loop
          end if

          ! any text that is now stored, probably contains only 
          ! formatting spaces, so delete the save variable
          save_text(:) = ' '

          !  #]
       case(elem_is_node_end)
          !  #[
          if (debug) print *,"node_end:   ",trim(text)

          ! check if the name of the closing tag corresponds to the opening tag
          if ( trim(text(2:)) .ne. &
               trim(get_node_name(xml_tree%last_visited_node))) then
             call logmsg(log_error,"ERROR in xml_load_file while parsing "//&
                  "XML file. Closing TAG: "//trim(text)//&
                  " does not match opening TAG: "//&
                  trim(get_node_name(xml_tree%last_visited_node)))
             deallocate(buffer)
             error_flag = error_xml
             return
          end if

          ! if there are no children, see if we have to add some text
          path = "./"
          call xml_tree_set_string_node_value(xml_tree,path,&
                             trim(save_text),error_flag)
          if (error_flag .ne. no_error) then
             deallocate(buffer)
             return
          end if

          ! the text is now stored, so delete the save variable
          save_text(:) = ' '

          ! step 1 level up to the parent
          call step_to_parent(xml_tree, error_flag)
          if (error_flag .ne. no_error) then
             deallocate(buffer)
             return
          end if
          !  #]
       case(elem_is_empty_node)
          !  #[
          if (debug) print *,"empty_node: ",trim(text)
          ! an empty node still can have attributes, so split it
          call split_node_text(text, node_text, remaining_text)
          ! remind that the trailing / already is removed by the
          ! read_next_element routine

          ! this is a normal node, so add "./"
          path = "./"
          call xml_tree_add_child(xml_tree,path,&
                       node_text(1:len_trim(node_text)-1),error_flag)
          if (error_flag .ne. no_error) then
             deallocate(buffer)
             return
          end if

          if (len_trim(remaining_text) .ne. 0) then
             if (debug) then
                print *,"some attributes seem to be present"
                print *,"remaining_text = ",trim(remaining_text)
             end if
             attr_loop2: DO
                text = remaining_text
                call split_attr_text(text, attr_name, attr_value, &
                                     remaining_text)
                path = "./"
                call xml_tree_add_and_set_attribute(xml_tree,path,&
                     attr_name,attr_value,error_flag)
                if (error_flag .ne. no_error) then
                   deallocate(buffer)
                   return
                end if

                if (len_trim(remaining_text) .eq. 0) exit attr_loop2
             END DO attr_loop2
          end if

          ! step 1 level up to the parent
          call step_to_parent(xml_tree, error_flag)
          if (error_flag .ne. no_error) then
             deallocate(buffer)
             return
          end if
          !  #]
       case(elem_is_node_text)
          !  #[
          if (debug) &
               print *,"node_text:  [",trim(text),"]"
          ! save the text, and only add it to the node when we found
          ! the closing tag. In this way we can be sure whether there are
          ! some children or not. If there are children the text
          ! probably only contains newlines and indentation spaces 
          ! which will not be considered text.
          save_text = text

!          path = "./"
!          call xml_tree_set_string_node_value(xml_tree,path,trim(text),error_flag)
!
!          if (error_flag .ne. no_error) then
!             deallocate(buffer)
!             return
!          end if
          !  #]
       case(elem_is_comment)
          !  #[
          if (debug) print *,"comment_text:  [",trim(text),"]"
          ! just ignore comments
          ! (or should we store them and write them when the xml_tree is
          !  written to file?? Remind that the ee_cfi xml file handling
          !  library has no provisions whatsoever to handle this, so assume
          !  we don't need it here for now)
          !  #]
       case(eof_reached)
          !  #[
          if (debug) print *,"EOF reached, done parsing ..."
          exit readloop
          !  #]
       case default
          call logmsg(log_error,'ERROR in xml_load_file: '//&
               "unknown element type !")
          error_flag = error_programming
          deallocate(buffer)
          return
       end select

       if (debug) then
          if (associated(xml_tree)) then
             print *,"last visited = ",&
                  trim(get_node_name(xml_tree%last_visited_node))
          ELSE
             print *,"xml_tree is not yet defined"
          end if
       end if
    END DO readloop

    deallocate(buffer)

    return

997 call logmsg(log_error,"could not convert integer filesize to a string")
    error_flag = error_programming
    return
    
998 call logmsg(log_error,"ERROR while reading inputfile: "//trim(filename))
    deallocate(buffer)
    return

999 call logmsg(log_error,"ERROR could not open inputfile: "//trim(filename))
    deallocate(buffer)
    return

  end subroutine xml_load_file
    !  #]
  !----------------------------------------
  ! Earth Explorer specific code
  subroutine create_ee_xml_tree(xml_tree, error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree
    integer,             intent(out) :: error_flag ! result

    error_flag = no_error

    call create_xml_tree(xml_tree, error_flag)
    if (error_flag .ne. no_error) return

    call set_node_name(xml_tree,name=ee_root_name,error_flag=error_flag)
    if (error_flag .ne. no_error) return

  end subroutine create_ee_xml_tree
    !  #]
  ! header routines
  subroutine xml_set_fixed_header(xml_tree, &
       path_in, file_name, file_description,&
       notes, mission, file_class, file_type, validity_start, validity_stop, &
       file_version, system, creator, creator_version, creation_date, &
       error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path_in
    character(len=*),    intent(in)  :: file_name
    character(len=*),    intent(in)  :: file_description
    character(len=*),    intent(in)  :: notes
    character(len=*),    intent(in)  :: mission
    character(len=*),    intent(in)  :: file_class
    character(len=*),    intent(in)  :: file_type
    character(len=*),    intent(in)  :: validity_start
    character(len=*),    intent(in)  :: validity_stop
    integer,             intent(in)  :: file_version
    character(len=*),    intent(in)  :: system
    character(len=*),    intent(in)  :: creator
    character(len=*),    intent(in)  :: creator_version
    character(len=*),    intent(in)  :: creation_date
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: name
    character(len=max_str_len) :: path
    character(len=max_str_len) :: file_version_string

    ! level 4
    path = path_in

    name = "File_Name"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "File_Description"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Notes"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Mission"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "File_Class"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "File_Type"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Validity_Period"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "File_Version"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Source"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    
    ! level 5
    path = trim(path_in)//"/Validity_Period"
!ee_r_h_fh_name

    name = "Validity_Start"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Validity_Stop"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    
    ! level 5
    path = trim(path_in)//"/Source"
    name = "System"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Creator"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Creator_Version"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Creation_Date"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return

    ! set the values of all these fixed header items
    path = trim(path_in)//"/File_Name"
    call xml_tree_set_string_node_value(xml_tree,path,file_name,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/File_Description"
    call xml_tree_set_string_node_value(xml_tree,path,file_description,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Notes"
    call xml_tree_set_string_node_value(xml_tree,path,notes,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Mission"
    call xml_tree_set_string_node_value(xml_tree,path,mission,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/File_Class"
    call xml_tree_set_string_node_value(xml_tree,path,file_class,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/File_Type"
    call xml_tree_set_string_node_value(xml_tree,path,file_type,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Validity_Period/Validity_Start"
    call xml_tree_set_string_node_value(xml_tree,path,validity_start,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Validity_Period/Validity_Stop"
    call xml_tree_set_string_node_value(xml_tree,path,validity_stop,error_flag)
    if (error_flag .ne. no_error) return

    write(file_version_string,"(i4.4)") file_version
    path = trim(path_in)//"/File_Version"
    call xml_tree_set_string_node_value(xml_tree,path,file_version_string,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Source/System"
    call xml_tree_set_string_node_value(xml_tree,path,system,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Source/Creator"
    call xml_tree_set_string_node_value(xml_tree,path,creator,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Source/Creator_Version"
    call xml_tree_set_string_node_value(xml_tree,path,creator_version,error_flag)
    if (error_flag .ne. no_error) return
    path = trim(path_in)//"/Source/Creation_Date"
    call xml_tree_set_string_node_value(xml_tree,path,creation_date,error_flag)
    if (error_flag .ne. no_error) return
    

  end subroutine xml_set_fixed_header
    !  #]

  !----------------------------------------
  ! subroutines for schema handling
  !----------------------------------------
  ! other new routines that might be usefull (not yet implemented):
  !xml_tree_get_schemalocation
  !xml_tree_get_no_ns_schemaloc
  
  subroutine xml_tree_set_namespace(xml_tree, xml_namespace_uri, error_flag,&
                                    xml_scope_name)
    !  #[ ! set the xmlns attribute in the root element
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_namespace_uri
    integer,             intent(out) :: error_flag
    character(len=*),    intent(in), optional :: xml_scope_name

    ! URI = uniform resource indicator

    ! the scope may be missing, in which case the global
    ! namespace xmlns="" will be set,
    ! if present it should be for example a string like "xsi"
    ! and the namespace xmlns:xsi="" will be set

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init 
    error_flag = no_error

    ! get the name of the root-tag
    xml_root_name = get_node_name(xml_tree)

    if (present(xml_scope_name))then
       if (len_trim(xml_scope_name) .eq. 0) then
          call logmsg(log_error,"ERROR in xml_tree_set_namespace: "//&
               "xml_scope_name is present but seems empty! "//&
               "this is not allowed.")
          error_flag = error_xml
          return
       end if
       attr_name = "xmlns:"//trim(xml_scope_name)
    else
       attr_name = "xmlns"
    end if

    if (len_trim(xml_namespace_uri) .eq. 0) then
       call logmsg(log_error,"ERROR in xml_tree_set_namespace: "//&
            "xml_namespace_uri seems empty!"//&
            "this is not allowed.")
       error_flag = error_xml
       return
    end if

    ! Note that xmlns:xsi needs to be printed first, 
    ! before xsi:schemaLocation or xsi:noNamespaceSchemaLocation
    ! however, the xml_tree_add_and_set_attribute() code adds every 
    ! new attribute as first in the linked list of attributes
    ! so first add the one that needs to be printed last....
    call xml_tree_add_and_set_attribute(xml_tree,xml_root_name,&
         attr_name,xml_namespace_uri,error_flag)
    if (error_flag .ne. no_error) return

  end subroutine xml_tree_set_namespace
    !  #]

  subroutine xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag,&
                                    xml_scope_name)
    !  #[ ! return the xmlns attribute from the root element
    type(xml_node_type), pointer     :: xml_tree          ! input
    character(len=*),    intent(out) :: xml_namespace_uri ! result
    integer,             intent(out) :: error_flag        ! output
    character(len=*),    intent(in), optional :: xml_scope_name    ! input 

    ! URI = uniform resource indicator
    ! this function returns the URI for the requested scope
    ! (for example "xsi") or if not given the global namespace
    
    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init
    error_flag = no_error
    xml_namespace_uri(:) = ' '

    ! get the name of the root-tag
    xml_root_name = get_node_name(xml_tree)
    xml_root_name = "/"//xml_root_name(1:max_str_len-1)

    if (present(xml_scope_name))then
       if (len_trim(xml_scope_name) .eq. 0) then
          call logmsg(log_error,"ERROR in xml_tree_set_namespace: "//&
               "xml_scope_name is present but seems empty! "//&
               "this is not allowed.")
           error_flag = error_xml
           return
       end if
       attr_name = "xmlns:"//trim(xml_scope_name)
    else
       attr_name = "xmlns"
    end if

    call xml_tree_read_string_attribute(xml_tree,xml_root_name,attr_name,&
                                        xml_namespace_uri,error_flag,&
                                        silent=.true.)
    if (error_flag .ne. no_error) return

    if (len_trim(xml_namespace_uri) .eq. 0) then
       ! no xmlns tag seems present, so return an error
       error_flag = error_reading_file
       return
    end if
    
  end subroutine xml_tree_get_namespace
    !  #]
  subroutine xml_tree_set_schemalocation(xml_tree, xml_schema_uri, error_flag,&
                                         xml_scope_name)
    !  #[ set the ref:schemaLocation or schemaLocation attribute
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_schema_uri
    integer,             intent(out) :: error_flag
    character(len=*),    intent(in), optional :: xml_scope_name

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init 
    error_flag = no_error

    ! get the name of the root-tag
    xml_root_name = get_node_name(xml_tree)

    if (len_trim(xml_schema_uri) .eq. 0) then
       call logmsg(log_error,"ERROR in xml_tree_set_schemalocation: "//&
            "xml_schema_uri seems empty! "//&
            "this is not allowed.")
       error_flag = error_xml
       return
    end if

    if (present(xml_scope_name))then
       if (len_trim(xml_scope_name) .eq. 0) then
          call logmsg(log_error,"ERROR in xml_tree_set_schemalocation: "//&
               "xml_scope_name is present but seems empty! "//&
               "this is not allowed.")
          error_flag = error_xml
          return
       end if
       attr_name = trim(xml_scope_name)//":schemaLocation"
    else
       attr_name = "schemaLocation"
    end if

    ! Note that xmlns:xsi needs to be printed first, 
    ! before xsi:schemaLocation
    ! the "at_end" switch takes care of this

    call xml_tree_add_and_set_attribute(xml_tree,xml_root_name,&
         attr_name,xml_schema_uri,error_flag,at_end=.true.)
    if (error_flag .ne. no_error) return

  end subroutine xml_tree_set_schemalocation
    !  #]
  subroutine xml_tree_set_no_ns_schemaloc(xml_tree, xml_schema_uri, error_flag)
    !  #[ set the noNamespaceSchemaLocation attribute
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_schema_uri
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init 
    error_flag = no_error

    ! get the name of the root-tag
    xml_root_name = get_node_name(xml_tree)

    if (len_trim(xml_schema_uri) .eq. 0) then
       call logmsg(log_error,"ERROR in xml_tree_set_no_ns_schemaloc: "//&
            "xml_schema_uri seems empty! "//&
            "this is not allowed.")
       error_flag = error_xml
       return
    end if

    attr_name = "noNamespaceSchemaLocation"

    ! Note that the global namespace xmlns needs to be printed first, 
    ! before noNamespaceSchemaLocation (I am not quite sure of this)
    ! the "at_end" switch takes care of this

    call xml_tree_add_and_set_attribute(xml_tree,xml_root_name,&
         attr_name,xml_schema_uri,error_flag,at_end=.true.)
    if (error_flag .ne. no_error) return

  end subroutine xml_tree_set_no_ns_schemaloc
    !  #]

  subroutine xml_tree_set_schema_version(xml_tree, schemaversion, error_flag,&
                                         xml_scope_name)
    !  #[ ! set the schemaversion attribute in the root element
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: schemaversion
    integer,             intent(out) :: error_flag
    character(len=*),    intent(in), optional :: xml_scope_name

    ! the scope may be missing, in which case the global
    ! namespace xmlns="" will be set,
    ! if present it should be for example a string like "xsi"
    ! and the namespace xmlns:xsi="" will be set

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init 
    error_flag = no_error

    ! get the name of the root-tag
    xml_root_name = get_node_name(xml_tree)

    if (len_trim(schemaversion) .eq. 0) then
       call logmsg(log_error,"ERROR in xml_tree_set_schema_version: "//&
            "schema_version seems empty! "//&
            "this is not allowed.")
       error_flag = error_xml
       return
    end if

    if (present(xml_scope_name))then
       if (len_trim(xml_scope_name) .eq. 0) then
          call logmsg(log_error,"ERROR in xml_tree_set_schema_version: "//&
               "xml_scope_name is present but seems empty! "//&
               "this is not allowed.")
          error_flag = error_xml
          return
       end if
       attr_name = trim(xml_scope_name)//":schemaversion"
    else
       attr_name = "schemaversion"
    end if
    
    call xml_tree_add_and_set_attribute(xml_tree,xml_root_name,&
         attr_name,schemaversion,error_flag)
    if (error_flag .ne. no_error) return

  end subroutine xml_tree_set_schema_version
    !  #]
  subroutine xml_tree_get_schema_version(xml_tree, schemaversion, error_flag,&
                                         xml_scope_name)
    !  #[ ! return the schemaversion attribute from the root element
    type(xml_node_type), pointer     :: xml_tree          ! input
    character(len=*),    intent(out) :: schemaversion     ! result
    integer,             intent(out) :: error_flag        ! output
    character(len=*),    intent(in), optional :: xml_scope_name    ! input 

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init
    error_flag = no_error
    schemaversion(:) = ' '

    ! get the name of the root-tag
    xml_root_name = get_node_name(xml_tree)
    xml_root_name = "/"//xml_root_name(1:max_str_len-1)

    if (present(xml_scope_name))then
       if (len_trim(xml_scope_name) .eq. 0) then
          call logmsg(log_error,"ERROR in xml_tree_set_namespace: "//&
               "xml_scope_name is present but seems empty! "//&
               "this is not allowed.")
           error_flag = error_xml
           return
       end if
       attr_name = trim(xml_scope_name)//":schemaversion"
    else
       attr_name = "schemaversion"
    end if

    call xml_tree_read_string_attribute(xml_tree, xml_root_name, attr_name,&
                                        schemaversion, error_flag,&
                                        silent=.true.)
    if (error_flag .ne. no_error) return

    if (len_trim(schemaversion) .eq. 0) then
       ! no schemaversion tag seems present, so return an error
       error_flag = error_reading_file
       return
    end if
    
  end subroutine xml_tree_get_schema_version
    !  #]

  subroutine xml_tree_create_header(xml_tree, xml_root, error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_root
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: path
    
    ! NOTE: the header may exist below the<Earth_Explorer_File> root tag 
    !       or just start with the file <Earth_Explorer_Header>
    !       depending on whether we are generating a .EEF or a .HDR file

    if ( (trim(xml_root) .ne. ee_h_name)    .and. &
         (trim(xml_root) .ne. ee_root_name)       )then
       call logmsg(log_error,"ERROR in xml_tree_create_header: "//&
            "expected the xml_root to be: "//trim(ee_root_name)//&
            " or: "//trim(ee_h_name)//&
            " but found: "//trim(xml_root)//&
            " These header routines are for reading/writing "//&
            " the ee_cfi xml format only !")
       error_flag = error_programming
       return
    end if

    ! level 1
    call set_node_name(xml_tree,name=xml_root,error_flag=error_flag)
    if (error_flag .ne. no_error) return

    if (trim(xml_root) .eq. ee_root_name) then
       ! level 2
       path = "/"//ee_root_name
       call xml_tree_add_child(xml_tree,path,ee_h_name,error_flag)
       if (error_flag .ne. no_error) return
       path = "/"//ee_root_name//"/"//ee_h_name
    ELSE
       path = "/"//ee_h_name
    end if
    
    ! level 2 or 3
    call xml_tree_add_child(xml_tree,path,ee_fh_name,error_flag)
    if (error_flag .ne. no_error) return

    ! level 2 or 3
    call xml_tree_add_child(xml_tree,path,ee_vh_name,error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine xml_tree_create_header
    !  #]
  subroutine xml_add_SPH_item(xml_tree, path_in, item_name, item, &
                              error_flag, phys_unit)
    !  #[
    TYPE(xml_node_type), pointer     :: xml_tree   ! points to updated struct
    character(len=*),    intent(in)  :: path_in
    character(len=*),    intent(in)  :: item_name
    character(len=*),    intent(in)  :: item
    integer,             intent(out) :: error_flag
    character(len=*), optional, intent(in) :: phys_unit ! optional input

    ! local variables
    character(len=max_str_len) :: path

    error_flag = no_error

    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name
    call xml_tree_add_child(xml_tree,path,item_name,error_flag)
    if (error_flag .ne. no_error) return

    path = trim(path)//"/"//trim(item_name)
    call xml_tree_set_string_node_value(xml_tree,path,trim(adjustl(item)),&
                                        error_flag)
    if (error_flag .ne. no_error) return

    if (present(phys_unit)) then
       call xml_tree_add_and_set_attribute(xml_tree,path,&
                                           "unit", trim(phys_unit),&
                                           error_flag)
    end if

  end subroutine xml_add_SPH_item
    !  #]                           
  ! orbit_change routines to generate the testfile for the module)
  subroutine add_ee_orbit_change(xml_tree, path, &
       abs_orbit, rel_orbit, cycl_number, phase_number, &
       rep_cycle, cycl_length, anx_longitude, mlst, mlst_drift, &
       tai_of_anx, utc_of_anx, ut1_of_anx, error_flag) 
    !  #[

    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: abs_orbit
    character(len=*),    intent(in)  :: rel_orbit
    character(len=*),    intent(in)  :: cycl_number
    character(len=*),    intent(in)  :: phase_number
    character(len=*),    intent(in)  :: rep_cycle
    character(len=*),    intent(in)  :: cycl_length
    character(len=*),    intent(in)  :: anx_longitude
    character(len=*),    intent(in)  :: mlst
    character(len=*),    intent(in)  :: mlst_drift
    character(len=*),    intent(in)  :: tai_of_anx
    character(len=*),    intent(in)  :: utc_of_anx
    character(len=*),    intent(in)  :: ut1_of_anx
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: tmp_path
    character(len=max_str_len) :: name
    character(len=6)           :: count_str
    integer                    :: n

    error_flag = no_error

    ! count how many orbit changes there are already for this path
    name = "Orbit_Change"
    n = get_nr_of_nodes(xml_tree, path, name)
    if (CheckIfFatalErrorOccurred()) then
       error_flag = GetFatalError()
       return
    end if
    if (debug) print *,"nr of similar nodes = ",n
    if (n .lt. 0) then
       error_flag = error_programming
       return
    end if
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path = trim(path)//"/Orbit_Change"
    if (n .gt. 0) then
       write(count_str,"(i6)") n+1
       tmp_path = trim(path)//'/Orbit_Change['//trim(adjustl(count_str))//']'
    end if

    call add_ee_orbit(xml_tree, tmp_path, &
         abs_orbit, rel_orbit, cycl_number, phase_number, error_flag)
    if (error_flag .ne. no_error) return
    call add_ee_cycle(xml_tree, tmp_path, &
         rep_cycle, cycl_length, anx_longitude, mlst, mlst_drift, error_flag)
    if (error_flag .ne. no_error) return
    call add_ee_time_of_anx(xml_tree, tmp_path, &
         tai_of_anx, utc_of_anx, ut1_of_anx, error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine add_ee_orbit_change
    !  #]
  !----------------------------------------
  ! routines to do some checking 
  function check_length_xml_item(text_in,path,maxlen_text,subr_name) &
       result(text_out)
    !  #[ 
    ! impose a maximum length on an xml node string content
    ! and truncate if needed
    ! this routine is used to check for example numerical types like
    ! IntAuc that have a fixed number of characters
    ! It is not intended to be used for checking if the
    ! length complies to the ee_cfi max_node_val_len constraint

    character(len=*),           intent(in)  :: text_in
    character(len=*),           intent(in)  :: path
    integer,                    intent(in)  :: maxlen_text
    character(len=*),           intent(in)  :: subr_name
    character(len=maxlen_text)              :: text_out    ! result

    ! local variables
    character(len=50) :: txt_maxlen_text
    character(len=50) :: txt_len_text_in
    
    if (len_trim(text_in) .gt. maxlen_text) then
       write(txt_maxlen_text,*,err=998) maxlen_text
       write(txt_len_text_in,*,err=999) len_trim(text_in)
       call logmsg(log_warn,"WARNING in "//trim(subr_name)//": "//&
            "available room for this element: "//&
            trim(adjustl(txt_maxlen_text))//&
            " but the xml node named: "//trim(path)//&
            " seems to contain "//trim(adjustl(txt_len_text_in))//&
            " characters !!!"//&
            " Truncating it....")
       text_out = text_in(1:maxlen_text)
    ELSE
       text_out = trim(text_in)
    end if

    return

998 call logmsg(log_error,"ERROR in check_length_xml_item: "//&
         "could not convert integer maxlen_text to string", &
         SignalFatalError=.true., FatalError=error_programming)
    text_out = text_in(1:maxlen_text)
    return
    
999 call logmsg(log_error,"ERROR in check_length_xml_item: "//&
         "could not convert integer len_trim(text_in) to string", &
         SignalFatalError=.true., FatalError=error_programming)
    text_out = text_in(1:maxlen_text)
    return
    
  end function check_length_xml_item
    !  #]
  subroutine check_string_length(text,element_name,maxlen_text,subr_name) 
    !  #[ 
    character(len=*),           intent(in)  :: text
    character(len=*),           intent(in)  :: element_name
    integer,                    intent(in)  :: maxlen_text
    character(len=*),           intent(in)  :: subr_name

    ! local variables
    character(len=50) :: txt_maxlen_text
    character(len=50) :: txt_len_text

    write(txt_maxlen_text,*) maxlen_text
    write(txt_len_text,*) len_trim(text)
    
    if (len_trim(text) .gt. maxlen_text) then
       call logmsg(log_warn,"WARNING in "//trim(subr_name)//": "//&
            "available room for this element: "//&
            trim(adjustl(txt_maxlen_text))//&
            "but the element named: "//trim(element_name)//&
            "seems to contain "//trim(adjustl(txt_len_text))//&
            " characters !")
    end if

  end subroutine check_string_length
    !  #]
  !----------------------------------------
  !  internal routines
  subroutine add_ee_orbit(xml_tree, path, &
       abs_orbit, rel_orbit, cycl_number, phase_number, error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: abs_orbit
    character(len=*),    intent(in)  :: rel_orbit
    character(len=*),    intent(in)  :: cycl_number
    character(len=*),    intent(in)  :: phase_number
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: name
    character(len=max_str_len) :: tmp_path

    error_flag = no_error

    name = "Orbit"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path = trim(path)//"/Orbit"
    name = "Absolute_Orbit"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Relative_Orbit"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Cycle_Number"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Phase_Number"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return

    ! set the values of all these orbit items
    tmp_path = trim(path)//"/Orbit/Absolute_Orbit"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,abs_orbit,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Orbit/Relative_Orbit"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,rel_orbit,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Orbit/Cycle_Number"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,cycl_number,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Orbit/Phase_Number"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,phase_number,error_flag)
    if (error_flag .ne. no_error) return

  end subroutine add_ee_orbit
    !  #]
  subroutine add_ee_cycle(xml_tree, path, &
       rep_cycle, cycl_length, anx_longitude, mlst, mlst_drift, error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: rep_cycle
    character(len=*),    intent(in)  :: cycl_length
    character(len=*),    intent(in)  :: anx_longitude
    character(len=*),    intent(in)  :: mlst
    character(len=*),    intent(in)  :: mlst_drift
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: name
    character(len=max_str_len) :: tmp_path
    character(len=max_str_len) :: attr_name
    character(len=max_str_len) :: attr_value

    error_flag = no_error

    name = "Cycle"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path = trim(path)//"/Cycle"
    name = "Repeat_Cycle"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "Cycle_Length"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "ANX_Longitude"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "MLST"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "MLST_Drift"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return

    ! set the needed attributes
    tmp_path =  trim(path)//"/Cycle/Repeat_Cycle"
    attr_name  = "unit"
    attr_value = "day"
    call xml_tree_add_and_set_attribute(xml_tree,tmp_path,&
                                        attr_name,attr_value,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path =  trim(path)//"/Cycle/Cycle_Length"
    attr_name  = "unit"
    attr_value = "orbit"
    call xml_tree_add_and_set_attribute(xml_tree,tmp_path,&
                                        attr_name,attr_value,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path =  trim(path)//"/Cycle/ANX_Longitude"
    attr_name  = "unit"
    attr_value = "deg"
    call xml_tree_add_and_set_attribute(xml_tree,tmp_path,&
                                        attr_name,attr_value,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path =  trim(path)//"/Cycle/MLST_Drift"
    attr_name  = "unit"
    attr_value = "s/day"
    call xml_tree_add_and_set_attribute(xml_tree,tmp_path,&
                                        attr_name,attr_value,error_flag)
    if (error_flag .ne. no_error) return

    ! set the values of all these orbit items
    tmp_path = trim(path)//"/Cycle/Repeat_Cycle"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,rep_cycle,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Cycle/Cycle_Length"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,cycl_length,&
                                        error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Cycle/ANX_Longitude"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,anx_longitude,&
                                        error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Cycle/MLST"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,mlst,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Cycle/MLST_Drift"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,mlst_drift,&
                                        error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine add_ee_cycle
    !  #]
  subroutine add_ee_time_of_anx(xml_tree, path, &
       tai_of_anx, utc_of_anx, ut1_of_anx, error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: path
    character(len=*),    intent(in)  :: tai_of_anx
    character(len=*),    intent(in)  :: utc_of_anx
    character(len=*),    intent(in)  :: ut1_of_anx
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: name
    character(len=max_str_len) :: tmp_path

    error_flag = no_error

    name = "Time_of_ANX"
    call xml_tree_add_child(xml_tree,path,name,error_flag)
    if (error_flag .ne. no_error) return

    tmp_path = trim(path)//"/Time_of_ANX"
    name = "TAI_of_ANX"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "UTC_of_ANX"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return
    name = "UT1_of_ANX"
    call xml_tree_add_child(xml_tree,tmp_path,name,error_flag)
    if (error_flag .ne. no_error) return

    ! set the values of all these orbit items
    tmp_path = trim(path)//"/Time_of_ANX/TAI_of_ANX"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,tai_of_anx,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Time_of_ANX/UTC_of_ANX"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,utc_of_anx,error_flag)
    if (error_flag .ne. no_error) return
    tmp_path = trim(path)//"/Time_of_ANX/UT1_of_ANX"
    call xml_tree_set_string_node_value(xml_tree,tmp_path,ut1_of_anx,error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine add_ee_time_of_anx
    !  #]
  subroutine read_next_element(buffer, buffersize, bufferpos, &
                               text, element_type, error_flag)
    !  #[

    ! no length checking is done in this parsing routine.
    ! This is only done when the elements are added to the xml_tree

    character(len=1), dimension(:), pointer   :: buffer
    integer,          intent(in)    :: buffersize
    integer,          intent(inout) :: bufferpos
    character(len=*), intent(out)   :: text
    integer,          intent(out)   :: element_type
    integer,          intent(out)   :: error_flag

    ! local variables
    character(len=1) :: inp_char
    integer          :: i, j, n, startpos, endpos, text_len
    logical          :: text_found
    character(len=50) :: txt_len_text
    character(len=50) :: txt_text_len
    
    error_flag   = no_error
    text(:)      = ' '
    element_type = elem_is_undefined
    text_found   = .false.
    startpos     = -1
    endpos       = -1
    text_len     = -1

    ! scan the file until a < or > character is found
    i = bufferpos
    scanloop: DO
       if (i .gt. buffersize) then
          element_type = eof_reached
          return
       end if

       inp_char = buffer(i)
       if ( (inp_char .eq. '>') .or. &
            (inp_char .eq. '<')      ) exit scanloop
       i = i + 1
    END DO scanloop

    select case (inp_char)
    case('>')
       call logmsg(log_error,"parsing error in read_next_element: "//&
            "unexpected > character detected.")
       error_flag = error_reading_file
       return
    case('<')
       ! see if we have scanned over some text in the above loop
       text_found = .false.
       if (suppress_empty_tag_strings) then
          testtextloop: DO j=bufferpos,i-1
             ! take anything except space, tab, cr and newline to be text
             if ( (buffer(j) .ne. space)   .and. &
                  (buffer(j) .ne. tabchar) .and. &
                  (buffer(j) .ne. retchar) .and. &
                  (buffer(j) .ne. newline)      ) then
                text_found = .true.
                !print *,"DEBUG: char ",buffer(j)," has code: ",ichar(buffer(j))
                exit testtextloop
             end if
          END DO testtextloop
       ELSE 
          ! just threat anything as text, even spaces, newlines etc.
          ! however, if the first remaining character is < or >
          ! we have no text
          if (i .gt.  bufferpos) text_found = .true.
       end if

       if (text_found) then
          startpos = bufferpos
          endpos   = i-1
          ! debug:
          !print *,"a piece of node text was found"
          !print *,"startpos = ",startpos," endpos = ",endpos
          !print *,"buffer(start:endpos) = [",buffer(startpos:endpos),"]"
          !DO j=startpos,endpos
          !   print *,"char ",buffer(j)," has code: ",ichar(buffer(j))
          !END DO
       ELSE
          startpos = i+1
          ! now scan untill the following '>' character is found
          ! and return all text in between them, which should
          ! define the node name, and all attributes belonging to it
          scanloop2: DO
             if (i .gt. buffersize) then
                call logmsg(log_error,"parsing error in read_next_element: "//&
                     "could not find matching > character.")
                error_flag = error_reading_file
                return
             end if
             
             inp_char = buffer(i)
             if (inp_char .eq. '>') exit scanloop2
             i = i + 1
          END DO scanloop2
          endpos = i-1
       end if
       
    case default
       call logmsg(log_error,"parsing error in read_next_element: "//&
            "this point should never be reached")
       error_flag = error_reading_file
       return
    end select

    ! report the found text
    !print *,"DEBUG: startpos, endpos = ",startpos, endpos
    text_len = endpos-startpos+1

    if (text_len .gt. len(text)) then
       write(txt_len_text,*,err=998) len(text)
       write(txt_text_len,*,err=999) text_len
       call logmsg(log_error,"Parsing error in read_next_element: "//&
            "this text/tag section is larger than the text variable "//&
            "used by the SimpleXML module. "//&
            "Probably something is wrong with this XML file... "//&
            "len(text) = "//trim(adjustl(txt_len_text))//&
            " len(text/tag section) = "//trim(adjustl(txt_text_len))//&
            " found text/tag section: ["//&
            chararray2string(buffer(startpos:endpos))//"]")
       error_flag = error_xml
       return
    end if

    text = chararray2string(buffer(startpos:endpos))
    !print *,"DEBUG: text = ",trim(text)       

    ! see what type this is
    if (text_found) then
       element_type = elem_is_node_text 
       ! report the position where we stopped scanning
       bufferpos = endpos+1
    ELSE
       if (text(1:1) .eq. '?') then
          element_type = elem_is_xml_def
       ELSEif (text(1:1) .eq. '/') then
          element_type = elem_is_node_end
       ELSEif ((text_len .ge. 5) .and. (text(1:3) .eq. '!--') ) then
          ! handle the comment tags <!-- -->
          element_type = elem_is_comment
          ! double check
          if (text(text_len-1:text_len) .ne. '--') then
             call logmsg(log_error,"Parsing error in read_next_element: "//&
                  "xml comment starting with '<!--' found "//&
                  "but it seems not closed with a proper '-->' "//&
                  "trim(text) = ["//trim(text)//"]")
             error_flag = error_reading_file
             return
          end if
       ELSE
          n = len_trim(text)
          if (text(n:n) .eq. '/') then
             element_type = elem_is_empty_node
          ELSE
             element_type = elem_is_node_start
          end if
       end if

       ! report the position where we stopped scanning
       bufferpos = endpos+2
    end if

    return

998 call logmsg(log_error, "Error in read_next_element: "//&
         "could not convert integer len(text) to string")
    error_flag = error_programming
    return
    
999 call logmsg(log_error, "Error in read_next_element: "//&
         "could not convert integer text_len to string")
    error_flag = error_programming
    return
    
  end subroutine read_next_element
    !  #]
  subroutine split_node_text(text, node_text, remaining_text)
    !  #[
    character(len=*), intent(in)  :: text
    character(len=*), intent(out) :: node_text
    character(len=*), intent(out) :: remaining_text

    ! local variable
    integer :: i

    ! find any spaces
    space_finding_loop: DO i=1,len_trim(text)
       if (text(i:i) .eq. ' ') exit space_finding_loop
    END DO space_finding_loop
    
    if (i .le. len_trim(text)) then
       node_text = text(1:i-1)
       remaining_text = adjustl(text(i+1:len_trim(text)))
    ELSE
       node_text = text
       remaining_text(:) = ' '
    end if

  end subroutine split_node_text
    !  #]
  subroutine split_attr_text(text, attr_name, attr_value, remaining_text)
    !  #[
    character(len=*), intent(in)  :: text
    character(len=*), intent(out) :: attr_name
    character(len=*), intent(out) :: attr_value
    character(len=*), intent(out) :: remaining_text

    ! local variable
    integer          :: i, pos_space, pos_equal
    logical          :: inside_string 
    character(len=1) :: last_found_quote

    ! find any spaces, but exclude strings inside single
    ! or double quotes
    inside_string    = .false.
    last_found_quote = " "
    pos_equal = -1
    remaining_text(:) = ' '
    space_finding_loop: DO i=1,len_trim(text)
       if (text(i:i) .eq. "'") then
          if (inside_string) then
             ! only terminate the string if the right quote is found
             if (text(i:i) .eq. last_found_quote) inside_string = .false.
          ELSE
             inside_string = .true.
             last_found_quote = text(i:i)
          end if
       end if
       if (text(i:i) .eq. '"') then
          if (inside_string) then
             ! only terminate the string if the right quote is found
             if (text(i:i) .eq. last_found_quote) inside_string = .false.
          ELSE
             inside_string = .true.
             last_found_quote = text(i:i)
          end if
       end if

       if (.not. inside_string) then
          if (text(i:i) .eq. '=') pos_equal = i
          if (text(i:i) .eq. ' ') exit space_finding_loop
       end if
    END DO space_finding_loop

    pos_space = i
    
    if (pos_equal .eq. -1) then
       call logmsg(log_error,"ERROR: an attribute should contain a = sign "//&
            "followed by its value, but this seems not the case here. "//&
            "attr = ["//trim(text)//"]")
    end if

    if (pos_space .le. len_trim(text)) then
       attr_name  = text(1:pos_equal-1)
       if ( (text(pos_equal+1:pos_equal+1) .eq. "'") .or. &
            (text(pos_equal+1:pos_equal+1) .eq. '"')      ) then
          ! remove the quotes
          attr_value = text(pos_equal+2:pos_space-2)
       ELSE
          attr_value = text(pos_equal+1:pos_space-1)
       end if
       remaining_text = adjustl(text(pos_space+1:len_trim(text)))
    ELSE
       attr_name  = text(1:pos_equal-1)
       if ( (text(pos_equal+1:pos_equal+1) .eq. "'") .or. &
            (text(pos_equal+1:pos_equal+1) .eq. '"')      ) then
          ! remove the quotes
          attr_value = text(pos_equal+2:pos_space-2)
       ELSE
          attr_value = text(pos_equal+1:pos_space-1)
       end if
       remaining_text(:) = ' '
    end if

  end subroutine split_attr_text
    !  #]
  function get_nr_of_nodes(xml_tree, path, name) result(count)
    !  #[
    type(xml_node_type), pointer :: xml_tree ! input
    character(len=*)             :: path     ! input
    character(len=*)             :: name     ! input
    integer                      :: count    ! result

    ! local variables
    type(xml_node_type), pointer :: parent_node
    type(xml_node_type), pointer :: this_node

    if (debug) then
       print *,"counting nodes:"
       print *,"path = ",trim(path)
       print *,"name = ",trim(name)
    end if

    if (.not. associated(xml_tree)) then
       count = -1
       return
    end if

    parent_node => get_xml_node(xml_tree, path)
    if (.not. associated(parent_node)) then
       count = -1
       return
    end if
    
    ! walk through the list of siblings
    count = 0
    if (.not. associated(parent_node%first_child)) then
       ! if the parent has no child yet, the count is 0
       count = 0
       if (debug) print *,"found nr of nodes = ",count
       return
    ELSE ! 
       ! add the new node in the list of siblings for this level
       this_node => parent_node%first_child
       if (trim(name) .eq. trim(get_node_name(this_node)) ) & 
            count = count + 1
       siblingloop: DO
          if (.not. associated(this_node%next_sibling)) exit siblingloop
          ! step to the next sibling
          this_node => this_node%next_sibling
          if (trim(name) .eq. trim(get_node_name(this_node)) ) & 
               count = count + 1
       END DO siblingloop
    end if

    if (debug) print *,"found nr of nodes = ",count

  end function get_nr_of_nodes
    !  #]
  subroutine add_child_to_node(xml_node,name,error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_node
    character(len=*),    intent(in)  :: name
    integer,             intent(out) :: error_flag

    ! local variables
    type(xml_node_type), pointer :: new_node
    type(xml_node_type), pointer :: this_node
    integer                      :: status

    error_flag = no_error

    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if

    ! get memory for the new node
    allocate(new_node,STAT=status)
    if (status .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! fill the node fields
    call InitNode(new_node,error_flag)
    if (error_flag .ne. no_error) return

    call set_node_name(new_node,name,error_flag)
    if (error_flag .ne. no_error) return

    ! link the node to its parent
    new_node%parent => xml_node
    if (.not. associated(xml_node%first_child)) then
       ! if the parent has no child yet, this is the one
       xml_node%first_child => new_node
    ELSE ! 
       ! add the new node in the list of siblings for this level
       this_node => xml_node%first_child
       siblingloop: DO
          if (.not. associated(this_node%next_sibling)) exit siblingloop
          ! step to the next sibling
          this_node => this_node%next_sibling
       END DO siblingloop
       this_node%next_sibling => new_node
    end if

    ! set the pointer to the root_node
    new_node%root_node => xml_node%root_node

    ! set the last_visited_node to the correct value
    new_node%root_node%last_visited_node => new_node

  end subroutine add_child_to_node
    !  #]
  subroutine InitNode(node,error_flag)
    !  #[
    type(xml_node_type), pointer     :: node
    integer,             intent(out) :: error_flag

    error_flag = no_error

    if (.not. associated(node)) then
       error_flag = error_programming
       return
    end if

    if (debug) print *,"initialising node"
    nullify(node%name)
    nullify(node%value)
    nullify(node%first_attr)
    nullify(node%last_attr)
    nullify(node%parent)
    nullify(node%first_child)
    nullify(node%next_sibling)
    nullify(node%root_node)
    node%is_root_node = .false.
    nullify(node%last_visited_node)
    if (debug) print *,"node has been initialised"

  end subroutine InitNode
    !  #]
  recursive subroutine DeleteNode(node, error_flag)
    !  #[

    type(xml_node_type), pointer     :: node
    integer,             intent(out) :: error_flag

    error_flag = no_error

    if (.not. associated(node)) then
       error_flag = error_programming
       return
    end if

    if (debug) print *,"deleting node: ",trim(get_node_name(node))

    if (associated(node%name)) deallocate(node%name)
    nullify(node%name)

    if (associated(node%value)) deallocate(node%value)

    if (associated(node%first_attr)) then
       if (debug) print *,"attributes will be deleted"
       call delete_attr(node%first_attr, error_flag)
    ELSE
       if (debug) print *,"no attributes to delete"
    end if

    if (associated(node%first_child)) then
       if (debug) print *,"child will be deleted first"
       call DeleteNode(node%first_child, error_flag)
       if (error_flag .ne. no_error) return
       deallocate(node%first_child)
    ELSE
       if (debug) print *,"no children to delete"
    end if

    if (associated(node%next_sibling)) then
       if (debug) print *,"sibling will be deleted first"
       call DeleteNode(node%next_sibling,error_flag)
       if (error_flag .ne. no_error) return
       deallocate(node%next_sibling)
    ELSE
       if (debug) print *,"no sibling to delete"
    end if

    if (debug) print *,"node was deleted"

  end subroutine DeleteNode
    !  #]
  function get_node_name(node) result(name)
    !  #[

    type(xml_node_type), pointer :: node ! input
    character(len=max_str_len)   :: name ! result

    if (.not. associated(node)) then
       name = "[ERROR: node pointer was not associated]"
       return
    end if

    if (.not. associated(node%name)) then
       name = "[node name is not yet undefined]"
       return
    end if

    name(:) = ' ' ! init to an empty string first because chararray2string
                  ! only fills the string upto the length of node%name !!!!!
    name = chararray2string(node%name)
    
  end function get_node_name
    !  #]
  subroutine set_node_name(node,name,error_flag)
    !  #[
    type(xml_node_type), pointer     :: node
    character(len=*),    intent(in)  :: name       ! input
    integer,             intent(out) :: error_flag ! output

    ! local variables
    integer :: status
    character(len=50) :: txt_max_node_name_len
    
    error_flag = no_error

    if (.not. associated(node)) then
       error_flag = error_programming
       return
    end if

    ! check for the ee_cfi imposed maximum
    if (len_trim(name) .gt. max_node_name_len) then
       write(txt_max_node_name_len,*,err=999) max_node_name_len
       call logmsg(log_error,"Error in set_node_name: "//&
            "node name string should not be larger than "//&
            trim(adjustl(txt_max_node_name_len))//&
            " characters (this is an ee_cfi constraint!). "//&
            "name = ["//trim(name)//"]")
       error_flag = error_xml
       return
    end if

    ! check the validity of the name to see if any
    ! illegal characters (like slashes, spaces etc.) are present
    call check_xml_node_name(name, error_flag)
    if (error_flag .ne. no_error) return

    ! deallocate the name in case it should be reset
    if (associated(node%name)) deallocate(node%name)

    ! allocate space for this string
    allocate(node%name(len_trim(name)),STAT=status)
    if (status .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! copy the name from the string to the char array
    node%name = string2chararray(name)

    return

999 call logmsg(log_error,"ERROR in set_node_name: "//&
         "could not convert integer max_node_name_len to string")
    error_flag = error_programming
    return
    
  end subroutine set_node_name
    !  #]
  subroutine check_xml_node_name(name, error_flag)
    !  #[

    ! check the validity of the name to see if any
    ! illegal characters (like slashes, spaces etc.) are present
    character(len=*),    intent(in)  :: name       ! input
    integer,             intent(out) :: error_flag ! output

    ! local variables and parameters
    integer :: pos

    ! the current portland compiler (version 5.2) on KNMI does not support 
    ! the next construct (this is a BUG in this compiler!)
    ! and complains with the error: 
    !     PGF90-S-0069-Illegal implied DO expression (SimpleXML.F90: 1434)
    !     PGF90-S-0146-Expression must be character type (SimpleXML.F90: 1434)
    !
    !character(len=1), dimension(2*26+10+1), parameter :: allowed_chars = &
    !     (/ (char(i),i=ichar('a'),ichar('z')), &
    !        (char(i),i=ichar('A'),ichar('Z')), &
    !        (char(i),i=ichar('0'),ichar('9')), &
    !        '_' /)
    ! a workaround is to type all characters in the list ....
    character(len=1), dimension(2*26+10+1), parameter :: allowed_chars = &
         (/ 'a','b','c','d','e','f','g','h','i','j','k','l','m',&
            'n','o','p','q','r','s','t','u','v','w','x','y','z',&
            'A','B','C','D','E','F','G','H','I','J','K','L','M',&
            'N','O','P','Q','R','S','T','U','V','W','X','Y','Z',&
            '0','1','2','3','4','5','6','7','8','9', &
            '_' /)

    character(len=256), save :: allowed_char_string
    logical,            save :: first_call = .true.
    character(len=50) :: txt_pos
    
    if (first_call) then
       ! this needs just to be converted once
       allowed_char_string = chararray2string(allowed_chars)
       first_call = .false.
    end if

    error_flag = no_error

    pos = verify(trim(name),trim(allowed_char_string))
    if (pos .ne. 0) then
       ! some illegal character appears to be present !!!
       write(txt_pos,*,err=999) pos
       call logmsg(log_error,"ERROR in check_xml_node_name: "//&
            "an illegal character seems to be present in this name: "//&
            "name = ["//trim(name)//"] "//&
            "pos = "//trim(adjustl(txt_pos))//&
            " name(pos:pos)="//name(pos:pos)//&
            "allowed_chars = "//chararray2string(allowed_chars))
       error_flag = error_programming
       return
    end if

    return

999 call logmsg(log_error,"ERROR in check_xml_node_name: "//&
         "could not convert integer pos to string")
    error_flag = error_programming
    return
    
  end subroutine check_xml_node_name
    !  #]
  subroutine check_xml_attr_name(attr_name, error_flag)
    !  #[
    ! check the validity of the attribute name to see if any
    ! illegal characters (like slashes, spaces etc.) are present
    character(len=*),    intent(in)  :: attr_name  ! input
    integer,             intent(out) :: error_flag ! output

    ! local variables and parameters
    integer :: pos

    ! in attribute names only lowercase is allowed
    character(len=1), dimension(26), parameter :: allowed_chars = &
         (/ 'a','b','c','d','e','f','g','h','i','j','k','l','m',&
            'n','o','p','q','r','s','t','u','v','w','x','y','z' /)
    character(len=256), save :: allowed_char_string
    logical,            save :: first_call = .true.
    character(len=50) :: txt_pos
    
    if (first_call) then
       ! this needs just to be converted once
       allowed_char_string = chararray2string(allowed_chars)
       first_call = .false.
    end if

    error_flag = no_error

    if (Do_Allow_xmlns_Attr) then
       ! allow 2 namespace related attributes
       if (len(attr_name) .ge. 6) then
          if (attr_name(1:6) .eq. "xmlns:") return
       end if
       if (len(attr_name) .ge. 4) then
          if (attr_name(1:4) .eq. "xsi:") return
       end if
       ! exceptions needed to allow defining namespaces
       if (trim(attr_name) .eq. "schemaLocation") return
       if (trim(attr_name) .eq. "noNamespaceSchemaLocation") return
    end if

    pos = verify(trim(attr_name),trim(allowed_char_string))
    if (pos .ne. 0) then
       ! some illegal character appears to be present !!!
       write(txt_pos,*,err=999) pos
       call logmsg(log_error,"ERROR in check_xml_attr_name: "//&
            "an illegal character seems to "//&
            "be present in this attribute name: "//&
            "attr_name = ["//trim(attr_name)//"] "//&
            "pos = "//trim(adjustl(txt_pos))//&
            " attr_name(pos:pos) = ["//attr_name(pos:pos)//"] "//&
            "allowed_chars = "//chararray2string(allowed_chars)//&
            " remember that it is a ee_cfi convention to use only "//&
            "lowercase letters in attribute names ...")
       error_flag = error_programming
       return
    end if

    return

999 call logmsg(log_error, "ERROR in check_xml_attr_name: "//&
         "could not convert integer pos to string")
    error_flag = error_programming
    return
    
  end subroutine check_xml_attr_name
    !  #]
  function chararray2string(chararray) result(text)
    !  #[

    character(len=1), dimension(:) :: chararray ! input
    character(len=size(chararray)) :: text ! output

    integer :: n, i
    n = size(chararray)

    ! copy the data from the char array to a string
    DO i=1,n
       text(i:i) = chararray(i)
    END DO

  end function chararray2string
    !  #]
  function string2chararray(text) result(chararray)
    !  #[
    character(len=*) :: text ! output
    character(len=1), dimension(len_trim(text)) :: chararray ! output

    integer :: n, i

    n = len_trim(text)
    if (n .gt. max_str_len) n = max_str_len

    ! copy the text from the string to the char array
    ! dont use transfer here, since then the type will be converted
    ! in the same memory location, which is not how a function
    ! should behave
    DO i=1,n
        chararray(i) = text(i:i)
    END DO
    
  end function string2chararray
    !  #]
  function to_uppercase(txt_in) result(txt_out)
    !  #[
    character(len=*)           :: txt_in  ! input
    character(len=len(txt_in)) :: txt_out ! result

    ! local variables
    integer          :: i,n
    character(len=1) :: c

    txt_out(:) = ' '
    n = len_trim(txt_in)
    if (n .gt. 0) then
       DO i=1,n
          c = txt_in(i:i)
          if ( (c .ge. 'a') .and. (c .le. 'z')) then
             c = achar(ichar(c)+ichar('A')-ichar('a'))
          end if
          txt_out(i:i) = c
       END DO
    end if

  end function to_uppercase
    !  #]
  subroutine step_to_parent(xml_tree, error_flag)
    !  #[
    type(xml_node_type), pointer     :: xml_tree   ! input/output
    integer,             intent(out) :: error_flag ! output

    ! local variable
    type(xml_node_type), pointer :: this_node ! input/output

    error_flag = no_error
    if (.not. associated(xml_tree)) then
       error_flag = error_programming
       return
    end if
    
    if (.not. xml_tree%is_root_node) then
       error_flag = error_programming
       return
    end if

    this_node => xml_tree%last_visited_node
    
    if (associated(this_node)) then
       xml_tree%last_visited_node => this_node%parent
    ELSE
       call logmsg(log_error,"ERROR in step_to_parent: "//&
            "last_visited_node was not set !!!")
       error_flag = error_programming
       return       
    end if
    
  end subroutine step_to_parent
    !  #]
  recursive function get_xml_node(xml_node, path, fail_silently, &
                                  workaround_long_path) &
       result(found_xml_node)
    !  #[
    ! find the node belonging to the first element of the path
    type(xml_node_type), pointer :: xml_node       ! input
    character(len=*) :: path                       ! input
    type(xml_node_type), pointer :: found_xml_node ! result
    
    logical, optional, intent(in) :: fail_silently
    logical, optional, intent(in) :: workaround_long_path
    
    ! local variables
    integer :: n1, n2, i, n, count, num_matching_tags, ios
    character(len=max_str_len) :: tag
    logical :: final_tag, do_fail_silently, test_1, test_2, test_3
    type(xml_node_type), pointer :: this_node
    type(xml_node_type), pointer :: root_node
    character(len=50) :: txt_max_path_len
    character(len=50) :: txt_len_path
    logical :: allow_long_path
    
    do_fail_silently = .false.
    if (present(fail_silently)) do_fail_silently = fail_silently

      nullify(found_xml_node, this_node, root_node)
    
    if (.not. associated(xml_node)) then
       call logmsg(log_error,"ERROR in get_xml_node: "//&
                   "input node seems not associated !!!")
       nullify(found_xml_node)
       return
    end if

    ! include/explorer_file_handling.h
    ! contains this hardcoded constant:
    ! /* Maximum number of characters in a path */
    ! #define XF_MAX_PATH_LENGTH  256
    
    ! so check for this ee_cfi imposed maximum for requested path
    allow_long_path = .false.
    if (present(workaround_long_path)) then
       if (workaround_long_path) allow_long_path = .true.
    end if
    
    if (.not. allow_long_path) then
       if (len_trim(path) .gt. max_path_len) then
          write(txt_max_path_len,*,err=997) max_path_len
          write(txt_len_path,*,err=998) len_trim(path)
          call logmsg(log_error,"Error in get_xml_node: "//&
                      "path names should not be larger than "//&
                      trim(adjustl(txt_max_path_len))//&
                      " characters (this is an ee_cfi constraint!) "//&
                      "The current path is: ["//trim(path)//"] "//&
                      "and seems to have "//trim(adjustl(txt_len_path))//&
                      " characters ...")
          nullify(found_xml_node)
          return
       end if
    end if

    ! go to the root of the tree
    root_node => xml_node%root_node

    ! default
    test_1=.false.
    test_2=.false.
    test_3=.false.

    ! ensure tests don't run into problems for short tag_names
    if (len_trim(path) .ge. 1) then
       if (path(1:1) .eq. "/") test_1=.true.
    end if

    if (len_trim(path) .ge. 2) then
       if (path(1:2) .eq. "./") test_2=.true.
    end if

    if (len_trim(path) .ge. 3) then
       if (path(1:3) .eq. "../") test_3=.true.
    end if

    ! if first char of the path is a slash, check if it is the root
    n1 = 1
    if (test_1) then
       if (debug) print *,"path seems to start with a slash !"
       n1 = 2
       if (.not. xml_node%is_root_node) then
          call logmsg(log_error,"ERROR in get_xml_node: "//&
                      "path starts with a slash "//&
                      "buth the given xml_node is not root !!!")
          nullify(found_xml_node)
          return
       end if
    end if
    
    ! if the first 2 chars of the path are "./" then dont use the given
    ! xml_node, but get the last used node, and work relative from it
    if (test_2) n1 = 3

    ! if the first 3 chars of the path are "../" then dont use the given
    ! xml_node, but get the last used node, and go to its parent node,
    ! and work relative from it.
    ! (this is done below just before the sibling_loop)
    ! before entering the recursion
    if (test_3) n1 = 4    

    ! find the next slash in the path name
    n2 = -1
    searchloop: DO i=n1,len_trim(path)
       if (path(i:i) .eq. '/') then
          n2 = i-1
          exit searchloop
       end if
    END DO searchloop

    if (debug) print *,"n1=",n1," n2=",n2
    
    final_tag = .false.
    if (n2 .eq. -1) then
       ! no ending slash found, so the whole rest of the string 
       ! belongs to this tag
       if (debug) print *,"no ending slash found"
       n2 = len_trim(path)
       final_tag = .true.
    end if

    if (n2 .le. n1) then 
       ! ok, we are done
       if (test_3) then
          if (debug) &
               print *,"using parent of last used node [1], n1=",n1," n2=",n2
          this_node => root_node%last_visited_node
          if (debug) &
               print *,"last visited node [1] = ", &
                       trim(get_node_name(this_node))
          if (.not. associated(this_node)) then
             call logmsg(log_error,"ERROR in get_xml_node: "//&
                         "root_node%last_visited_node was not yet defined!")
             nullify(found_xml_node)
             return
          end if
          this_node => this_node%parent
          if (debug) &
               print *,"parent of last visited node [1] = ", &
                        trim(get_node_name(this_node))
          found_xml_node => this_node

          ! remember the pointer to this node as the last visited one
          root_node%last_visited_node => found_xml_node
          return
       end if

       if (test_2) then
          if (debug) &
               print *,"using last used node [2], n1=",n1," n2=",n2
          this_node => root_node%last_visited_node
          if (debug) &
               print *,"last visited node [2] = ", &
                       trim(get_node_name(this_node))
          found_xml_node => this_node
          return
       end if
       
    end if

    tag = path(n1:n2)
    if (debug) print *,"tag=",trim(tag)

    ! see if a count was present at the end of the tag
    count = 1 ! by default, take the first occurrence
    n = len_trim(tag)
    if (tag(n:n) .eq. ']') then
       if (debug) print *,"a count is present !!!"
       ! find the starting bracket for this count
       bracketloop: DO i=n,1,-1
          if (tag(i:i) .eq. '[') exit bracketloop
       END DO bracketloop
       if (debug) then
          print *,"[count] = ",tag(i:n)
          print *,"count = ",tag(i+1:n-1)
          print *,"tag = ",tag(1:n)
       end if

       read(tag(i+1:n-1),"(i6)",iostat=ios) count 
       if (ios .ne. 0) goto 999
       if (debug) print *,"int count = ",count

       ! we have the count now, so we can strip it from the tag string
       tag(i:n) = ' '
    ELSE
       if (debug) print *,"no count present !!!"
    end if

    ! find the wanted tag in this node or one of its siblings

    ! if the first 3 chars of the path are "../" then go to the parent node
    ! before entering the recursion
    if (test_3) then
       if (debug) &
            print *,"using parent of last used node [3], n1=",n1," n2=",n2
       this_node => root_node%last_visited_node
       if (debug) &
            print *,"last visited node [3] = ", &
                    trim(get_node_name(this_node))
       if (.not. associated(this_node)) then
          call logmsg(log_error,"ERROR in get_xml_node: "//&
                      "root_node%last_visited_node was not yet defined!")
          nullify(found_xml_node)
          return
       end if
       this_node => this_node%parent
       if (debug) &
            print *,"parent of last visited node [3] = ", &
                    trim(get_node_name(this_node))

       ! pass the remainder of the path (without the leading ../)
       ! on in the recursive call to this subroutine
       found_xml_node => get_xml_node(this_node%first_child,&
                                      path(4:len_trim(path)), &
                                      fail_silently=fail_silently, &
                                      workaround_long_path=workaround_long_path)
       return
    end if

    if (test_2) then
       if (debug) &
            print *,"using last used node [4], n1=",n1," n2=",n2
       this_node => root_node%last_visited_node
       if (debug) &
            print *,"last visited node [4] = ", &
                    trim(get_node_name(this_node))
       if (.not. associated(this_node)) then
          call logmsg(log_error,"ERROR in get_xml_node: "//&
               "root_node%last_visited_node was not yet defined!")
          nullify(found_xml_node)
          return
       end if
       
       ! pass the remainder of the path (without the leading ./)
       ! on in the recursive call to this subroutine
       found_xml_node => get_xml_node(this_node%first_child,&
                                      path(3:len_trim(path)), &
                                      fail_silently=fail_silently, &
                                      workaround_long_path=workaround_long_path)
       return
    end if

    ! no special cases with ./ or ../ found
    this_node => xml_node

    if (debug) then
       print *,"entering sibling loop"
       print *,"trim(tag): ",trim(tag)

       if (TagNamesCaseSensitive) then
          print *,"trim(tag): ",trim(tag)
       ELSE
          print *,"to_uppercase(trim(tag)): ",to_uppercase(trim(tag))
       end if

       print *,"trim(get_node_name(this_node)): ",&
            trim(get_node_name(this_node))

       if (TagNamesCaseSensitive) then
          print *,"node_name: ",trim(get_node_name(this_node))
       ELSE
          print *,"node_name: ",to_uppercase(trim(get_node_name(this_node)))
       end if
    end if

    num_matching_tags = 0
    sibling_loop: do
       if (debug) then
          if (TagNamesCaseSensitive) then
             print *,"tag: ",trim(tag)
             print *,"node_name: ",trim(get_node_name(this_node))
          ELSE
             print *,"tag: ",to_uppercase(trim(tag))
             print *,"node_name: ",to_uppercase(trim(get_node_name(this_node)))
          end if
       end if

       if (TagNamesCaseSensitive) then
          if ( trim(tag) .eq. trim(get_node_name(this_node))) then
             num_matching_tags = num_matching_tags + 1
          end if
       ELSE
          if ( to_uppercase(trim(tag)) .eq. &
               to_uppercase(trim(get_node_name(this_node)))) then
             num_matching_tags = num_matching_tags + 1
          end if
       end if

       if (count .eq. num_matching_tags) exit sibling_loop

       ! this is not the right one, so try the next sibling
       if (.not. associated(this_node%next_sibling)) then
          if (.not. do_fail_silently) then
             call logmsg(log_error,"ERROR in get_xml_node: tag not found! "//&
                  "requested tag: ["//trim(tag)//"] "//&
                  "requested path: ["//trim(path)//"]",&
                  SignalFatalError=.true., FatalError=error_xml)
          end if
          nullify(found_xml_node)
          return
       end if
       this_node => this_node%next_sibling
    end do sibling_loop

    if (final_tag) then
       ! ok, we are done
       found_xml_node => this_node
       ! remember the pointer to this node as the last visited one
       root_node%last_visited_node => found_xml_node
    else
       if (.not. associated(this_node%first_child)) then
          if (.not. do_fail_silently) then
             call logmsg(log_error,"ERROR in get_xml_node: tag not found! "//&
                  "requested tag: ["//trim(path)//"]",&
                  SignalFatalError=.true., FatalError=error_xml)
          end if
          nullify(found_xml_node)
          return
       end if
       ! pass the remainder of the path (without the leading slash)
       ! on in the recursive call to this subroutine
       found_xml_node => get_xml_node(this_node%first_child,&
                                      path(n2+2:len_trim(path)), &
                                      fail_silently=fail_silently, &
                                      workaround_long_path=workaround_long_path)
    end if

    return

997 call logmsg(log_error,"ERROR in get_xml_node: "//&
         "could not convert integer max_path_len to string", &
         SignalFatalError=.true.,FatalError=error_xml)
    nullify(found_xml_node)
    return
    
998 call logmsg(log_error,"ERROR in get_xml_node: "//&
         "could not convert integer len_trim(path) to string", &
         SignalFatalError=.true.,FatalError=error_xml)
    nullify(found_xml_node)
    return
    
999 call logmsg(log_error,"ERROR in get_xml_node: "//&
         "while reading integer from string: ["//trim(tag(i+1:n-1))//"]", &
         SignalFatalError=.true.,FatalError=error_programming)
    nullify(found_xml_node)
    return

  end function get_xml_node
    !  #]
  recursive subroutine write_node(fileunit, xml_node, error_flag, &
                                  recursion_level_in)
    !  #[

    integer,               intent(in) :: fileunit
    type(xml_node_type),   pointer     :: xml_node
    integer,               intent(out) :: error_flag
    integer,     optional, intent(in)  :: recursion_level_in

    ! local variables
    integer :: recursion_level
    character(len=max_str_len) :: name 
    character(len=max_str_len) :: text
    logical :: child_present
    logical :: sibling_present

    error_flag = no_error

    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if

    recursion_level = 1
    if (present(recursion_level_in)) &
         recursion_level = recursion_level_in

    child_present = .false.
    if (associated(xml_node%first_child)) child_present = .true.
    
    sibling_present = .false.
    if (associated(xml_node%next_sibling)) sibling_present = .true.

    ! print the node data
    name = get_node_name(xml_node)

    if (child_present) then
       ! print the opening tag
       text = "<"//trim(name)//&
            trim(get_attributes(xml_node%first_attr))//">"
       call write_indented(fileunit, text, recursion_level)
    else
       if (associated(xml_node%value)) then
          ! print this tag, with the text string as content
          ! for now, no attributes should be present in this case 
          ! but adding them doesn't hurt
          text = "<"//trim(name)//&
               trim(get_attributes(xml_node%first_attr))//">"//&
                 trim(chararray2string(xml_node%value))//&
                 "</"//trim(name)//">"
          call write_indented(fileunit, text,recursion_level)
       else
          if (DoUseEmptyTags) then
             ! print an empty tag
             text = "<"//trim(name)//&
                  trim(get_attributes(xml_node%first_attr))//"/>"
             call write_indented(fileunit, text,recursion_level)
          ELSE
             ! print a tag pair, without any content inbetween
             ! (in the ee_cfi file format this is preferred
             ! above using empty tags !!)
             text = "<"//trim(name)//&
                  trim(get_attributes(xml_node%first_attr))//">"//&
                 "</"//trim(name)//">"
             call write_indented(fileunit, text,recursion_level)
          end if
       end if
    end if

    ! then print all children (if present)
    if (child_present) then
       call write_node(fileunit, xml_node%first_child, error_flag, &
                       recursion_level_in = recursion_level+1)
       if (error_flag .ne. no_error) return
    end if

    ! print the closing tag
    if (child_present) then
       text = "</"//trim(name)//">"
       call write_indented(fileunit, text,recursion_level)
    end if

    ! then print the next sibling (if present)
    if (sibling_present) then
       call write_node(fileunit, xml_node%next_sibling, error_flag, &
                       recursion_level_in = recursion_level)
       if (error_flag .ne. no_error) return
    end if

  end subroutine write_node

    !  #]
  subroutine write_indented(fileunit,text,recursion_level)
    !  #[
    integer,          intent(in) :: fileunit
    character(len=*), intent(in) :: text
    integer,          intent(in) :: recursion_level

    ! local variables
    character(len=len(text)+(recursion_level-1)*2) :: tmp_text
    integer :: n

    n=len_trim(text)

    ! fill the string with spaces
    tmp_text(:) = ' '

    ! copy the text to be printed after the desired nr of indentation spaces
    tmp_text((recursion_level-1)*2+1:(recursion_level-1)*2+n) = text(1:n)
    write(fileunit,"(a)") trim(tmp_text)

  end subroutine write_indented
    !  #]
  subroutine add_attr_to_node(xml_node,attr_name,attr_value,error_flag,at_end)
    !  #[
    type(xml_node_type), pointer     :: xml_node
    character(len=*),    intent(in)  :: attr_name
    character(len=*),    intent(in)  :: attr_value
    integer,             intent(out) :: error_flag
    logical, optional,   intent(in)  :: at_end
    
    ! local variables
    TYPE(node_attr_type), pointer :: new_attr
    TYPE(node_attr_type), pointer :: this_attr    
    type(xml_node_type),  pointer :: this_xml_node
    integer                       :: status
    logical                       :: add_at_the_end
    character(len=max_str_len)    :: tmp_path
    character(len=50) :: txt_max_attr_name_len
    character(len=50) :: txt_max_attr_val_len
    
    error_flag = no_error

    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if

    ! the xmlns:xsi attr must allways be defined before the xsi:schemaLocation
    ! and xsi:NoNamespaceSchemaLocation tags.
    ! To make sure this happens, the xmlns attributes will be added in front
    ! of the linked list of attributes, and the xsi:* attributes
    ! will be added at the end of the linked list of attributes.
    ! This is why the at_end optional input flag is needed

    add_at_the_end = .false.
    if (present(at_end)) add_at_the_end = .true.

    ! to add: check for double attributes with the same name
    ! (is that forbidden or not ?? it seems to me it should not be possible)

    ! check for the ee_cfi imposed maximum
    if (len_trim(attr_name) .gt. max_attr_name_len) then
       write(txt_max_attr_name_len,*,err=999) max_attr_name_len
       call logmsg(log_warn,"Warning in add_attr_to_node: "//&
            "attribute name string should not be larger than "//&
            trim(adjustl(txt_max_attr_name_len))//&
            " characters (this is an ee_cfi constraint!)")
       error_flag = error_xml
       return
    end if

    ! check for the ee_cfi imposed maximum
    if (len_trim(attr_value) .gt. max_attr_val_len) then
       write(txt_max_attr_val_len,*,err=999) max_attr_val_len
       call logmsg(log_warn,"Warning in add_attr_to_node: "//&
            "attribute value string should not be larger than "//&
            trim(adjustl(txt_max_attr_val_len))//&
            " characters (this is an ee_cfi constraint!)")
       error_flag = error_xml
       return
    end if

    this_attr => xml_node%first_attr
    attr_loop: DO
       if (.not. associated(this_attr)) exit attr_loop

       if (debug) then
          print *,"already defined attr: "
          print *,"name=",trim(chararray2string(this_attr%name)),&
               " value=",trim(chararray2string(this_attr%value))
       end if

       if (trim(attr_name) .eq. trim(chararray2string(this_attr%name))) then
          call logmsg(log_error,"ERROR in add_attr_to_node: "//&
               "a node cannot have two attributes with identical name ..."//&
               " node name: ["//trim(chararray2string(xml_node%name))//&
               " attr name: ["//trim(attr_name))

          ! try to retrieve the path to be printed in this error msg
          tmp_path = trim(chararray2string(xml_node%name))
          this_xml_node => xml_node
          do while (associated(this_xml_node%parent))
             !print *,"parent node name: ",&
             !     trim(chararray2string(this_xml_node%parent%name))
             tmp_path = trim(chararray2string(this_xml_node%parent%name))//&
                  "%"//trim(tmp_path)
             this_xml_node => this_xml_node%parent
          end do
          call logmsg(log_error,"ERROR in add_attr_to_node: "//&
               "path of the problematic xml node: "//trim(tmp_path)//&
               " new attribute name: ["//trim(attr_name)//"] "//&
               " added attribute name: ["//&
               trim(chararray2string(this_attr%name))//"] "//&
               "added attribute value: "//&
               trim(chararray2string(this_attr%value)))
          error_flag = error_programming
          return
       end if

       ! try the next attribute in the list
       this_attr => this_attr%next_attr
    END DO attr_loop

    ! get memory for the new attribute
    allocate(new_attr,STAT=status)
    if (status .ne. 0) then
       error_flag = error_allocate
       return
    end if    
    allocate(new_attr%name(len_trim(attr_name)),STAT=status)
    if (status .ne. 0) then
       error_flag = error_allocate
       return
    end if
    allocate(new_attr%value(len_trim(attr_value)),STAT=status)
    if (status .ne. 0) then
       error_flag = error_allocate
       return
    end if

    ! fill the new attr
    new_attr%name  = string2chararray(trim(attr_name))
    new_attr%value = string2chararray(trim(attr_value))

    if (.not. associated(xml_node%first_attr)) then
       ! for the first attr of this tag
       ! point the last_attr pointer to it as well
       xml_node%first_attr => new_attr
       xml_node%last_attr  => new_attr
       nullify(new_attr%next_attr)
       return
    end if

    ! link the new attribute to the data structure
    if (add_at_the_end) then
       ! add this attribute at the end of the linked list of attributes
       xml_node%last_attr%next_attr => new_attr
       xml_node%last_attr           => new_attr
       nullify(new_attr%next_attr)
    else
       ! add this attribute at the head of the linked list of attributes
       new_attr%next_attr => xml_node%first_attr
       xml_node%first_attr => new_attr
    end if

    ! done
    if (debug) print *,"attribute successfully added"

    return

999 call logmsg(log_error,"ERROR in add_attr_to_node: "//&
         "could not convert integer attr_name_len to string")
    error_flag = error_programming
    return
    
  end subroutine add_attr_to_node
    !  #]
  subroutine get_attr_value_from_node(xml_node,attr_name,attr_value,&
                                      error_flag,silent)
    !  #[

    type(xml_node_type), pointer     :: xml_node
    character(len=*),    intent(in)  :: attr_name
    character(len=*),    intent(out) :: attr_value
    integer,             intent(out) :: error_flag
    logical, optional,   intent(in)  :: silent
 
    ! local variables
    TYPE(node_attr_type), pointer :: this_attr    
    logical :: attr_found

    error_flag = no_error

    if (.not. associated(xml_node)) then
       error_flag = error_programming
       return
    end if

    attr_found = .false.
    attr_value(:) = ' '

    this_attr => xml_node%first_attr
    attr_loop: DO
       if (.not. associated(this_attr)) exit attr_loop

       if (debug) then
          print *,"checking attr: "
          print *,"name=",trim(chararray2string(this_attr%name)),&
               " value=",trim(chararray2string(this_attr%value))
       end if

       if (trim(attr_name) .eq. trim(chararray2string(this_attr%name))) then
          attr_found = .true.
          attr_value = chararray2string(this_attr%value)
          exit attr_loop
       end if

       ! try the next attribute in the list
       this_attr => this_attr%next_attr
    END DO attr_loop

    if (.not. attr_found) then
       if (present(silent)) then
          if (silent) then
             error_flag = error_reading_file
             return
          end if
       end if
       call logmsg(log_error,"ERROR in get_attr_value_from_node: "//&
            "could not find an attribute with name: ["//trim(attr_name)//&
            "] in this node. "//&
            "trim(xml_node%name) = ["//trim(chararray2string(xml_node%name))//&
            "]")
       error_flag = error_reading_file
       return
    end if

    ! done
    if (debug) then
       print *,"attribute successfully read: "
       print *,"==> this_attr%name = [", &
            trim(chararray2string(this_attr%name)),"]"
       print *,"==> this_attr%value = [", &
            trim(chararray2string(this_attr%value)),"]"
    end if

  end subroutine get_attr_value_from_node
    !  #]
  recursive subroutine delete_attr(xml_attr, error_flag)
    !  #[
    TYPE(node_attr_type), pointer     :: xml_attr
    integer,              intent(out) :: error_flag
 
    error_flag = no_error

    ! if more attributes are present, delete them first
    if (associated(xml_attr%next_attr)) then
       call delete_attr(xml_attr%next_attr, error_flag)
       if (error_flag .ne. no_error) return
    end if

    if (debug) then
          print *,"deleting attribute:",&
               " name=",trim(chararray2string(xml_attr%name)),&
               " value=",trim(chararray2string(xml_attr%value))
    end if

    deallocate(xml_attr%name)
    deallocate(xml_attr%value)
    deallocate(xml_attr)

  end subroutine delete_attr
    !  #]
  recursive function get_attributes(xml_attr) result(attr_text)
    !  #[
    TYPE(node_attr_type), pointer    :: xml_attr ! input    
    character(len=max_str_len) :: attr_text

    attr_text(:) = ' '
    if (associated(xml_attr)) then
       attr_text = " "//trim(chararray2string(xml_attr%name))//&
                   '="'//trim(chararray2string(xml_attr%value))//&
                   '"'//trim(get_attributes(xml_attr%next_attr))
    end if

  end function get_attributes
    !  #]
  !----------------------------------------

end module XML_module
