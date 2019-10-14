module XML_module
  !  #[ Description:
  !     A module containing interface routines with the
  !     explorer_file_handling library from the 
  !     ee_cfi_software package.
  !
  ! created by:  J. de Kloe, KNMI
  ! modifications:
  !   21-Jun-2005 D. Tan     Take model_name and version_number from input
  !   03-Jan-2006 J. de Kloe added code to force setting SaveNoEmptyTags
  !   02-Mar-2006 J. de Kloe added xml_tree_add_and_set_attribute
  !                          and added use of the xml_node_type
  !   04-Apr-2006 D. Tan     Cleanup in eof/error handling
  !   21-Jul-2006 J. de Kloe adapted to ee_cfi 3.5
  !   28-Jul-2006 J. de Kloe added deletion of tempfile and use of pid
  !   09-Mar-2007 D. Tan     Update ee_mph_name, ee_sph_name, make public
  !   07-May-2007 J. de Kloe added routine xml_check_node_exists
  !   11-Jun-2007 J. de Kloe adapted to new requirement that HDR files no
  !                          longer use Earth_Explorer_File root tag
  !   20-Jul-2007 J. de Kloe added subroutine xml_tree_set_schema()
  !   05-Nov-2007 J. de Kloe added subroutine xml_tree_set_namespace()
  !   12-Nov-2007 J. de Kloe implemented routine xml_tree_get_namespace
  !                          (a workaround for now that bypasses the
  !                           ee_cfi library)
  !   16-Jan-2008 J. de Kloe phase out integer kind i_ 
  !   28-Jan-2008 J. de Kloe added initialisation of pos variable
  !                          to suppres an uninitialized warning in g95
  !   26-Jan-2009 J. de Kloe adapted xml_check_node_exists to recognise
  !                          another c-error that might occur
  !   17-Mar-2009 J. de Kloe adapted to prevent some warnings on 
  !                          unused variables
  !   24-Nov-2010 J. de Kloe disable deallocation of the xmltree
  !                          in xml_print_error, to allow recovery
  !                          from xml errors in case of workarounds
  !                          for old L1B file formats
  !   01-Dec-2010 J. de Kloe add a silent flag to the subroutine
  !                          xml_tree_read_string_attribute
  !   08-Apr-2011 J. de Kloe add phys_unit handling to xml_add_SPH_item
  !   28-Apr-2011 J. de Kloe adapt to use on 64-bit platforms
  !   08-Sep-2011 J. de Kloe make all integers default to let it work on 64-bit
  !   10-Apr-2012 J. de Kloe make fully portable to 64-bit systems
  !   25-Feb-2014 J. de Kloe remove private declarations since these
  !                          generate warnings for some fortran compilers
  !                          (it is not allowed according to F90 standard)
  !   17-Mar-2014 J. de Kloe phase out verbosity module
  !   02-Dec-2014 J. de Kloe implement xml_tree_set_schema_version
  !   24-Feb-2015 J. de Kloe implement reading of schemaversion attribute
  !   04-Sep-2015 J. de kloe rearrange namespace handling
  !   14-Sep-2015 J. de kloe some new workarounds to fix namespace
  !                          reproducability issues
  !   09-Aug-2016 J. de Kloe add an extra check on the new optional
  !                          workaround_long_path parameter to the
  !                          xml_node_get_string subroutine
  !   12-Aug-2016 J. de Kloe add a similar optional parameter and check
  !                          in subroutine xml_tree_read_string_attribute
  !   15-Aug-2016 J. de Kloe reimplement path handling so the
  !                          workaround_long_path is no longer needed
  !   21-Jun-2017 J. de Kloe remove some no longer used variables
  !
  !  #]
  !  #[ Modules used:
  USE ErrorHandler, only: no_error, error_xml, error_reading_file, &
                          error_programming, error_opening_file,&
                          error_allocate, error_c_interface !, &
!                          error_not_yet_implemented
  USE c_support, only: remove_file, get_process_id
  USE LunManager, only: get_lun, free_lun
  USE numerics, only: i2_, i4_, i8_,nbytes_i4_,nbytes_i8_
  USE logging, only: logmsg, log_error
  USE stringtools, only: split_on_first_delimiter
  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none

  ! make all module contents private, unless explicitely stated otherwise
  !seems not to work correctly for Fortran90
  !private

  ! some constant parameters
  integer, parameter :: max_str_len    = 512
  integer, parameter :: xml_no_c_error = 0

  ! Earth Explorer specific string constants
  character(len=*), parameter :: ee_root_name = "Earth_Explorer_File"
  character(len=*), parameter :: ee_h_name    = "Earth_Explorer_Header"
  character(len=*), parameter :: ee_fh_name   = "Fixed_Header"
  character(len=*), parameter :: ee_vh_name   = "Variable_Header"
  character(len=*), parameter :: ee_mph_name  = "Main_Product_Header"
  character(len=*), parameter :: ee_sph_name  = "Specific_Product_Header"
  character(len=*), parameter :: uri_ns_header= "http://www.esa.int/schemas/ae/"
 
  ! a little struct to allow having an identical interface 
  ! with the simple_xml module
  type xml_node_type
     !private
     ! force this one to a 4-byte integer, since this also seems
     ! needed on my 64-linux machine
     integer                    :: x
     character(len=max_str_len) :: xml_schema_ref
     character(len=max_str_len) :: xml_namespace_uri
     character(len=max_str_len) :: schemaversion
  end type xml_node_type

  ! debug output or not
  logical, save :: debug = .false.

  logical, save :: xmlns_tag_found_during_load = .false.
  logical, save :: schemaversion_found_during_load = .false.
  
  logical, save :: module_is_initialised = .false.
  !  #]
  !  #[ interface definitions of the external c library routines/functions
  ! making the interfaces explicit enables the fortran compiler 
  ! to check the parameter types, and thus prevents programming errors
  ! (this replaces the old external statement)

  ! interface definition to a little helper function                            
  ! that requests the size of a c long type                                     
  ! (returns the value of sizeof(long))                                         
  interface
     function get_size_of_long() result(size)
       USE numerics, only:i2_
       integer(i2_) :: size
     end function get_size_of_long
  end interface

  interface
     subroutine force_SaveNoEmptyTags()
     end subroutine force_SaveNoEmptyTags
  end interface

  interface
     function xf_tree_create_c4(c_error) result(xml_tree)
       USE numerics, only: i4_
       integer(i4_) :: c_error  ! result
       integer(i4_) :: xml_tree ! result
     end function xf_tree_create_c4
     function xf_tree_create_c8(c_error) result(xml_tree)
       USE numerics, only: i8_
       integer(i8_) :: c_error  ! result
       integer(i8_) :: xml_tree ! result
     end function xf_tree_create_c8
  end interface

  interface
     subroutine xf_tree_create_root_c4(xml_tree,name,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: name     ! input
       integer(i4_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_create_root_c4
     subroutine xf_tree_create_root_c8(xml_tree,name,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: name     ! input
       integer(i8_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_create_root_c8
  end interface

  interface
     subroutine xf_tree_write_c4(xml_tree,filename,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: filename ! input
       integer(i4_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_write_c4
     subroutine xf_tree_write_c8(xml_tree,filename,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: filename ! input
       integer(i8_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_write_c8
  end interface

  interface
     subroutine xf_set_schema_c4(filename,xml_schema_ref,action,c_error) 
       USE numerics, only: i4_
       character(len=*), intent(in)  :: filename       ! input
       character(len=*), intent(in)  :: xml_schema_ref ! input
       integer(i4_),     intent(in)  :: action         ! input
       integer(i4_),     intent(out) :: c_error        ! result
     end subroutine xf_set_schema_c4
     subroutine xf_set_schema_c8(filename,xml_schema_ref,action,c_error) 
       USE numerics, only: i8_
       character(len=*), intent(in)  :: filename       ! input
       character(len=*), intent(in)  :: xml_schema_ref ! input
       integer(i8_),     intent(in)  :: action         ! input
       integer(i8_),     intent(out) :: c_error        ! result
     end subroutine xf_set_schema_c8
  end interface

  interface
     subroutine xf_error_msg(error_message)
       character(len=*), intent(out)  :: error_message
     end subroutine xf_error_msg
  end interface

  interface
     subroutine xf_tree_cleanup_all_parser()
     end subroutine xf_tree_cleanup_all_parser
  end interface

  interface
     subroutine xf_tree_cleanup_parser_c4(xml_tree,c_error)
       USE numerics, only: i4_
       integer(i4_), intent(in)  :: xml_tree ! input
       integer(i4_), intent(out) :: c_error  ! result
     end subroutine xf_tree_cleanup_parser_c4
     subroutine xf_tree_cleanup_parser_c8(xml_tree,c_error)
       USE numerics, only: i8_
       integer(i8_), intent(in)  :: xml_tree ! input
       integer(i8_), intent(out) :: c_error  ! result
     end subroutine xf_tree_cleanup_parser_c8
  end interface

  interface
     subroutine xf_tree_add_child_c4(xml_tree,parent,name,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: parent   ! input
       character(len=*), intent(in)  :: name     ! input
       integer(i4_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_add_child_c4
     subroutine xf_tree_add_child_c8(xml_tree,parent,name,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: parent   ! input
       character(len=*), intent(in)  :: name     ! input
       integer(i8_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_add_child_c8
  end interface

  interface
     subroutine xf_tree_set_str_node_value_c4(xml_tree,&
          path,text,formatstring,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree     ! input
       character(len=*), intent(in)  :: path         ! input
       character(len=*), intent(in)  :: text         ! input
       character(len=*), intent(in)  :: formatstring ! input
       integer(i4_),     intent(out) :: c_error      ! result
     end subroutine xf_tree_set_str_node_value_c4
     subroutine xf_tree_set_str_node_value_c8(xml_tree,&
          path,text,formatstring,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree     ! input
       character(len=*), intent(in)  :: path         ! input
       character(len=*), intent(in)  :: text         ! input
       character(len=*), intent(in)  :: formatstring ! input
       integer(i8_),     intent(out) :: c_error      ! result
     end subroutine xf_tree_set_str_node_value_c8
  end interface

  interface
     subroutine xf_tree_add_attribute_c4(xml_tree,path,attr,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree     ! input
       character(len=*), intent(in)  :: path         ! input
       character(len=*), intent(in)  :: attr         ! input
       integer(i4_),     intent(out) :: c_error      ! result
     end subroutine xf_tree_add_attribute_c4
     subroutine xf_tree_add_attribute_c8(xml_tree,path,attr,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree     ! input
       character(len=*), intent(in)  :: path         ! input
       character(len=*), intent(in)  :: attr         ! input
       integer(i8_),     intent(out) :: c_error      ! result
     end subroutine xf_tree_add_attribute_c8
  end interface

  interface
     subroutine xf_tree_create_header_c4(xml_tree,header_type,c_error) 
       USE numerics, only: i4_
       integer(i4_), intent(in)  :: xml_tree    ! input
       integer(i4_), intent(in)  :: header_type ! input
       integer(i4_), intent(out) :: c_error     ! result
     end subroutine xf_tree_create_header_c4
     subroutine xf_tree_create_header_c8(xml_tree,header_type,c_error) 
       USE numerics, only: i8_
       integer(i8_), intent(in)  :: xml_tree    ! input
       integer(i8_), intent(in)  :: header_type ! input
       integer(i8_), intent(out) :: c_error     ! result
     end subroutine xf_tree_create_header_c8
  end interface

  interface
     subroutine xf_tree_set_fixed_hdr_items_c4(xml_tree,&
          file_name, file_description, notes, mission, file_class, file_type,&
          validity_start, validity_stop, file_version, system, creator, &
          creator_version, creation_date, c_error)
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree         ! input
       character(len=*), intent(in)  :: file_name        ! input
       character(len=*), intent(in)  :: file_description ! input
       character(len=*), intent(in)  :: notes            ! input
       character(len=*), intent(in)  :: mission          ! input
       character(len=*), intent(in)  :: file_class       ! input
       character(len=*), intent(in)  :: file_type        ! input
       character(len=*), intent(in)  :: validity_start   ! input
       character(len=*), intent(in)  :: validity_stop    ! input
       integer(i4_),     intent(in)  :: file_version     ! input
       character(len=*), intent(in)  :: system           ! input
       character(len=*), intent(in)  :: creator          ! input
       character(len=*), intent(in)  :: creator_version  ! input
       character(len=*), intent(in)  :: creation_date    ! input
       integer(i4_),     intent(out) :: c_error          ! result
     end subroutine xf_tree_set_fixed_hdr_items_c4
     subroutine xf_tree_set_fixed_hdr_items_c8(xml_tree,&
          file_name, file_description, notes, mission, file_class, file_type,&
          validity_start, validity_stop, file_version, system, creator, &
          creator_version, creation_date, c_error)
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree         ! input
       character(len=*), intent(in)  :: file_name        ! input
       character(len=*), intent(in)  :: file_description ! input
       character(len=*), intent(in)  :: notes            ! input
       character(len=*), intent(in)  :: mission          ! input
       character(len=*), intent(in)  :: file_class       ! input
       character(len=*), intent(in)  :: file_type        ! input
       character(len=*), intent(in)  :: validity_start   ! input
       character(len=*), intent(in)  :: validity_stop    ! input
       integer(i8_),     intent(in)  :: file_version     ! input
       character(len=*), intent(in)  :: system           ! input
       character(len=*), intent(in)  :: creator          ! input
       character(len=*), intent(in)  :: creator_version  ! input
       character(len=*), intent(in)  :: creation_date    ! input
       integer(i8_),     intent(out) :: c_error          ! result
     end subroutine xf_tree_set_fixed_hdr_items_c8
  end interface

  interface
     subroutine xf_tree_get_fixed_hdr_items_c4(xml_tree,&
          file_name, file_description, notes, mission, file_class, file_type,&
          validity_start, validity_stop, file_version_i4, system, creator, &
          creator_version, creation_date, c_error)
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree         ! input
       character(len=*), intent(out) :: file_name        ! result
       character(len=*), intent(out) :: file_description ! result
       character(len=*), intent(out) :: notes            ! result
       character(len=*), intent(out) :: mission          ! result
       character(len=*), intent(out) :: file_class       ! result
       character(len=*), intent(out) :: file_type        ! result
       character(len=*), intent(out) :: validity_start   ! result
       character(len=*), intent(out) :: validity_stop    ! result
       integer(i4_),     intent(out) :: file_version_i4  ! result
       character(len=*), intent(out) :: system           ! result
       character(len=*), intent(out) :: creator          ! result
       character(len=*), intent(out) :: creator_version  ! result
       character(len=*), intent(out) :: creation_date    ! result
       integer(i4_),     intent(out) :: c_error          ! result
     end subroutine xf_tree_get_fixed_hdr_items_c4
     subroutine xf_tree_get_fixed_hdr_items_c8(xml_tree,&
          file_name, file_description, notes, mission, file_class, file_type,&
          validity_start, validity_stop, file_version_i4, system, creator, &
          creator_version, creation_date, c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree         ! input
       character(len=*), intent(out) :: file_name        ! result
       character(len=*), intent(out) :: file_description ! result
       character(len=*), intent(out) :: notes            ! result
       character(len=*), intent(out) :: mission          ! result
       character(len=*), intent(out) :: file_class       ! result
       character(len=*), intent(out) :: file_type        ! result
       character(len=*), intent(out) :: validity_start   ! result
       character(len=*), intent(out) :: validity_stop    ! result
       integer(i8_),     intent(out) :: file_version_i4  ! result
       character(len=*), intent(out) :: system           ! result
       character(len=*), intent(out) :: creator          ! result
       character(len=*), intent(out) :: creator_version  ! result
       character(len=*), intent(out) :: creation_date    ! result
       integer(i8_),     intent(out) :: c_error          ! result
     end subroutine xf_tree_get_fixed_hdr_items_c8
  end interface

  interface
     function xf_tree_init_parser_c4(filename, c_error) result(xml_tree)
       USE numerics, only: i4_
       integer(i4_)     :: xml_tree    ! input
       character(len=*), intent(in) :: filename    ! input
       integer(i4_)     :: c_error     ! result
     end function xf_tree_init_parser_c4
     function xf_tree_init_parser_c8(filename, c_error) result(xml_tree)
       USE numerics, only: i8_
       integer(i8_)     :: xml_tree    ! input
       character(len=*), intent(in) :: filename    ! input
       integer(i8_)     :: c_error     ! result
     end function xf_tree_init_parser_c8
  end interface

  interface
     subroutine xf_tp_read_string_node_value_c4(xml_tree,path,value,c_error)
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree    ! input
       character(len=*), intent(in)  :: path        ! input
       character(len=*), intent(out) :: value       ! result
       integer(i4_),     intent(out) :: c_error     ! result
     end subroutine xf_tp_read_string_node_value_c4
     subroutine xf_tp_read_string_node_value_c8(xml_tree,path,value,c_error)
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree    ! input
       character(len=*), intent(in)  :: path        ! input
       character(len=*), intent(out) :: value       ! result
       integer(i8_),     intent(out) :: c_error     ! result
     end subroutine xf_tp_read_string_node_value_c8
  end interface

  interface
     subroutine xf_tree_go_to_path_node_c4(xml_tree,path,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree    ! input
       character(len=*), intent(in)  :: path        ! input
       integer(i4_),     intent(out) :: c_error     ! result
     end subroutine xf_tree_go_to_path_node_c4
     subroutine xf_tree_go_to_path_node_c8(xml_tree,path,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree    ! input
       character(len=*), intent(in)  :: path        ! input
       integer(i8_),     intent(out) :: c_error     ! result
     end subroutine xf_tree_go_to_path_node_c8
  end interface

  interface
     subroutine xf_tree_rewind_c4(xml_tree,c_error)
       USE numerics, only: i4_
       integer(i4_), intent(in)  :: xml_tree    ! input
       integer(i4_), intent(out) :: c_error     ! result
     end subroutine xf_tree_rewind_c4
     subroutine xf_tree_rewind_c8(xml_tree,c_error)
       USE numerics, only: i8_
       integer(i8_), intent(in)  :: xml_tree    ! input
       integer(i8_), intent(out) :: c_error     ! result
     end subroutine xf_tree_rewind_c8
  end interface

  interface
     subroutine  xf_tree_get_curr_elem_name_c4(xml_tree,name,c_error)
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree    ! input
       character(len=*), intent(out) :: name        ! output
       integer(i4_),     intent(out) :: c_error     ! output
     end subroutine xf_tree_get_curr_elem_name_c4
     subroutine  xf_tree_get_curr_elem_name_c8(xml_tree,name,c_error)
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree    ! input
       character(len=*), intent(out) :: name        ! output
       integer(i8_),     intent(out) :: c_error     ! output
     end subroutine xf_tree_get_curr_elem_name_c8
  end interface

  interface
     function get_xf_header_format_eef_c4() result(header_type)
       USE numerics, only: i4_
       integer(i4_) :: header_type ! result
     end function get_xf_header_format_eef_c4
     function get_xf_header_format_eef_c8() result(header_type)
       USE numerics, only: i8_
       integer(i8_) :: header_type ! result
     end function get_xf_header_format_eef_c8
  end interface

  interface
     function get_xf_header_format_hdr_c4() result(header_type)
       USE numerics, only: i4_
       integer(i4_) :: header_type ! result
     end function get_xf_header_format_hdr_c4
     function get_xf_header_format_hdr_c8() result(header_type)
       USE numerics, only: i8_
       integer(i8_) :: header_type ! result
     end function get_xf_header_format_hdr_c8
  end interface

  interface
     function get_xf_max_error_msg_length_c4() result(max_err_length)
       USE numerics, only: i4_
       integer(i4_) :: max_err_length ! result
     end function get_xf_max_error_msg_length_c4
     function get_xf_max_error_msg_length_c8() result(max_err_length)
       USE numerics, only: i8_
       integer(i8_) :: max_err_length ! result
     end function get_xf_max_error_msg_length_c8
  end interface

  interface
     function get_xf_max_value_length_c4() result(max_val_length)
       USE numerics, only: i4_
       integer(i4_) :: max_val_length ! result
     end function get_xf_max_value_length_c4
     function get_xf_max_value_length_c8() result(max_val_length)
       USE numerics, only: i8_
       integer(i8_) :: max_val_length ! result
     end function get_xf_max_value_length_c8
  end interface

  interface
     function get_xf_max_path_length_c4() result(max_path_length)
       USE numerics, only: i4_
       integer(i4_) :: max_path_length ! result
     end function get_xf_max_path_length_c4
     function get_xf_max_path_length_c8() result(max_path_length)
       USE numerics, only: i8_
       integer(i8_) :: max_path_length ! result
     end function get_xf_max_path_length_c8
  end interface

  interface
     function get_xf_cfi_ok_c4() result(cfi_ok_code)
       USE numerics, only: i4_
       integer(i4_) :: cfi_ok_code ! result
     end function get_xf_cfi_ok_c4
     function get_xf_cfi_ok_c8() result(cfi_ok_code)
       USE numerics, only: i8_
       integer(i8_) :: cfi_ok_code ! result
     end function get_xf_cfi_ok_c8
  end interface

  interface
     function get_xf_cfi_empty_element_c4() result(cfi_empty_element)
       USE numerics, only: i4_
       integer(i4_) :: cfi_empty_element ! result
     end function get_xf_cfi_empty_element_c4
     function get_xf_cfi_empty_element_c8() result(cfi_empty_element)
       USE numerics, only: i8_
       integer(i8_) :: cfi_empty_element ! result
     end function get_xf_cfi_empty_element_c8
  end interface

  interface
     function get_xf_cfi_bad_input_arg_c4() result(cfi_bad_input_argument)
       USE numerics, only: i4_
       integer(i4_) :: cfi_bad_input_argument ! result
     end function get_xf_cfi_bad_input_arg_c4
     function get_xf_cfi_bad_input_arg_c8() result(cfi_bad_input_argument)
       USE numerics, only: i8_
       integer(i8_) :: cfi_bad_input_argument ! result
     end function get_xf_cfi_bad_input_arg_c8
  end interface

  interface
     function get_xf_cfi_no_element_found_c4() result(cfi_no_element_found)
       USE numerics, only: i4_
       integer(i4_) :: cfi_no_element_found ! result
     end function get_xf_cfi_no_element_found_c4
     function get_xf_cfi_no_element_found_c8() result(cfi_no_element_found)
       USE numerics, only: i8_
       integer(i8_) :: cfi_no_element_found ! result
     end function get_xf_cfi_no_element_found_c8
  end interface

  interface
     function get_xf_change_schema_and_ver_c4() &
          !   1234567890123456789012345678901
          result(xf_change_schema_and_version)
       USE numerics, only: i4_
       integer(i4_) :: xf_change_schema_and_version ! result
     end function get_xf_change_schema_and_ver_c4
     function get_xf_change_schema_and_ver_c8() &
          result(xf_change_schema_and_version)
       USE numerics, only: i8_
       integer(i8_) :: xf_change_schema_and_version ! result
     end function get_xf_change_schema_and_ver_c8
  end interface

  interface
     function get_xf_delete_all_c4() &
          result(xf_delete_all)
       USE numerics, only: i4_
       integer(i4_) :: xf_delete_all ! result
     end function get_xf_delete_all_c4
     function get_xf_delete_all_c8() &
          result(xf_delete_all)
       USE numerics, only: i8_
       integer(i8_) :: xf_delete_all ! result
     end function get_xf_delete_all_c8
  end interface

  interface
     subroutine xf_tree_remove_node_c4(xml_tree,name,c_error) 
       USE numerics, only: i4_
       integer(i4_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: name     ! input
       integer(i4_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_remove_node_c4
     subroutine xf_tree_remove_node_c8(xml_tree,name,c_error) 
       USE numerics, only: i8_
       integer(i8_),     intent(in)  :: xml_tree ! input
       character(len=*), intent(in)  :: name     ! input
       integer(i8_),     intent(out) :: c_error  ! result
     end subroutine xf_tree_remove_node_c8
  end interface

  !  #]             
  !  #[ Module interface
  ! specify which routines are public, so are part of the interface
  ! to this module
  ! public parameters
  public :: max_str_len, ee_root_name, ee_vh_name, &
            ee_mph_name, ee_sph_name, ee_fh_name, ee_h_name, &
            uri_ns_header
  ! public types
  public ::  xml_node_type
  ! public functions/subroutines
  public :: Init_XML, create_xml_tree, delete_xml_tree, &
            xml_tree_create_header, xml_set_fixed_header, &
            xml_get_fixed_header, xml_tree_create_root, &
            xml_tree_add_child, xml_tree_add_attribute,&
            xml_tree_set_string_node_value, xml_node_get_string, &
            xml_tree_write, xml_load_file, xml_tree_print, &
            check_length_xml_item, check_string_length, &
            xml_tree_read_string_attribute, xml_add_SPH_item, &
            xml_tree_add_and_set_attribute, xml_check_node_exists, &
            xml_tree_set_namespace, xml_tree_get_namespace
  !  #]
contains
  !------------------------------------------
  ! public functions/subroutines
  subroutine Init_XML(error_flag, debugoutput)
    !  #[
    integer,           intent(out) :: error_flag
    logical, optional, intent(in)  :: debugoutput

    ! local variables
    integer(i2_) :: longsize
    integer :: exp_xml_no_c_error
    integer :: exp_max_value_length
    integer :: exp_max_path_length
    integer :: exp_max_error_msg_length

    error_flag = no_error
    longsize = get_size_of_long()

    IF (present(debugoutput)) debug = debugoutput

    if (longsize .eq. nbytes_i4_) then
       exp_xml_no_c_error       = int(get_xf_cfi_ok_c4())
       exp_max_value_length     = int(get_xf_max_value_length_c4())
       exp_max_path_length      = int(get_xf_max_path_length_c4())
       exp_max_error_msg_length = int(get_xf_max_error_msg_length_c4())
    else
       exp_xml_no_c_error       = int(get_xf_cfi_ok_c8())
       exp_max_value_length     = int(get_xf_max_value_length_c8())
       exp_max_path_length      = int(get_xf_max_path_length_c8())
       exp_max_error_msg_length = int(get_xf_max_error_msg_length_c8())
    end if

    ! get some numbers from the explorer_file_handling.h header file
    ! and check whether we have set our constants correct or not
    IF (xml_no_c_error .ne. exp_xml_no_c_error) THEN
       print *,"ERROR: the value of the xml_no_c_error parameter is wrong!"
       print *,"the module xml_module (in ee_cfi_wrapper) will not work"
       print *,"correctly until this is fixed !!!"
       error_flag = error_programming
       return
    END IF
    IF (max_str_len .lt. exp_max_value_length) THEN
       print *,"WARNING: the value of max_str_len may be too low!"
       print *,"WARNING: max_str_len = ",max_str_len
       print *,"but get_xf_max_value_length() = ",exp_max_value_length
    END IF
    IF (max_str_len .lt. exp_max_path_length) THEN
       print *,"WARNING: the value of max_str_len may be too low!"
       print *,"WARNING: max_str_len = ",max_str_len
       print *,"but get_xf_max_path_length() = ",exp_max_path_length
    END IF
    IF (max_str_len .lt. exp_max_error_msg_length) THEN
       print *,"WARNING: the value of max_str_len may be too low!"
       print *,"WARNING: max_str_len = ",max_str_len
       print *,"but get_xf_max_error_msg_length() = ",exp_max_error_msg_length
    END IF

    call force_SaveNoEmptyTags()

    module_is_initialised = .true.

  end subroutine Init_XML
    !  #]
  subroutine create_xml_tree(xml_tree, error_flag)
    !  #[ create a new empty tree
    TYPE(xml_node_type), pointer :: xml_tree
    !integer, intent(out) :: xml_tree
    integer, intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: status
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. module_is_initialised) THEN
       call Init_XML(error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    allocate(xml_tree, STAT=status)
    if (status .ne. 0) then
       print *,"allocation problem in function create_xml_tree"
       nullify(xml_tree)
       error_flag = error_allocate
       return
    end if

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       xml_tree%x = int(xf_tree_create_c4(c_error_c4))
       c_error = int(c_error_c4)
    else
       xml_tree%x = int(xf_tree_create_c8(c_error_c8))
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_create()"
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

    xml_tree%xml_schema_ref(:) = ' '
    xml_tree%xml_namespace_uri(:) = ' '
    xml_tree%schemaversion(:) = ' '

  end subroutine create_xml_tree
    !  #]
  subroutine delete_xml_tree(xml_tree, error_flag)
    !  #[ free the memory used by the xml tree
    TYPE(xml_node_type), pointer :: xml_tree
    !integer, intent(in)  :: xml_tree
    integer, intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    ! WARNING: this xf routine seems to forget to reset the error
    ! flag in case of no errors, which may cause problems, therefore
    ! we should always initialise the error to 0 before
    ! calling any of the xf routines ....
    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_cleanup_parser_c4(x_node_c4, c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_cleanup_parser_c8(x_node_c8, c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_cleanup_parser()"
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

    xmlns_tag_found_during_load = .false.
    schemaversion_found_during_load = .false.
    
    deallocate(xml_tree)
    IF (debug) print *,"xml_tree has been deleted"

  end subroutine delete_xml_tree
    !  #]
  subroutine xml_tree_create_header(xml_tree, xml_root, error_flag)
    !  #[ create a blank header (fixed+variable)
    TYPE(xml_node_type), pointer  :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: xml_root
    integer,          intent(out) :: error_flag

    ! local variable
    integer(i2_) :: longsize
    integer(i4_) :: header_type_c4
    integer(i8_) :: header_type_c8
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    ! NOTE: the header may exist below the<Earth_Explorer_File> root tag
    !       or just start with the file <Earth_Explorer_Header>
    !       depending on whether we are generating a .EEF or a .HDR file

    IF ( (trim(xml_root) .ne. ee_h_name)    .and. &
         (trim(xml_root) .ne. ee_root_name)       )THEN
       print *,"ERROR in xml_tree_create_header():"
       print *,"expected the xml_root to be: ",ee_root_name
       print *,"or:                          ",ee_h_name
       print *,"but found: ",trim(xml_root)
       print *,"These header routines are for reading/writing"
       print *,"the ee_cfi xml format only !"
       error_flag = error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       if (trim(xml_root) .eq. ee_root_name) &
            header_type_c4 = get_xf_header_format_eef_c4()
       if (trim(xml_root) .eq. ee_h_name) &
            header_type_c4 = get_xf_header_format_hdr_c4()
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_create_header_c4(x_node_c4, header_type_c4, c_error_c4)
       c_error = int(c_error_c4)
    else
       if (trim(xml_root) .eq. ee_root_name) &
            header_type_c8 = get_xf_header_format_eef_c8()
       if (trim(xml_root) .eq. ee_h_name) &
            header_type_c8 = get_xf_header_format_hdr_c8()
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_create_header_c8(x_node_c8, header_type_c8, c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_create_header()"
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

  end subroutine xml_tree_create_header
    !  #]
  subroutine xml_set_fixed_header(xml_tree, path_FH, &
       file_name, file_description, &
       notes, mission, file_class, file_type, validity_start, validity_stop,&
       file_version, system, creator, creator_version, creation_date, &
       error_flag)
    !  #[
    TYPE(xml_node_type), pointer :: xml_tree     ! modified after return
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: path_FH     ! input
    character(len=*), intent(in)  :: file_name
    character(len=*), intent(in)  :: file_description
    character(len=*), intent(in)  :: notes
    character(len=*), intent(in)  :: mission
    character(len=*), intent(in)  :: file_class
    character(len=*), intent(in)  :: file_type 
    character(len=*), intent(in)  :: validity_start
    character(len=*), intent(in)  :: validity_stop
    integer,          intent(in)  :: file_version
    character(len=*), intent(in)  :: system
    character(len=*), intent(in)  :: creator
    character(len=*), intent(in)  :: creator_version
    character(len=*), intent(in)  :: creation_date
    integer,          intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    integer(i4_) :: file_version_c4
    integer(i8_) :: file_version_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       file_version_c4 = int(file_version,i4_)
       call xf_tree_set_fixed_hdr_items_c4(x_node_c4, &
            string_f90_to_c(file_name),      string_f90_to_c(file_description),&
            string_f90_to_c(notes),          string_f90_to_c(mission), &
            string_f90_to_c(file_class),     string_f90_to_c(file_type), &
            string_f90_to_c(validity_start), string_f90_to_c(validity_stop) ,&
            file_version_c4,                 string_f90_to_c(system), &
            string_f90_to_c(creator),        string_f90_to_c(creator_version), &
            string_f90_to_c(creation_date),  c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       file_version_c8 = file_version
       call xf_tree_set_fixed_hdr_items_c8(x_node_c8, &
            string_f90_to_c(file_name),      string_f90_to_c(file_description),&
            string_f90_to_c(notes),          string_f90_to_c(mission), &
            string_f90_to_c(file_class),     string_f90_to_c(file_type), &
            string_f90_to_c(validity_start), string_f90_to_c(validity_stop) ,&
            file_version_c8,                 string_f90_to_c(system), &
            string_f90_to_c(creator),        string_f90_to_c(creator_version), &
            string_f90_to_c(creation_date),  c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_set_fixed_hdr_items()"
       call xml_print_error(c_error)
       ! this next print is just to prevent "unused warnings" for this item
       print *,"path_FH = "//trim(path_FH)
       error_flag = error_xml
       return
    END IF

  end subroutine xml_set_fixed_header
    !  #]

! this routine is currently not used!!!
! TODO: to make the code consistent add a corresponding routine
! into the simple_xml module as well.

  subroutine xml_get_fixed_header(xml_tree, path_FH, &
       file_name, file_description, &
       notes, mission, file_class, file_type, validity_start, validity_stop,&
       file_version, system, creator, creator_version, creation_date, &
       error_flag)
    !  #[
    TYPE(xml_node_type),        pointer :: xml_tree        ! input
    !integer,                    intent(in)  :: xml_tree
    character(len=*),           intent(in)  :: path_FH     ! input
    character(len=max_str_len), intent(out) :: file_name
    character(len=max_str_len), intent(out) :: file_description
    character(len=max_str_len), intent(out) :: notes
    character(len=max_str_len), intent(out) :: mission
    character(len=max_str_len), intent(out) :: file_class
    character(len=max_str_len), intent(out) :: file_type 
    character(len=max_str_len), intent(out) :: validity_start
    character(len=max_str_len), intent(out) :: validity_stop
    integer,                    intent(out) :: file_version
    character(len=max_str_len), intent(out) :: system
    character(len=max_str_len), intent(out) :: creator
    character(len=max_str_len), intent(out) :: creator_version
    character(len=max_str_len), intent(out) :: creation_date
    integer,                    intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    integer(i4_) :: file_version_c4
    integer(i8_) :: file_version_c8
    character(len=max_str_len) :: &
         c_file_name, c_file_description, c_notes, c_mission, &
         c_file_class, c_file_type, c_validity_start, c_validity_stop,&
         c_system, c_creator, c_creator_version, c_creation_date

    ! init
    error_flag = no_error
    longsize = get_size_of_long()

    file_name(:)        = ' '
    file_description(:) = ' '
    notes(:)            = ' '
    mission(:)          = ' '
    file_class(:)       = ' '
    file_type(:)        = ' '
    validity_start(:)   = ' '
    validity_stop(:)    = ' '
    system(:)           = ' '
    creator(:)          = ' '
    creator_version(:)  = ' '
    creation_date(:)    = ' '

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_get_fixed_hdr_items_c4(x_node_c4, &
            c_file_name, c_file_description, c_notes, c_mission, &
            c_file_class, c_file_type, c_validity_start, c_validity_stop,&
            file_version_c4, c_system, c_creator, c_creator_version, &
            c_creation_date,  c_error_c4)
       file_version = int(file_version_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_get_fixed_hdr_items_c8(x_node_c8, &
            c_file_name, c_file_description, c_notes, c_mission, &
            c_file_class, c_file_type, c_validity_start, c_validity_stop,&
            file_version_c8, c_system, c_creator, c_creator_version, &
            c_creation_date,  c_error_c8)
       file_version = int(file_version_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_get_fixed_hdr_items()"
       call xml_print_error(c_error)
       ! this next print is just to prevent "unused warnings" for this item
       print *,"path_FH = "//trim(path_FH)
       error_flag = error_xml
       return
    END IF

    file_name = string_c_to_f90(c_file_name)
    file_description = string_c_to_f90(c_file_description)
    notes            = string_c_to_f90(c_notes)
    mission          = string_c_to_f90(c_mission)
    file_class       = string_c_to_f90(c_file_class)
    file_type        = string_c_to_f90(c_file_type)
    validity_start   = string_c_to_f90(c_validity_start)
    validity_stop    = string_c_to_f90(c_validity_stop)
    !file_version     = int(file_version_c4) or int(file_version_c8)
    system           = string_c_to_f90(c_system)
    creator          = string_c_to_f90(c_creator)
    creator_version  = string_c_to_f90(c_creator_version)
    creation_date    = string_c_to_f90(c_creation_date)

  end subroutine xml_get_fixed_header
    !  #]
  subroutine xml_add_SPH_item(xml_tree, path_in, item_name, item, &
                              error_flag, phys_unit)
    !  #[
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,             intent(in)  :: xml_tree   ! points to updated struct
    character(len=*),    intent(in)  :: path_in
    character(len=*),    intent(in)  :: item_name
    character(len=*),    intent(in)  :: item
    integer,             intent(out) :: error_flag
    character(len=*), optional, intent(in) :: phys_unit ! optional input

    ! local variables
    character(len=max_str_len) :: path

    error_flag = no_error

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    
    path = trim(path_in)//"/"//ee_vh_name//"/"//ee_sph_name
    call xml_tree_add_child(xml_tree,path,item_name,error_flag)
    IF (error_flag .ne. no_error) return

    path = trim(path)//"/"//trim(item_name)
    call xml_tree_set_string_node_value(xml_tree,path,trim(adjustl(item)),&
                                        error_flag)
    IF (error_flag .ne. no_error) return

    if (present(phys_unit)) then
       call xml_tree_add_and_set_attribute(xml_tree,path,&
                                           "unit", trim(phys_unit),&
                                           error_flag)
    end if

  end subroutine xml_add_SPH_item
    !  #]                           
  subroutine xml_tree_create_root(xml_tree, name, error_flag)
    !  #[ define the root element
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: name
    integer,          intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_create_root_c4(x_node_c4, string_f90_to_c(name), &
                                   c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_create_root_c8(x_node_c8, string_f90_to_c(name), &
                                   c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_create_root()"
       print *,"named ",trim(name)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

  end subroutine xml_tree_create_root
    !  #]
  subroutine xml_tree_add_child(xml_tree,path,name,error_flag)
    !  #[ add a child element below the given path
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: path
    character(len=*), intent(in)  :: name
    integer,          intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_add_child_c4(x_node_c4,string_f90_to_c(path),&
                                 string_f90_to_c(name),c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_add_child_c8(x_node_c8,string_f90_to_c(path),&
                                 string_f90_to_c(name),c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_add_child()"
       print *,"with path: ",trim(path)
       print *,"and name:  ",trim(name)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

  end subroutine xml_tree_add_child
    !  #]
  subroutine xml_tree_add_attribute(xml_tree,path,attribute,error_flag)
    !  #[ add an empty attribute to the given path
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: path
    character(len=*), intent(in)  :: attribute
    integer,          intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_add_attribute_c4(x_node_c4,string_f90_to_c(path),&
                                     string_f90_to_c(attribute),c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_add_attribute_c8(x_node_c8,string_f90_to_c(path),&
                                     string_f90_to_c(attribute),c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_add_attribute()"
       print *,"with path:     ",trim(path)
       print *,"and attribute: ",trim(attribute)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF
    
  end subroutine xml_tree_add_attribute
    !  #]
  subroutine xml_tree_add_and_set_attribute(xml_tree,path,attr_name,&
                                            attr_value,error_flag)
    !  #[ add an attribute to the given path and fill it
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: path
    character(len=*), intent(in)  :: attr_name
    character(len=*), intent(in)  :: attr_value
    integer,          intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    character(len=10) :: strformat

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    ! add a new empty attribute to the given path
    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_add_attribute_c4(x_node_c4,string_f90_to_c(path),&
                                     string_f90_to_c(attr_name),c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_add_attribute_c8(x_node_c8,string_f90_to_c(path),&
                                     string_f90_to_c(attr_name),c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_add_attribute()"
       print *,"with path:     ",trim(path)
       print *,"and attribute: ",trim(attr_name)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF
    
    c_error = xml_no_c_error ! init to be sure
    strformat = "%s"
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_set_str_node_value_c4( &
            x_node_c4, string_f90_to_c(trim(path)//"/@"//trim(attr_name)), &
            string_f90_to_c(attr_value), string_f90_to_c(strformat), c_error_c4)
        c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_set_str_node_value_c8( &
            x_node_c8, string_f90_to_c(trim(path)//"/@"//trim(attr_name)), &
            string_f90_to_c(attr_value), string_f90_to_c(strformat), c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_set_str_node_value()"
       print *,"with path:           ",trim(path)
       print *,"and attribute name:  ",trim(attr_name)
       print *,"and attribute value: ",trim(attr_value)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF
    
  end subroutine xml_tree_add_and_set_attribute
    !  #]
  subroutine xml_tree_read_string_attribute(xml_tree,path,attr_name,&
                                            attr_value, error_flag, silent)
    !  #[ get an attribute value from a given path
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: path
    character(len=*), intent(in)  :: attr_name
    character(len=*), intent(out) :: attr_value
    integer,          intent(out) :: error_flag
    logical, optional, intent(in) :: silent
    
    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    character(len=max_str_len) :: c_string_attr_value, remaining_path
    logical :: be_silent

    error_flag = no_error
    attr_value(:) = ' '
    longsize = get_size_of_long()

    be_silent = .false.
    if (present(silent)) be_silent = silent

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    attr_value(:) = ' '
    
    call walk_path_if_needed(xml_tree, path, remaining_path, error_flag)
    if (error_flag .ne. no_error) return
       
    ! this code seems not to work with ee_cfi library 3.4
    ! this is a BUG in this library ! (still a problem for 3.7.1)
    !call xf_tree_read_string_attribute(xml_tree,string_f90_to_c(path),&
    !              string_f90_to_c(attr_name),c_string_attr_value,c_error)
    ! replace this by the following call:
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tp_read_string_node_value_c4(x_node_c4, &
            string_f90_to_c(trim(remaining_path)//"/@"//trim(attr_name)), &
            c_string_attr_value, c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tp_read_string_node_value_c8(x_node_c8, &
            string_f90_to_c(trim(remaining_path)//"/@"//trim(attr_name)), &
            c_string_attr_value, c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       if (.not. be_silent) then
          print *,"c_error = ",c_error
          print *,"occurred when calling: xf_tp_read_string_node_value()"
          !print *,"occurred when calling: xf_tree_read_string_attribute()"
          print *,"with path:          ",trim(path)
          print *,"and with remaining_path: ",trim(remaining_path)
          print *,"and attribute name: ",trim(attr_name)
          call xml_print_error(c_error)
       end if
       error_flag = error_xml
       return
    END IF

    attr_value = string_c_to_f90(c_string_attr_value)
    
  end subroutine xml_tree_read_string_attribute
    !  #]
  !------------------------------------------
  ! subroutines for namespace and schema handling
  !------------------------------------------
  subroutine xml_tree_set_namespace(xml_tree, xml_namespace_uri, error_flag)!,&
!                                    xml_scope_name)
    !  #[ ! define the xmlns attribute in the root element (user func)
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_namespace_uri
    integer,             intent(out) :: error_flag
!    character(len=*),    intent(in), optional :: xml_scope_name

    ! URI = uniform resource indicator

    ! init
    error_flag = no_error
    
!    if (present(xml_scope_name))then
!       print *,'ERROR: xml_scope_name is not yet fully implemented in'
!       print *,'subroutine xml_tree_set_namespace'
!       print *,'ee_cfi_wrapper_module/xml_module.F90'
!       error_flag = error_not_yet_implemented
!       return
!    end if

    if (len_trim(xml_namespace_uri) .eq. 0) then
       print *,"ERROR in xml_tree_set_namespace: "
       print *,"xml_namespace_uri seems empty!"
       print *,"this is not allowed."
       error_flag = error_xml
       return
    end if

    xml_tree%xml_namespace_uri = xml_namespace_uri

  end subroutine xml_tree_set_namespace
    !  #]
  subroutine xml_tree_fill_namespace(xml_tree, error_flag)
    !  #[ ! add the xmlns attribute to the root element (internal func)
    type(xml_node_type), pointer     :: xml_tree
    integer,             intent(out) :: error_flag

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init
    error_flag = no_error

    call xml_tree_get_root_tagname(xml_tree, xml_root_name, error_flag)
    if (error_flag .ne. no_error) return

    attr_name = "xmlns"
    call xml_tree_add_and_set_attribute(xml_tree,xml_root_name,&
         attr_name,xml_tree%xml_namespace_uri,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine xml_tree_fill_namespace
    !  #]
  subroutine xml_tree_get_namespace(xml_tree,xml_namespace_uri,error_flag)!,&
!                                    xml_scope_name)
    !  #[ ! return the xmlns attribute from the root element
    type(xml_node_type), pointer     :: xml_tree          ! input
    character(len=*),    intent(out) :: xml_namespace_uri ! result
    integer,             intent(out) :: error_flag        ! output
!    character(len=*),    intent(in), optional :: xml_scope_name ! input

    ! URI = uniform resource indicator
    ! this function returns the URI for the requested scope
    ! (for example "xsi") or if not given the global namespace

    ! local variables
!    character(len=max_str_len) :: xml_root_name
!    character(len=max_str_len) :: attr_name
!    character(len=max_str_len) :: c_string_value
!    integer                    :: c_error

! the code seems not to work for now, with ee_cfi 3.4 or 3.7.1
! so use this workaround:
    error_flag = no_error

!    if (present(xml_scope_name)) then
!       print *,"Usage of scope is not yet implemented in subroutine "//&
!               "xml_tree_get_namespace() ..."
!       error_flag = error_reading_file
!       return
!    end if

    if (len_trim(xml_tree%xml_namespace_uri) .gt. 0) then
       xml_namespace_uri = xml_tree%xml_namespace_uri
       return
    else
       ! no xmlns tag seems present, so return an error
       error_flag = error_reading_file
       return
    end if

!    ! init
!    error_flag = no_error
!    xml_namespace_uri(:) = ' '
!
!   ! rewind the xml pointer to the root tag
!    call xf_tree_rewind(xml_tree%x,c_error)
!    IF (c_error .lt. xml_no_c_error) THEN
!       print *,"ERROR in xml_tree_get_namespace: "
!       print *,"c_error = ",c_error
!       print *,"occurred when calling: xf_tree_rewind()"
!       call xml_print_error(c_error)
!       error_flag = error_xml
!       return
!    END IF
!
!    ! get the name of the root-tag
!    call xf_tree_get_curr_elem_name(xml_tree%x,c_string_value,c_error)
!    IF (c_error .lt. xml_no_c_error) THEN
!       print *,"ERROR in xml_tree_get_namespace: "
!       print *,"c_error = ",c_error
!       print *,"occurred when calling: xf_tree_get_curr_elem_name()"
!       call xml_print_error(c_error)
!       error_flag = error_xml
!       return
!    END IF
!
!    xml_root_name = "/"//trim(string_c_to_f90(c_string_value))
!
!    if (present(xml_scope_name))then
!       if (len_trim(xml_scope_name) .eq. 0) then
!          print *,"ERROR in xml_tree_get_namespace: "
!          print *,"xml_scope_name is present but seems empty!"
!          print *,"this is not allowed."
!          error_flag = error_xml
!          return
!       end if
!       attr_name = "xmlns:"//trim(xml_scope_name)
!    else
!       attr_name = "xmlns"
!    end if
!
!print *,"testjos: xml_root_name     = ",trim(xml_root_name)
!print* ,"testjos: attr_name         = ",trim(attr_name)
!    call xml_tree_read_string_attribute(xml_tree,xml_root_name,attr_name,&
!                                        xml_namespace_uri,error_flag)
!    IF (error_flag .ne. no_error) return
!print *,"testjos: xml_namespace_uri = ",trim(xml_namespace_uri)

  end subroutine xml_tree_get_namespace
    !  #]

! NOTE that the following routines:
!      xml_tree_set_schemalocation
!      xml_tree_set_no_ns_schemaloc
! have not yet been implemented. They are available for testing in the
! simple_xml module. When needed I will implement them here as well.

  subroutine xml_tree_set_schema_version(xml_tree, schemaversion, error_flag)!,&
!                                         xml_scope_name)
    !  #[ ! set the schemaversion attribute in the root element (user func)
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: schemaversion
    integer,             intent(out) :: error_flag
!    character(len=*),    intent(in), optional :: xml_scope_name

    ! the scope may be missing, in which case the global
    ! namespace xmlns="" will be set,
    ! if present it should be for example a string like "xsi"
    ! and the namespace xmlns:xsi="" will be set

    ! local variables
!    character(len=max_str_len) :: attr_name

    ! init
    error_flag = no_error
    
!    if (present(xml_scope_name))then
!       print *,'ERROR: xml_scope_name is not yet fully implemented in'
!       print *,'subroutine xml_tree_set_schema_version in'
!       print *,'ee_cfi_wrapper_module/xml_module.F90'
!       error_flag = error_not_yet_implemented
!       return
!       if (len_trim(xml_scope_name) .eq. 0) then
!          print *,"ERROR in xml_tree_set_schema_version: "
!          print *,"xml_scope_name is present but seems empty!"
!          print *,"this is not allowed."
!          error_flag = error_xml
!          return
!       end if
!       attr_name = trim(xml_scope_name)//":schemaversion"
!    else
!       attr_name = "schemaversion"
!    end if

    if (len_trim(schemaversion) .eq. 0) then
       print *,"ERROR in xml_tree_set_schema_version: "
       print *,"schemaversion seems empty!"
       print *,"this is not allowed."
       error_flag = error_xml
       return
    end if

    xml_tree%schemaversion = schemaversion

  end subroutine xml_tree_set_schema_version
    !  #]
  subroutine xml_tree_fill_schema_version(xml_tree, error_flag)
    !  #[ ! set the schemaversion attr. in the root element (internal func)
    type(xml_node_type), pointer     :: xml_tree
    integer,             intent(out) :: error_flag

    ! the scope may be missing, in which case the global
    ! namespace xmlns="" will be set,
    ! if present it should be for example a string like "xsi"
    ! and the namespace xmlns:xsi="" will be set

    ! local variables
    character(len=max_str_len) :: xml_root_name
    character(len=max_str_len) :: attr_name

    ! init
    error_flag = no_error

    call xml_tree_get_root_tagname(xml_tree, xml_root_name, error_flag)
    if (error_flag .ne. no_error) return

    !if (present(xml_scope_name))then
    !   attr_name = trim(xml_scope_name)//":schemaversion"
    !else
       attr_name = "schemaversion"
    !end if

    call xml_tree_add_and_set_attribute(xml_tree,xml_root_name,&
         attr_name,xml_tree%schemaversion,error_flag)
    IF (error_flag .ne. no_error) return

  end subroutine xml_tree_fill_schema_version
    !  #]
  subroutine xml_tree_get_schema_version(xml_tree, schemaversion, error_flag)!,&
!                                         xml_scope_name)
    !  #[ ! return the xmlns attribute from the root element
    type(xml_node_type), pointer     :: xml_tree          ! input
    character(len=*),    intent(out) :: schemaversion     ! result
    integer,             intent(out) :: error_flag        ! output
!    character(len=*),    intent(in), optional :: xml_scope_name ! input

    error_flag = no_error

!    if (present(xml_scope_name)) then
!       print *,"Usage of scope is not yet implemented in subroutine "//&
!               "xml_tree_get_schema_version() ..."
!       error_flag = error_reading_file
!       return
!    end if

    if (len_trim(xml_tree%schemaversion) .gt. 0) then
       schemaversion = xml_tree%schemaversion
       return
    else
       ! no schemaversion tag seems present, so return an error
       error_flag = error_reading_file
       return
    end if

  end subroutine xml_tree_get_schema_version
    !  #]

  subroutine xml_tree_get_root_tagname(xml_tree, xml_root_name, error_flag)
    !  #[ ! get the root element tagname (internal func)
    type(xml_node_type),        pointer     :: xml_tree ! input
    character(len=max_str_len), intent(out) :: xml_root_name
    integer,                    intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    character(len=max_str_len) :: c_string_value
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    ! init
    error_flag = no_error
    longsize = get_size_of_long()
    
    ! rewind the xml pointer to the root tag
    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_rewind_c4(x_node_c4,c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_rewind_c8(x_node_c8,c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"ERROR in xml_tree_set_namespace: "
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_rewind()"
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

    ! get the name of the root-tag 
    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_get_curr_elem_name_c4(x_node_c4,c_string_value,c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_get_curr_elem_name_c8(x_node_c8,c_string_value,c_error_c8)
       c_error = int(c_error_c8)
    end if

    IF (c_error .lt. xml_no_c_error) THEN
       print *,"ERROR in xml_tree_set_namespace: "
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_get_curr_elem_name()"
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

    xml_root_name = "/"//trim(string_c_to_f90(c_string_value))

  end subroutine xml_tree_get_root_tagname
    !  #]


  ! regrettably, this call does NOTHING AT ALL
  ! so we still have to revert to our own workarounds here...
  !
  subroutine xml_file_fill_schema_version(xml_tree, xml_filename, error_flag)
    !  #[ ! set the schemaversion attr. in the root element (internal func)
    type(xml_node_type), pointer     :: xml_tree
    character(len=*),    intent(in)  :: xml_filename
    integer,             intent(out) :: error_flag

    ! the scope may be missing, in which case the global
    ! namespace xmlns="" will be set,
    ! if present it should be for example a string like "xsi"
    ! and the namespace xmlns:xsi="" will be set

    ! local variables
    integer(i2_) :: longsize
    integer(i4_) :: action_c4
    integer(i8_) :: action_c8
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8

    ! init
    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    
    if (longsize .eq. nbytes_i4_) then
       ! add a schema reference to the root tag
       action_c4 = get_xf_change_schema_and_ver_c4()
       call xf_set_schema_c4(string_f90_to_c(xml_filename), &
                             string_f90_to_c(xml_tree%schemaversion), &
                             action_c4, c_error_c4)
       c_error = int(c_error_c4)
    else
       action_c8 = get_xf_change_schema_and_ver_c8()
       call xf_set_schema_c8(string_f90_to_c(xml_filename),&
                             string_f90_to_c(xml_tree%schemaversion),&
                             action_c8, c_error_c8)
       c_error = int(c_error_c8)
    end if
    
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_set_schema()"
       print *,"with filename:      ",trim(xml_filename)
       print *,"and xml_schema_ref: ",trim(xml_tree%xml_schema_ref)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

  end subroutine xml_file_fill_schema_version
    !  #]
  !------------------------------------------
  subroutine xml_tree_set_string_node_value(xml_tree,path,text,error_flag)
    !  #[ add a text value to a node
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: path
    character(len=*), intent(in)  :: text
    integer,          intent(out) :: error_flag
    
    ! local variables
    integer(i2_) :: longsize
    character(len=10) :: strformat
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    strformat = "%s"
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_set_str_node_value_c4(x_node_c4,string_f90_to_c(path),&
            string_f90_to_c(text),string_f90_to_c(strformat),c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_set_str_node_value_c8(x_node_c8,string_f90_to_c(path),&
            string_f90_to_c(text),string_f90_to_c(strformat),c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_set_str_node_value()"
       print *,"with path: ",trim(path)
       print *,"and text:  ",trim(text)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

  end subroutine xml_tree_set_string_node_value
    !  #]
  !------------------------------------------
  subroutine xml_node_get_string(xml_tree, path, text, error_flag)
    !  #[

    TYPE(xml_node_type), pointer :: xml_tree
    !integer,           intent(in)  :: xml_tree   ! input
    character(len=*),  intent(in)  :: path       ! input
    character(len=*),  intent(out) :: text       ! result
    integer,           intent(out) :: error_flag ! result

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    character(len=max_str_len) :: c_string_value, remaining_path
    integer :: exp_c_error
    
    error_flag = no_error
    longsize = get_size_of_long()
    
    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    text(:) = ' '

    call walk_path_if_needed(xml_tree, path, remaining_path, error_flag)
    if (error_flag .ne. no_error) return
    
    ! name used to be:
    !  xf_tree_path_read_string_node_value_()
    ! but this exceeds the 31 char limit for fortran
    ! so I had to shorten it a bit
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tp_read_string_node_value_c4(x_node_c4, &
            string_f90_to_c(remaining_path), c_string_value, c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tp_read_string_node_value_c8(x_node_c8, &
            string_f90_to_c(remaining_path), c_string_value, c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       if (longsize .eq. nbytes_i4_) then
          exp_c_error = int(get_xf_cfi_empty_element_c4())
       else
          exp_c_error = int(get_xf_cfi_empty_element_c8())
       end if
       IF (c_error .eq. exp_c_error) THEN
          ! exception: in case of an empty node, just issue a warning, no error
          IF (debug) THEN
             print *,"WARNING: this node seems to be empty !!!!!!!"
             print *,"Are you sure this is alright ???"
             print *,"path = ",trim(path)
          END IF
          text(:) = ' '
          return
       ELSE
          print *,"c_error = ",c_error
          print *,"occurred when calling: xf_tp_read_string_node_value()"
          print *,"with path: ",trim(path)
          print *,"and with remaining_path: ",trim(remaining_path)
          call xml_print_error(c_error)
          error_flag = error_xml
          return
       END IF
    END IF

    text = string_c_to_f90(c_string_value)

  end subroutine xml_node_get_string

    !  #]

  subroutine walk_path_if_needed(xml_tree, path_in, path_out, error_flag)
    !  #[
    TYPE(xml_node_type), pointer :: xml_tree
    character(len=*),           intent(in)  :: path_in
    character(len=max_str_len), intent(out) :: path_out
    integer,                    intent(out) :: error_flag
    
    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    integer :: max_path_len
    character(len=max_str_len) :: remaining_path, part1, part2
    logical :: end_of_path_reached

    error_flag = no_error
    longsize = get_size_of_long()
    path_out(:) = ' '
    part1(:) = ' '
    part2(:) = ' '
    remaining_path(:) = ' '
    remaining_path = path_in

    if (longsize .eq. nbytes_i4_) then
       max_path_len = int(get_xf_max_path_length_c4())
    else
       max_path_len = int(get_xf_max_path_length_c8())
    end if
    
    if (len_trim(path_in) .gt. max_path_len) then
       ! split the path in segments, and walk the segments.
       ! This may be slower than the path function, but it works
       ! for very long paths.
       end_of_path_reached = .false.
       do while (.not. end_of_path_reached)

          if (remaining_path(1:1) .eq. '/') then
             ! special threatment for root
             call Split_on_first_delimiter(remaining_path(2:), '/', &
                                           part1, part2)
             part1 = '/'//trim(part1)
          else
             call Split_on_first_delimiter(remaining_path, '/', part1, part2)
          end if

          ! for debugging only
          !print *,'part1 = ['//trim(part1)//']'
          !print *,'part2 = ['//trim(part2)//']'

          ! DUMMYTEST: hardcoded path
          !part1 = '/Earth_Explorer_File'

          if (len_trim(part1) .gt. max_path_len) then
             call logmsg(log_error, 'ERROR in walk_path_if_needed: '//&
                  'current path section is too large and can not be '//&
                  'processed by the ee_cfi_software xml file handling. '//&
                  'You could try to use the simple_xml module, but most '//&
                  'probably this indicates some programming mistake...')
             error_flag = error_reading_file
             return
          end if
          
          if (longsize .eq. nbytes_i4_) then
             x_node_c4 = int(xml_tree%x,i4_)
             call xf_tree_go_to_path_node_c4(x_node_c4, &
                          string_f90_to_c(part1), c_error_c4)
             c_error = int(c_error_c4)
          else
             x_node_c8 = int(xml_tree%x,i8_)
             call xf_tree_go_to_path_node_c8(x_node_c8, &
                          string_f90_to_c(part1), c_error_c8)
             c_error = int(c_error_c8)
          end if
          IF (c_error .lt. xml_no_c_error) THEN
             print *,"c_error = ",c_error
             print *,"occurred when calling: xf_tree_go_to_path_node()"
             print *,"with path: ",trim(path_in)
             call xml_print_error(c_error)
             error_flag = error_xml
             return
          END IF

          if (len_trim(part2) .ne. 0) then
             remaining_path = part2
          else
             end_of_path_reached = .true.
          end if
       end do
       
       ! set the remaining_path to '.' to allow use of the generic call
       ! to xf_tp_read_string_node_value below
       remaining_path = '.'

    end if

    path_out = remaining_path

  end subroutine walk_path_if_needed
    !  #]
  subroutine xml_check_node_exists(xml_tree, path, exists, error_flag)
    !  #[
    TYPE(xml_node_type), pointer :: xml_tree    ! input
    character(len=*), intent(in)  :: path       ! input
    logical,          intent(out) :: exists     ! output
    integer,          intent(out) :: error_flag ! result

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    integer :: exp_c_error1, exp_c_error2

    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_go_to_path_node_c4(x_node_c4, string_f90_to_c(path), &
                                       c_error_c4)
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_go_to_path_node_c8(x_node_c8, string_f90_to_c(path), &
                                       c_error_c8)
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       if (longsize .eq. nbytes_i4_) then
          exp_c_error1 = int(get_xf_cfi_bad_input_arg_c4())
          exp_c_error2 = int(get_xf_cfi_no_element_found_c4())
       else
          exp_c_error1 = int(get_xf_cfi_bad_input_arg_c8())
          exp_c_error2 = int(get_xf_cfi_no_element_found_c8())
       end if
       IF ( (c_error .eq. exp_c_error1) .or. &
            (c_error .eq. exp_c_error2)      ) THEN
          ! cfi_no_element_found is the expected error in case a tag is missing
          exists = .false.
          return
       ELSE
          ! for all other c_errors print the message
          exists = .false.
          print *,"c_error = ",c_error
          print *,"occurred when calling: xf_tree_go_to_path_node()"
          print *,"with path: ",trim(path)
          call xml_print_error(c_error)
          error_flag = error_xml
          return
       END IF
    END IF

    exists = .true.
    return
    
  end subroutine xml_check_node_exists
    !  #]
  !------------------------------------------
  ! write to screen or file, read from file
  !------------------------------------------
  subroutine xml_tree_print(xml_tree, error_flag)
    !  #[
    TYPE(xml_node_type), pointer :: xml_tree
    !integer, intent(in)  :: xml_tree
    integer, intent(out) :: error_flag

     ! local variables/parameters
    integer                    :: fileunit, ios, pid_nr
    character(len=max_str_len) :: text
    character(len=256)         :: tmp_filename 
    character(len=10)          :: pid_str

    !------------------------------------------
    ! WARNING: the xml_tree_write routine prints text using c-code.
    !          This will be bufferred separate from the fortran
    !          write/print output, and may be flushed to the
    !          screen or file in a different moment !!!!!
    !          The result may be seriously mixed up, and
    !          unpredictable which is a problem for the Test system that was
    !          implemented for the ADM-Aeolus L2B processor.
    ! Therefore I don't use STDOUT "-" anymore, but first write to a 
    ! temporary file, and then copy this file to the screen ....
    ! 
    ! This also has the advantage that the awkward ee_cfi way of specifying
    ! the schema attributes also shows up in the print results ....
    !------------------------------------------
    ! WARNING2: since the xmlns and schemaversion attributes of the root tag
    ! of an xml file are treated specially and stored outside the
    ! recursive xml_tree datastructure, they do not show up in the
    ! output of the  xml_tree_write call below.
    ! Using these 2 calls:
    !   call xml_tree_fill_namespace(xml_tree, error_flag)
    !   call xml_tree_fill_schema_version(xml_tree, error_flag)
    ! to add them is not a good idea, since the xml_tree_write call below
    ! also adds them, and you end up with double attributes!
    ! If for whatever reason we need to add them here as well, we also
    ! would need to remove them again after the printing is done...
    !------------------------------------------

    error_flag = no_error
    
    IF (.not. associated(xml_tree) ) THEN
       print *,"ERROR in xml_tree_print: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    ! the filename "-" means standard output !
    !call xml_tree_write(xml_tree, "-", error_flag)

    ! get the process ID number to construct a unique filename
    ! for the temporary file (this prevent clashes if multiple instances
    ! of the software are running in parallel)
    pid_nr = get_process_id()
    write(pid_str,"(i10.10)",iostat=ios) pid_nr
    IF (ios .ne. 0) THEN
       print *,"ERROR in xml_tree_print(): "
       print *,"could not convert pid nr ",pid_nr," to a proper string ..."
       error_flag = error_c_interface
       return
    END IF
   
    tmp_filename = "/tmp/tempfile_xml_tree_print.xml."//pid_str

    call xml_tree_write(xml_tree,tmp_filename, error_flag)

    fileunit = get_lun()
    IF (fileunit .lt. 0) THEN
       ! no fileunits available, so report an error 
       error_flag = error_opening_file
       return
    END IF

    open(UNIT=fileunit, FILE=tmp_filename, FORM='formatted', &
         status="old", err=999)

    ! loop until EOF reached, then jump out of the loop to label 888
    readloop: DO
       read(fileunit,"(a)",end=888,err=995) text
       write(*,"(a)") trim(text)
    END DO readloop

888 close(fileunit)
    call free_lun(fileunit)
    
    ! delete the temporary file
    call remove_file(tmp_filename,error_flag)
    IF (error_flag .ne. no_error) return

    return

    ! error handlers
995 close(fileunit)
    call free_lun(fileunit)
    print *,"ERROR could not read from temporary file: ",trim(tmp_filename)
    print *,"which should contain the c-library  printing results"
    print *,"coming from the ee_cfi library ....."
    error_flag = error_reading_file
    return

999 call free_lun(fileunit)
    print *,"ERROR could not open temporary file: ",trim(tmp_filename)
    print *,"needed to store the c-library  printing results"
    print *,"coming from the ee_cfi library ....."
    error_flag = error_opening_file
    return

  end subroutine xml_tree_print
    !  #]
  subroutine xml_tree_write(xml_tree, filename, error_flag)
    !  #[ write the completed tree to an output file
    TYPE(xml_node_type), pointer :: xml_tree
    !integer,          intent(in)  :: xml_tree
    character(len=*), intent(in)  :: filename
    integer,          intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    !integer :: action
    integer(i4_) :: action_c4
    integer(i8_) :: action_c8
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer(i4_) :: x_node_c4
    integer(i8_) :: x_node_c8
    
    error_flag = no_error
    longsize = get_size_of_long()

    IF (.not. associated(xml_tree) ) THEN
       print *,"problem: tree seems not associated ..."
       error_flag=error_programming
       return
    END IF

    ! define the actual root attributes here to make sure they
    ! are in a predefined order (the call pattern is reversed to what
    ! is implemented for simple_xml, and we don't want to introduce
    ! large numbers of if statements in all file writing routines)
    ! This is needed to get reproducible results for the testsuite,
    ! it does not matter at all for the validity of the produced xml

    if (.not. xmlns_tag_found_during_load) then
       call xml_tree_fill_namespace(xml_tree, error_flag)
       if (error_flag .ne. no_error) return
    end if
    
    if (.not. schemaversion_found_during_load) then
       call xml_tree_fill_schema_version(xml_tree, error_flag)
       if (error_flag .ne. no_error) return
    end if
    
    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       x_node_c4 = int(xml_tree%x,i4_)
       call xf_tree_write_c4(x_node_c4, string_f90_to_c(filename), c_error_c4);
       c_error = int(c_error_c4)
    else
       x_node_c8 = int(xml_tree%x,i8_)
       call xf_tree_write_c8(x_node_c8, string_f90_to_c(filename), c_error_c8);
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_write()"
       print *,"with filename: ",trim(filename)
       call xml_print_error(c_error)
       error_flag = error_xml
       return
    END IF

    if (len_trim(xml_tree%xml_schema_ref) .gt. 0) then

       c_error = xml_no_c_error ! init to be sure
       if (longsize .eq. nbytes_i4_) then
          ! add a schema reference to the root tag
          action_c4 = get_xf_change_schema_and_ver_c4()
          call xf_set_schema_c4(string_f90_to_c(filename),&
                                string_f90_to_c(xml_tree%xml_schema_ref),&
                                action_c4, c_error_c4)
          c_error = int(c_error_c4)
       else
          action_c8 = get_xf_change_schema_and_ver_c8()
          call xf_set_schema_c8(string_f90_to_c(filename),&
                                string_f90_to_c(xml_tree%xml_schema_ref),&
                                action_c8, c_error_c8)
          c_error = int(c_error_c8)
       end if
       IF (c_error .lt. xml_no_c_error) THEN
          print *,"c_error = ",c_error
          print *,"occurred when calling: xf_set_schema()"
          print *,"with filename:      ",trim(filename)
          print *,"and xml_schema_ref: ",trim(xml_tree%xml_schema_ref)
          call xml_print_error(c_error)
          error_flag = error_xml
          return
       END IF
    end if

  end subroutine xml_tree_write
    !  #]
  subroutine xml_load_file(filename, xml_tree, error_flag)
    !  #[
    character(len=*),    intent(in)  :: filename
    TYPE(xml_node_type), pointer     :: xml_tree
    !integer,             intent(out) :: xml_tree
    integer,             intent(out) :: error_flag

    ! local variables
    integer(i2_) :: longsize
    integer :: c_error
    integer(i4_) :: c_error_c4
    integer(i8_) :: c_error_c8
    integer :: status
    !integer(i4_) :: x_node_c4
    !integer(i8_) :: x_node_c8
    !character(len=max_str_len)  :: name
    
    ! needed for the xmlns workaround
    integer :: fileunit, pos
    integer :: pos_xmlns
    integer :: pos_schemaversion
    character(len=512) :: line
!    character(len=512) :: line_xmlns ! not used
!    character(len=512) :: line_schemaversion ! not used
    !character(len=max_str_len) :: xml_root_name
    
    logical :: attr_found_xmlns
    logical :: attr_found_schemaversion
    integer :: startquote_pos, endquote_pos

    error_flag = no_error
    pos = -1 ! needed to suppres an uninitialized warning in g95
    longsize = get_size_of_long()

    IF (.not. module_is_initialised) THEN
       call Init_XML(error_flag)
       IF (error_flag .ne. no_error) return
    END IF

    allocate(xml_tree, STAT=status)
    if (status .ne. 0) then
       print *,"allocation problem in function xml_load_file"
       nullify(xml_tree)
       error_flag = error_allocate
       return
    end if

    xml_tree%x                    = -1
    xml_tree%xml_schema_ref(:)    = ' '
    xml_tree%xml_namespace_uri(:) = ' '
    xml_tree%schemaversion(:)     = ' '
    
    ! workaround: 
    ! Currently it seems impossible to use the ee_cfi library to read
    ! the value of the xmlns attribute in the root tag of the xml
    ! document, so use a simple fortran workaround for the xmlns and
    ! schemaversion attributes.
    ! Side effect is that these attributes will not show up in the
    ! output of the default xml_tree_write call used by xml_tree_print.

    ! remark: opening a file from within fortran seems not always 
    !         possible after the c-code inside xf_tree_init_parser()
    !         has parsed the file. Therefore we have to inspect the
    !         file first for the xmlns and schemaversion attributes
    !         in the root tag.
    fileunit = get_lun()
    open(unit=fileunit,file=filename,status="old",&
         action="read",form="FORMATTED",ERR=999)

    attr_found_xmlns = .false.
    attr_found_schemaversion = .false.
    pos_xmlns = -1
    pos_schemaversion = -1
    search_attr_loop: do
       read(fileunit,"(a)",end=997,err=998) line
       !print *,'debug: line='//trim(line)
       
       ! search the string " xmlns=" and " schemaversion="
       ! the string after that attribute is the one we want
       pos=1
       charloop: do
          if (pos+len("xmlns=")-1 .lt. len_trim(line)) then
             if ( line(pos:pos+len("xmlns=")-1) .eq. "xmlns=") then
                attr_found_xmlns = .true.
!                line_xmlns = line
                pos_xmlns = pos
             end if
          end if

          if (pos+len("schemaversion=")-1 .lt. len_trim(line)) then
             if ( line(pos:pos+len("schemaversion=")-1) .eq. &
                  "schemaversion=") then
                attr_found_schemaversion = .true.
!                line_schemaversion = line
                pos_schemaversion = pos
             end if
          end if
          
          if (attr_found_xmlns .and. attr_found_schemaversion) &
               exit search_attr_loop

          ! continue searching
          if (pos .lt. len_trim(line)) then
                pos=pos+1
             else
                exit charloop
             end if
       end do charloop

    end do search_attr_loop

    ! note: it is a valid condition for now to have xml files without
    ! xmlns or schemaversion attribute. This happens for example
    ! for our JobOrder files.

    ! EOF jump point
997 continue

    !print *,"debug: attr_found_xmlns = ",attr_found_xmlns
    !print *,"debug: attr_found_schemaversion = ", attr_found_schemaversion
    !print *,"debug: line_xmlns = "//trim(line_xmlns)
    !print *,"debug: line_schemaversion = "//trim(line_schemaversion)

    if (attr_found_xmlns) then
       !print *,"attribute: xmlns found"

       xmlns_tag_found_during_load = .true.
       
       startquote_pos = pos_xmlns+len("xmlns=")
       !print *,"test: "//trim(line(startquote_pos:))
       endquote_pos = -1
       pos=startquote_pos+1
       findendquote_loop: do
          if (line(pos:pos) .eq. '"') then
             endquote_pos = pos
             exit findendquote_loop
          else
             if (pos .lt. len_trim(line)) then
                pos=pos+1
             else
                exit findendquote_loop
             end if
          end if
       end do findendquote_loop

       if (endquote_pos .ne. -1) then
          xml_tree%xml_namespace_uri = line(startquote_pos+1:endquote_pos-1)
       else
          print *,"ERROR: end quote of xmlns attribute not found!!!"
          error_flag = error_reading_file
          return
       end if
    else
    !   print *,"attribute: "//search_string_xmlns//" NOT found !!!"
       xml_tree%xml_namespace_uri(:) = ' '
    end if

    if (attr_found_schemaversion) then
       !print *,"attribute: schemaversion found"

       schemaversion_found_during_load = .true.

       startquote_pos = pos_schemaversion+len("schemaversion=")
       !print *,"test: "//trim(line(startquote_pos:))
       endquote_pos = -1
       pos=startquote_pos+1
       findendquote_loop2: do
          if (line(pos:pos) .eq. '"') then
             endquote_pos = pos
             exit findendquote_loop2
          else
             if (pos .lt. len_trim(line)) then
                pos=pos+1
             else
                exit findendquote_loop2
             end if
          end if
       end do findendquote_loop2

       if (endquote_pos .ne. -1) then
          xml_tree%schemaversion = line(startquote_pos+1:endquote_pos-1)
       else
          print *,"ERROR: end quote of schemaversion attribute not found!!!"
          error_flag = error_reading_file
          return
       end if
    else
    !   print *,"attribute: schemaversion NOT found !!!"
       xml_tree%schemaversion(:) = ' '

       !print *,"DEBUG: filename="//trim(filename)
       !print *,"DEBUG: xml_tree%xml_namespace_uri = ["//&
       !     trim(xml_tree%xml_namespace_uri)//"]"
       !print *,"DEBUG: xml_tree%schemaversion = ["//&
       !     trim(xml_tree%schemaversion)//"]"
       
    end if

    close(unit=fileunit)
    call free_lun(fileunit)

    !print *,"DEBUG: xml_tree%xml_namespace_uri = ["//&
    !     trim(xml_tree%xml_namespace_uri)//"]"
    !print *,"DEBUG: xml_tree%schemaversion = ["//&
    !     trim(xml_tree%schemaversion)//"]"
    !stop 1

    c_error = xml_no_c_error ! init to be sure
    if (longsize .eq. nbytes_i4_) then
       xml_tree%x = int(xf_tree_init_parser_c4(string_f90_to_c(filename), &
                                               c_error_c4))
       c_error = int(c_error_c4)
    else
       xml_tree%x = int(xf_tree_init_parser_c8(string_f90_to_c(filename), &
                                               c_error_c8))
       c_error = int(c_error_c8)
    end if
    IF (c_error .lt. xml_no_c_error) THEN
       print *,"c_error = ",c_error
       print *,"occurred when calling: xf_tree_init_parser()"
       print *,"with filename: ",trim(filename)
       call xml_print_error(c_error)
       error_flag = error_reading_file
       return
    END IF

    ! this does not help
    ! rewind the xml pointer to the root tag
    !c_error = xml_no_c_error ! init to be sure
    !if (longsize .eq. nbytes_i4_) then
    !   x_node_c4 = int(xml_tree%x,i4_)
    !   call xf_tree_rewind_c4(x_node_c4,c_error_c4)
    !   c_error = int(c_error_c4)
    !else
    !   x_node_c8 = int(xml_tree%x,i8_)
    !   call xf_tree_rewind_c8(x_node_c8,c_error_c8)
    !   c_error = int(c_error_c8)
    !end if
    !IF (c_error .lt. xml_no_c_error) THEN
    !   print *,"ERROR in xml_load_file(): "
    !   print *,"c_error = ",c_error
    !   print *,"occurred when calling: xf_tree_rewind()"
    !   call xml_print_error(c_error)
    !   error_flag = error_xml
    !   return
    !END IF
    
    ! xml_tree%schemaversion(:)
    ! xml_tree%xml_namespace_uri (:)
    
    ! workaround:
    ! manually remove schemaversion and xmlns attributes in the root tag

    !call xml_tree_get_root_tagname(xml_tree, xml_root_name, error_flag)
    !if (error_flag .ne. no_error) return

    ! this one crashes
    !if (len_trim(xml_tree%xml_namespace_uri) .gt. 0) then
    !   c_error = xml_no_c_error ! init to be sure
    !   name = '@xmlns'
    !   if (longsize .eq. nbytes_i4_) then
    !      x_node_c4 = int(xml_tree%x,i4_)
    !      call xf_tree_remove_node_c4(x_node_c4, string_f90_to_c(name), &
    !                                  c_error_c4)
    !      c_error = int(c_error_c8)
    !   else
    !      x_node_c8 = int(xml_tree%x,i8_)
    !      call xf_tree_remove_node_c8(x_node_c8, string_f90_to_c(name), &
    !                                  c_error_c8)
    !      c_error = int(c_error_c8)
    !   end if
    !   IF (c_error .lt. xml_no_c_error) THEN
    !      print *,"c_error = ",c_error
    !      print *,"occurred when calling: "//&
    !           "xf_tree_remove_node in xml_load_file()"
    !      print *,"with filename: ",trim(filename)
    !      print *,"Could not remove node: "//trim(name)
    !      call xml_print_error(c_error)
    !      error_flag = error_reading_file
    !      return
    !   END IF
    !end if
    !
    ! this one seems to run
    !if (len_trim(xml_tree%schemaversion) .gt. 0) then
    !   c_error = xml_no_c_error ! init to be sure
    !   name = "@schemaversion"
    !   if (longsize .eq. nbytes_i4_) then
    !      x_node_c4 = int(xml_tree%x,i4_)
    !      call xf_tree_remove_node_c4(x_node_c4, string_f90_to_c(name), &
    !                                  c_error_c4)
    !      c_error = int(c_error_c8)
    !   else
    !      x_node_c8 = int(xml_tree%x,i8_)
    !      call xf_tree_remove_node_c8(x_node_c8, string_f90_to_c(name), &
    !                                  c_error_c8)
    !      c_error = int(c_error_c8)
    !   end if
    !   IF (c_error .lt. xml_no_c_error) THEN
    !      print *,"c_error = ",c_error
    !      print *,"occurred when calling: "//&
    !           "xf_tree_remove_node in xml_load_file()"
    !      print *,"with filename: ",trim(filename)
    !      print *,"Could not remove node: "//trim(name)
    !      call xml_print_error(c_error)
    !      error_flag = error_reading_file
    !      return
    !   END IF
    !end if
    
    return

998  print *,"ERROR: unable to read from input file: ",trim(filename)
    error_flag = error_opening_file
    return

999  print *,"ERROR: unable to open input file: ",trim(filename)
    error_flag = error_opening_file
    return

  end subroutine xml_load_file
    !  #]
  !----------------------------------------
  ! routines to do some checking 
  ! (This is a copy from the version inside SimpleXML module !)
  function check_length_xml_item(text_in,path,maxlen_text,subr_name) &
       result(text_out)
    !  #[ 
    ! impose a maximum length on an xml node string content
    ! and truncate if needed
    character(len=*),           intent(in)  :: text_in
    character(len=*),           intent(in)  :: path
    integer,                    intent(in)  :: maxlen_text
    character(len=*),           intent(in)  :: subr_name
    character(len=maxlen_text)              :: text_out    ! result
    
    IF (len_trim(text_in) .gt. maxlen_text) THEN
       print *,"WARNING in ",trim(subr_name),":"
       print *,"available room for this element: ",maxlen_text
       print *,"but the xml node named: ",trim(path)
       print *,"seems to contain ",len_trim(text_in)," characters !!!"
       print *,"Truncating it...."
       text_out = text_in(1:maxlen_text)
    ELSE
       text_out = trim(text_in)
    END IF

  end function check_length_xml_item
    !  #]
  ! (This is a copy from the version inside SimpleXML module !)
  subroutine check_string_length(text,element_name,maxlen_text,subr_name) 
    !  #[ 
    character(len=*),           intent(in)  :: text
    character(len=*),           intent(in)  :: element_name
    integer,                    intent(in)  :: maxlen_text
    character(len=*),           intent(in)  :: subr_name
    
    IF (len_trim(text) .gt. maxlen_text) THEN
       print *,"WARNING in ",trim(subr_name),":"
       print *,"available room for this element: ",maxlen_text
       print *,"but the element named: ",trim(element_name)
       print *,"seems to contain ",len_trim(text)," characters !!!"
    END IF

  end subroutine check_string_length
    !  #]
  !------------------------------------------
  ! subroutines private to this module
  subroutine xml_print_error(c_error)
    !  #[
    ! the error is stored internelly in the cfi code
    ! so needs not to be passed as a parameter

    integer, intent(in) :: c_error

    ! local variables
    character(len=max_str_len) :: error_message

    ! NOTE: the list of errors is specified in:
    ! $(ee_cfi_software_3.7.1)/include/explorer_file_handling.h

    ! Currently (in version 3.7.1) this error list is as follows:
    !
    ! marker for first element
    ! XF_CFI_FIRST_ELEMENT   = -39 ! First element
    !
    ! errors
    ! XF_CFI_LOCK_ERROR      = -38 ! Could not lock other running threads
    ! XF_CFI_UNLOCK_ERROR    = -37 ! Could not unlock other blocked threads
    ! XF_CFI_VALUE_NOT_FOUND = -36 ! The requested value has not been found
    ! XF_CFI_FILENAME_TOO_LONG = -35 ! The filename is too long
    ! XF_CFI_WRONG_HEADER_ELEMENT = -34 ! Element not allowed to be
    !                                   ! included in a header  
    ! XF_CFI_WRONG_HEADER_FILE_EXTENSION = -33 ! File cant contain a header
    ! XF_CFI_WRONG_HEADER_FILE_FORMAT = -32 ! The header file contains 
    !                                       ! unwanted tags
    ! XF_CFI_EMPTY_ELEMENT   = -31 ! Element is empty
    ! XF_CFI_NO_ARRAY_PATH   = -30 ! The given path is not for an array
    ! XF_CFI_SAVING_DOC_ERROR = -29! Unable to save the XML document into disk
    ! XF_CFI_INVALID_FILE_FORMAT = -28 ! Unable to read an item. 
    !                                  ! Invalid file format
    ! XF_CFI_INVALID_FORMAT  = -27 ! Printing format provided is not valid
    ! XF_CFI_REMOVING_NODE_ERROR = -26 ! Unable to remove an element node
    ! XF_CFI_ADDING_SIBLING_ERROR = -25 ! Unable to add a sibling node
    ! XF_CFI_CREATING_NODE_ERROR = -24 ! Unable to create an element node
    ! XF_CFI_ROOT_ALREADY_EXISTS = -23 ! Root element already exists
    ! XF_CFI_CREATING_DOC_ERROR  = -22 ! Error when creating a new XML 
    !                                  ! document
    ! XF_CFI_WRONG_FILE_DESCRIPTOR = -21 ! File descriptor out of range
    ! XF_CFI_CURRENT_NODE_IS_NULL = -20 ! Current node is NULL. 
    !                                   ! Rewind is needed
    ! XF_CFI_MAX_FILES_REACHED = -19 ! The max. number of open files has been
    !                                ! reached. No more files are allowed
    ! XF_CFI_NODE_NAME_TOO_LONG = -18 ! Name of node exceeds the maximum 
    !                                 ! allowed
    ! XF_CFI_PATH_TOO_LONG   = -17 ! Path length exceeds the maximum allowed
    ! XF_CFI_NOT_A_TERMINAL_ELEMENT = -16 ! Current node has other xml
    !                                     ! elements as value
    ! XF_CFI_NO_ATTRIBUTES   = -15 ! Current node has no attributes
    ! XF_CFI_VALUE_OUT_OF_RANGE = -14 ! Element value (integer or real)
    !                                 ! is out of range
    ! XF_CFI_NOT_A_DOUBLE    = -13 ! Value to be converted is not a double
    ! XF_CFI_NOT_A_LONG      = -12 ! Value to be converted is not an integer
    ! XF_CFI_NO_ELEMENT_FOUND = -11 ! No element was found in the search
    ! XF_CFI_ROOT_NODE_IS_NULL = -10 ! Root node is NULL. Initialization is 
    !                                ! needed
    ! XF_CFI_NOT_AN_ELEMENT_NODE = -9 ! Current node is not an xml element
    !                                 ! node
    ! XF_CFI_NO_ELEMENT_REQUESTED = -8 ! There is no element name set to be 
    !                                  ! searched
    ! XF_CFI_DOC_NOT_PARSED_OR_CREATED = -7 ! No XML document has been parsed 
    !                                       ! or created
    ! XF_CFI_MEMORY_ERROR    = -6 ! Unable to ask for memory
    ! XF_CFI_GETTING_ROOT_ERROR = -5 ! Unable to get the root element
    !                                ! during initialisation
    ! XF_CFI_PARSING_FILE_ERROR = -4 ! Error during initialisation
    ! XF_CFI_BAD_INPUT_ARGUMENT = -3 ! Bad input argument
    ! XF_CFI_GENERIC_ERROR   = -2 ! Generic error
    ! XF_CFI_UNKNOWN_ERROR_CODE = -1 ! Error code for unknown error codes

    ! marks all ok
    ! XF_CFI_OK              = 0     ! OK

    ! warnings
    ! XF_CFI_ROOT_ALREADY_REACHED = 1 ! Warning used when the path goes
    !                                   up too much
    ! XF_CFI_TOO_MANY_ELEMENTS = 2 ! The number of elements in the file
    !                              ! exceeds the size of the storage variable
    ! XF_CFI_MAX_LENGTH_EXCEEDED = 3 ! Length of element name or value
    !                                ! exceeds the size of the storage variable
    ! XF_CFI_GENERIC_WARNING = 4 ! Generic warning
    ! XF_CFI_HEADER_ALREADY_EXISTS = 5 ! Header already exists
    !
    ! marker for last element
    ! XF_CFI_LAST_ELEMENT = 6 ! Last element

    ! get the error message for the reported error code
    ! call xf_error_msg(error_message) ! used by ee_cfi 3.4 of before
    call xf_basic_error_msg(c_error,error_message)  ! used from 3.5 upwards
    print *,"ERROR in module xml_module (in ee_cfi_wrapper): "
    print *,trim(string_c_to_f90(error_message))

    ! DON'T DO THIS FOR NOW!
    ! we wish to ignore some error conditions, like missing attributes,
    ! when certain workaround flags are set while reading old L1B files.
    ! Reading the remainder of the file should be possible after this
    ! error occurred, so don't deallocate here !

    ! some cleanup (deallocations?)
    ! call xf_tree_cleanup_all_parser

    return

  end subroutine xml_print_error
    !  #]
  function string_c_to_f90(c_string) result(f90_string)
    !  #[
    character(len=*) :: c_string
    character(len=len(c_string)) :: f90_string

    ! local variables
    integer :: i, c_strlen

    ! find the terminating \0 character
    c_strlen = len(c_string)
    strloop: DO i=1,len(c_string)
       IF (c_string(i:i) .eq. char(0)) THEN
          c_strlen = i-1
          exit strloop
       END IF
    END DO strloop

    ! copy the string contents
    f90_string(1:c_strlen) = c_string(1:c_strlen)
    
    ! fill the remainder of the f90 string with spaces
    DO i=c_strlen+1,len(f90_string)
       f90_string(i:i) = ' '
    END DO

    !print *,"c_strlen = ",c_strlen," txt:",trim(f90_string)

  end function string_c_to_f90
    !  #]
  function string_f90_to_c(f90_string) result(c_string)
    !  #[
    character(len=*) :: f90_string
    character(len=len(f90_string)+1) :: c_string

    ! local variables
    integer :: n

    ! get the length of the f90 string
    n = len_trim(f90_string)

    IF (n .gt. max_str_len) THEN
       print *,"WARNING in string_f90_to_c"
       print *,"in module xml_module (in ee_cfi wrapper):"
       print *,"this string maybe larger than the c-code can handle !!!"
    END IF

    ! copy the name to a valid c string
    c_string(1:n)     = f90_string(1:n)

    ! add the terminating \0 character
    c_string(n+1:n+1) = char(0)

  end function string_f90_to_c
    !  #]
  !------------------------------------------
end module XML_module
