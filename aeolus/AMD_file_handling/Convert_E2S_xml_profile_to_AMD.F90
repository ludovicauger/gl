program Convert_E2S_xml_profile_to_AMD

  use xml_module, only: xml_node_type, max_str_len, xml_node_get_string, &
       Init_XML, xml_load_file, xml_tree_print, delete_xml_tree

  ! variables
  character(len=256)           :: filename!, filename_without_path, path
  TYPE(xml_node_type), pointer :: xml_tree
  integer                      :: error_flag

  filename = "/usr/people/matlab/01_atmosphereProfileParameters.xml"
  
  !call Split_path_and_filename(filename,path,filename_without_path)
  
  nullify(xml_tree)
  call xml_load_file(filename, xml_tree, error_flag)
  IF (error_flag .ne. no_error) return

  call delete_xml_tree(xml_tree, error_flag)
  IF (error_flag .ne. no_error) return

  call logmsg(log_info,"conversion finished")

!contains
  !---------------
  !---------------
end program Convert_E2S_xml_profile_to_AMD
