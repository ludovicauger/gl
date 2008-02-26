module ReadJobOrderData
  !  #[ Description:
  !
  !     a module to read the JobOrder file defining what Job the aeolus L2B 
  !     processor should perform
  !             
  ! created:     24-Apr-2006 by J. de Kloe, KNMI
  ! 
  ! Modifications:
  !     27-Apr-2006 J. de Kloe finished Global_Configuration section
  !     12-May-2006 D. Tan     Null use of ParKind1 module
  !     07-Aug-2006 J. de Kloe increased maxlen_log_level to 8
  !                            added a check in Check_Output and added a
  !                            forgotten item in Get_Output_from_xml_tree
  !     15-Aug-2006 J. de Kloe moved datastruct definition and associated
  !                            routines to the file
  !                            DataStructures/joborder_datastructure.F90
  !     07-Sep-2006 J. de Kloe activated workaround needed for the 
  !                            ThinLayer emulator
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE JobOrder_DataStructure, only: JobOrderData_type,Get_JobOrderData_from_xml
  USE XML_module, only: xml_node_type, Init_XML, xml_load_file, delete_xml_tree
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE ErrorHandler, only: no_error
  USE LunManager, only: get_lun, free_lun
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents public, unless explicitely statet otherwise
  public

  !  #]
  !  #[ Module interface
  ! all is public for now
  !  #]
contains
  !-------------------------------------------------
  subroutine ReadJobOrderFile(JobOrderData,filename_JobOrder,&
                              Task_Number, error_flag, workaround)
    !  #[

    TYPE(JobOrderData_type), intent(out) :: JobOrderData
    character(len=*),        intent(in)  :: filename_JobOrder
    integer,                 intent(out) :: Task_Number
    integer,                 intent(out) :: error_flag
    logical, optional,       intent(in)  :: workaround

    ! local variables
    TYPE(xml_node_type), pointer :: xml_tree

    ! init
    error_flag = no_error
    
    ! init the xml handling module
    call Init_XML(error_flag)
    IF (error_flag .ne. no_error) return
    
    call logmsg(log_progress,"ReadJobOrderFile: loading JobOrder xml file: "//&
                trim(filename_JobOrder))
    call xml_load_file(filename_JobOrder, xml_tree, error_flag)
    IF (error_flag .ne. no_error) return
    
    ! copy and check xml items

    call Get_JobOrderData_from_xml(xml_tree, JobOrderData, Task_Number, &
                                   error_flag, workaround)
    IF (error_flag .ne. no_error) return

    ! cleaning up
    call delete_xml_tree(xml_tree, error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"ReadJobOrderFile: "//&
                             "finished loading JobOrder xml file")

    return

  end subroutine ReadJobOrderFile
    !  #]
  !-------------------------------------------------
end module ReadJobOrderData
