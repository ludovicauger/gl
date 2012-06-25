!+ Virtual data assimilation system module
!
! This module is a stub for a real data assimilation system, where
! the L1B data and AMD data are available
!
! History
! Paul Poli, METEO-FRANCE  19-Dec-2007 Original code
! Poli/Tan,                12-Aug-2008 Add RBC and L2BP_Settings
! Poli/Tan,                09-Sep-2008 Add JobOrderData
!
module virtual_das

  USE ParKind1,               only: ! For compatability with ECMWF-IFS build.
  USE l1b_datastructure,      only: L1B_HDR_DataType, L1B_BRC_DataType
  USE amd_datastructure,      only: AMD_HDR_DataType, AMD_BRC_DataType
  USE rbc_datastructure,      only: RBC_DataType
  USE L2B_Proc_Settings,      only: L2BP_Settings_type
  USE JobOrder_DataStructure, only: JobOrderData_Type

  implicit none

  ! a struct to hold the necessary L1B input data for the processor
  TYPE(L1B_HDR_DataType), pointer,                 save :: DAS_L1B_Headers
  TYPE(L1B_BRC_DataType), dimension(:),   pointer, save :: DAS_L1B_BRCs
  ! a struct to hold the necessary NWP input data for the processor
  TYPE(AMD_HDR_DataType), dimension(:),   pointer, save :: DAS_AMD_Headers
  TYPE(AMD_BRC_DataType), dimension(:,:), pointer, save :: DAS_AMD_BRCs
  TYPE(RBC_DataType),                              save :: DAS_RBC
  TYPE(L2BP_Settings_type),                        save :: DAS_L2BP_Settings
  TYPE(JobOrderData_Type),                         save :: DAS_JobOrderData

  ! a switch to indicate of the virtual_das is in use or not
  logical, save :: virtual_das_initialised = .false.

end module virtual_das
