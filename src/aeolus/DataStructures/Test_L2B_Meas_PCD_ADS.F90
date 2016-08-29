program TestL2B_Meas_PCD_ADS
  !  #[ documentation
  !
  !   a test program for the l2b_brc_pcd_ads module
  !
  !   Modifications:
  !   24-Nov-2011 J. de Kloe initial version 
  !                          (split from the older Test_L2B_PCD_ADS.F90)
  !   23-Feb-2012 J. de Kloe adapted to interface changes in l2bc_datastructure
  !   07-Mar-2012 J. de Kloe add test for L2B_AMD_Collocations and some
  !                          clean-ups
  !   08-Mar-2012 J. de Kloe rename from TestL2B_BRC_PCD_ADS
  !                          to TestL2B_Meas_PCD_ADS
  !                          and adapt to changed definition
  !   02-Nov-2012 J. de Kloe remove unused use imports
  !   27-Feb-2014 J. de Kloe adapt to changes in DirectBinary module
  !   03-Mar-2014 J. de Kloe move to buffering file IO for binary files
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2B_Meas_PCD_ADS
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       OpenDirectBinaryFile, CloseDirectBinaryFile, BigEndian, &
       DirectBinaryIO_fileunit_type
  USE EE_CFI_Datatypes, only: IntAus, IntAl
  ! support modules
  USE ErrorHandler, only: no_error ! error_opening_file, error_deleting_file
  USE Logging, only: catch_error
  USE c_support, only: get_filesize, remove_file
  !  #]
  !  #[ variables

  implicit none
  TYPE(L2B_AMD_Collocation_Type)    :: test_L2B_AMD_Collocation
  TYPE(L1B_Input_Screening_Type)    :: test_L1B_Input_Screening
  TYPE(Mie_Classification_QC_Type)  :: test_Mie_Classification_QC
  TYPE(Rayl_Classification_QC_Type) :: test_Rayl_Classification_QC
  TYPE(L2B_Meas_PCD_ADS_type)       :: test_L2B_Meas_PCD_ADS
  integer :: error_flag, s_actual, s
  TYPE(DirectBinaryIO_fileunit_type) :: fileunit
  character(len=*), parameter :: filename_test = "testfile_L2B_Meas_pcd.bin"
  !  #]
  print *,"testing l2b_meas_pcd_ads module"
  !  #[ initialise
  print *,"initialise ..."

  error_flag = no_error

  ! this automatically selects the proper byteswapping to be used if needed
  call Init_DirectBinaryIO_module(FileByteOrder=BigEndian,&
                                  error_flag=error_flag)
  call catch_error(error_flag,"Init_DirectBinaryIO_module")
  !  #]
  !  #[ Tests for L1B_Input_Screening_Type
  print *,"==="
  print *,"Testing type: L2B_AMD_Collocation_Type"
  ! init
  print *,"=== test init"
  call Init_L2B_AMD_Collocation(test_L2B_AMD_Collocation)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_AMD_Collocation(fileunit,test_L2B_AMD_Collocation, &
                                 error_flag)
  call catch_error(error_flag,"Write_L2B_AMD_Collocation")
  
  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_AMD_Collocation(test_L2B_AMD_Collocation)
  
  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_L2B_AMD_Collocation(fileunit, test_L2B_AMD_Collocation, error_flag)
  call catch_error(error_flag,"Read_L2B_AMD_Collocation")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")
  ! print test
!  print *,"=== test print"
!  call Print_L1B_Input_Screening(test_L1B_Input_Screening)
  print *,"=== test AsciiWrite"
  call AsciiWrite_L2B_AMD_Colloc(test_L2B_AMD_Collocation,&
         fileunit_stdout, prefix="test_L2B_AMD_Collocation",&
         error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_L2B_AMD_Colloc")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_AMD_Colloc()
  print *,"GetByteSize_L2B_AMD_Colloc() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: L2B_AMD_Collocation_Type"
  !  #]
  !  #[ Tests for L1B_Input_Screening_Type
  print *,"==="
  print *,"Testing type: L1B_Input_Screening_Type"
  ! init
  print *,"=== test init"
  call Init_L1B_Input_Screening(test_L1B_Input_Screening)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L1B_Inp_Screening(fileunit, test_L1B_Input_Screening, error_flag)
  call catch_error(error_flag,"Write_L1B_Inp_Screening")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L1B_Input_Screening(test_L1B_Input_Screening)
  
  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_L1B_Inp_Screening(fileunit, test_L1B_Input_Screening, error_flag)
  call catch_error(error_flag,"Read_L1B_Inp_Screening")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")
  ! print test
!  print *,"=== test print"
!  call Print_L1B_Input_Screening(test_L1B_Input_Screening)
  print *,"=== test AsciiWrite"
  call AsciiWrite_L1B_Input_Screening(test_L1B_Input_Screening,&
         fileunit_stdout,&
         prefix="test_L1B_Input_Screening",PrintAll=.false.,&
         error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_L1B_Input_Screening")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L1B_Mie_MeasBin_Scr()
  print *,"GetByteSize_L1B_Mie_MeasBin_Scr() = ",s
  s = GetByteSize_L1B_RaylMeasBin_Scr()
  print *,"GetByteSize_L1B_RaylMeasBin_Scr() = ",s
  s = GetByteSize_Mie_Meas_Screening()
  print *,"GetByteSize_Mie_Meas_Screening() = ",s
  s = GetByteSize_Rayl_Meas_Screening()
  print *,"GetByteSize_Rayl_Meas_Screening() = ",s
  s = GetByteSize_L1B_Obs_Screening()
  print *,"GetByteSize_L1B_Obs_Screening() = ",s
  !s = GetByteSize_L1B_MRC_Screening()
  !print *,"GetByteSize_L1B_MRC_Screening() = ",s
  !s = GetByteSize_L1B_RRC_Screening()
  !print *,"GetByteSize_L1B_RRC_Screening() = ",s
  !s = GetByteSize_L1B_ZWC_Screening()
  !print *,"GetByteSize_L1B_ZWC_Screening() = ",s
  !s = GetByteSize_L1B_RBC_Screening()
  !print *,"GetByteSize_L1B_RBC_Screening() = ",s
  s = GetByteSize_L1B_Input_Screening()
  print *,"GetByteSize_L1B_Input_Screening() = ",s
  s = GetByteSize_L1B_Input_Screening()
  print *,"GetByteSize_L1B_Input_Screening() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: L1B_Mie_Meas_Bin_Scr_Type"
  !  #]
  !  #[ Tests for Mie_Classification_QC_Type
  print *,"==="
  print *,"Testing type: Mie_Classification_QC_Type"
  ! init
  print *,"=== test init"
  call Init_Mie_Classification_QC(test_Mie_Classification_QC)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_Mie_Classification_QC(fileunit, &
       test_Mie_Classification_QC, error_flag)
  call catch_error(error_flag,"Write_Mie_Classification_QC")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_Mie_Classification_QC(test_Mie_Classification_QC)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_Mie_Classification_QC(fileunit, test_Mie_Classification_QC,&
                                  error_flag)
  call catch_error(error_flag,"Read_Mie_Classification")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
!  print *,"=== test print"
!  call Print_Mie_Classification_QC(test_Mie_Classification_QC)
  print *,"=== test AsciiWrite"
  call AsciiWrite_Mie_Classific_QC(test_Mie_Classification_QC, &
                                   fileunit_stdout,&
                                   prefix="test_Mie_Classification_QC",&
                                   PrintAll=.false.,&
                                   error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_Mie_Classific_QC")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_Mie_Meas_Bin_Cl()
  print *,"GetByteSize_L2B_Mie_Meas_Bin_Cl() = ",s
  s = GetByteSize_Mie_Classific_QC()
  print *,"GetByteSize_Mie_Classific_QC() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: Mie_Classification_QC_Type"
  !  #]
  !  #[ Tests for Rayl_Classification_QC_Type
  print *,"==="
  print *,"Testing type: Rayl_Classification_QC_Type"
  ! init
  print *,"=== test init"
  call Init_Rayl_Classification_QC(test_Rayl_Classification_QC)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_Rayl_Classification_QC(fileunit, &
       test_Rayl_Classification_QC, error_flag)
  call catch_error(error_flag,"Write_Rayl_Classification_QC")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_Rayl_Classification_QC(test_Rayl_Classification_QC)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_Rayl_Classification_QC(fileunit, test_Rayl_Classification_QC,&
                                   error_flag)
  call catch_error(error_flag,"Read_Rayl_Classification")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")
  ! print test
!  print *,"=== test print"
!  call Print_Rayl_Classification_QC(test_Rayl_Classification_QC)
  print *,"=== test AsciiWrite"
  call AsciiWrite_Rayl_Classific_QC(test_Rayl_Classification_QC, &
                                    fileunit_stdout,&
                                    prefix="test_Rayl_Classification_QC",&
                                    PrintAll=.false.,&
                                    error_flag=error_flag)
  call catch_error(error_flag,"AsciiWrite_Rayl_Classific_QC")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_Rayl_MeasBin_Cl()
  print *,"GetByteSize_L2B_Rayl_MeasBin_Cl() = ",s
  s = GetByteSize_Rayl_Classific_QC()
  print *,"GetByteSize_Rayl_Classific_QC() = ",s

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: Rayl_Classification_QC_Type"
  !  #]
  !  #[ Tests for L2B_Meas_PCD_ADS_type
  print *,"==="
  print *,"Testing type: L2B_Meas_PCD_ADS_type"
  ! init
  print *,"=== test init"
  call Init_L2B_Meas_PCD_ADS(test_L2B_Meas_PCD_ADS)

  ! writing test
  print *,"=== test write"
  call OpenDirectBinaryFile(filename_test,"write",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Write_L2B_Meas_PCD_ADS(fileunit,test_L2B_Meas_PCD_ADS, error_flag)
  call catch_error(error_flag,"Write_L2B_Meas_PCD_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! init again 
  print *,"=== test init"
  call Init_L2B_Meas_PCD_ADS(test_L2B_Meas_PCD_ADS)

  ! reading test
  print *,"=== test read"
  call OpenDirectBinaryFile(filename_test,"read",fileunit,error_flag)
  call catch_error(error_flag,"OpenDirectBinaryFile")

  call Read_L2B_Meas_PCD_ADS(fileunit,test_L2B_Meas_PCD_ADS,error_flag)
  call catch_error(error_flag,"Read_L2B_Meas_PCD_ADS")

  call CloseDirectBinaryFile(fileunit, error_flag)
  call catch_error(error_flag, "CloseDirectBinaryFile")

  ! print test
  print *,"=== test print"
  call Print_L2B_Meas_PCD_ADS(test_L2B_Meas_PCD_ADS, &
                              prefix="test_L2B_Meas_PCD_ADS",&
                              PrintAll=.false.,&
                              error_flag=error_flag)
  call catch_error(error_flag,"Print_L2B_Meas_PCD_ADS")

  ! size test
  print *,"=== test size"
  s = GetByteSize_L2B_Meas_PCD_ADS()
  print *,"GetByteSize_L2B_Meas_PCD_ADS() = ",s

  s_actual = get_filesize(filename_test)
  print *,"Actual filesize for test file: ",s_actual

  if (s .ne. s_actual) then
     print *,"ERROR in TestL2B_Meas_PCD_ADS():"
     print *,"   GetByteSize_L2B_Meas_PCD_ADS() result is not consistent"
     print *,"   with the actual file written by Write_L2B_Meas_PCD_ADS() !!!"
     print *,"   GetByteSize_L2B_Meas_PCD_ADS() reports: ",s
     print *,"   Write_L2B_Meas_PCD_ADS()       reports: ",s_actual
     print *,"   This is a programming error, please fix it before"
     print *,"   releasing the current software branch ..."
     stop 1
  end if

  call remove_file(filename_test, error_flag)
  call catch_error(error_flag,"remove_file")

  print *,"Done testing type: Rayleigh_Processing_QC_Type"
  !  #]
  print *,"test ended succesfull"

end program TestL2B_Meas_PCD_ADS
