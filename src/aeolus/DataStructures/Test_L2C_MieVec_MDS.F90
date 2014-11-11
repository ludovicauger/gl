program TestL2C_MieVec_MDS
  !  #[ Documentation
  !
  !     Test program for the L2C_Mie_MDS module
  !
  !     Written by David Tan, ECMWF
  !     Based on Test_L2B_Mie_MDS.F90 by  J. de Kloe, KNMI 
  !                              and P. Poli,    Meteo-France
  ! Modifications:
  ! 04-Jul-2006 David Tan  Original version
  ! 05-Mar-2007 J. de Kloe added tests for the new GetBytesize functions
  ! 16-Jan-2008 J. de Kloe phase out integer kind i_
  ! 28-Mar-2011 J. de Kloe wire print to asciiwrite subroutines
  ! 27-May-2011 J. de Kloe remove unused N_Meas field
  ! 01-Sep-2011 J. de Kloe more consistent use of N_range_gates constant
  ! 13-Sep-2011 J. de Kloe change counters for meas. and obs. to IntAus
  ! 16-Feb-2012 J. de kloe simplify Get_ByteSize* functions
  ! 01-Mar-2012 J. de Kloe adapt to changes in l2bc_datastructure
  ! 10-May-2012 J. de Kloe adapt to CM
  ! 02-Nov-2012 J. de Kloe remove unused use imports
  !
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2C_MieVec_MDS, only: L2C_MieVec_MDS_type, Init_L2C_MieVec_MDS, &
       Print_L2C_MieVec_MDS, &
       Get_ByteSize_L2C_Height_Bin_VW, Get_ByteSize_L2C_MieVec_MDS
!  USE EE_CFI_Datatypes, only: IntAus, IntAuc, IntAl
  USE ErrorHandler, only: no_error  
  !  #]
  !  #[ variables
  implicit none
  TYPE(L2C_MieVec_MDS_type) :: test_L2C_MieVec_MDS
  integer :: error_flag
  integer :: c_bytesize
  !  #]
  !  #[ program code

  call Init_L2C_MieVec_MDS(test_L2C_MieVec_MDS)

  call print_L2C_MieVec_MDS(test_L2C_MieVec_MDS, prefix='test_L2C_MieVec_MDS',&
                            error_flag=error_flag)
  if (error_flag .ne. no_error) then
     print *,"error reported by Print_L2C_MieVec_MDS():"
     print *,"error_flag = ",error_flag
  endif

  print *,"reporting size:"

  c_bytesize = Get_ByteSize_L2C_Height_Bin_VW()
  print *,"c_bytesize for L2C_Height_Bin_VecWind_type    = ",c_bytesize

  c_bytesize = Get_ByteSize_L2C_MieVec_MDS()

  print *,"c_bytesize for L2C_MieVec_MDS_type            = ",c_bytesize

  print *,"done"

  !  #]
end program TestL2C_MieVec_MDS
