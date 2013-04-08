program TestReadAMDdata
  !  #[ Documentation
  !     a test program for the ReadAMDdata module
  !
  !     written by: David Tan (ECMWF)
  !     created:    07-Mar-2006
  !
  !     Modifications:
  !     07-Mar-2006 D. Tan     Original version
  !     07-Apr-2006 D. Tan     Add conversion AMD_DataStructure_to_RawProfile
  !     12-May-2006 D. Tan     Null use of ParKind1 module
  !     07-Aug-2006 J. de Kloe added proper initialisation and deallocation
  !                            for the raw_profiles array
  !     17-Aug-2006 P. Poli    Removed obsolete variables
  !     19-May-2007 D. Tan     Migrate to Copy_AMD_to_RawProfile
  !     19-Oct-2007 P. Poli    split AMD_DataType in two parts:
  !                            AMD_HDR_DataType and AMD_BRC_DataType
  !     16-Jan-2008 J. de Kloe phase out integer kind i_
  !     17-Jan-2008 J. de Kloe removed a last few 64bit incompatibilities
  !     12-Mar-2008 J. de Kloe adapted to changed interface of DirectBinaryIO
  !     30-Sep-2011 M. Rennie  Whole AMD file is read.  Also avoid fail if
  !                            only off-nadir or only nadir is present
  !     06-Oct-2011 J. de Kloe small fix needed for 64-bit compilation
  !     02-Nov-2012 J. de Kloe remove unused use imports
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType, &
                               Init_AMD_HDR_DataStructure, &
                               Init_AMD_BRC_DataStructure, &
                               Delete_AMD_HDR_DataStructure, &
                               Delete_AMD_BRC_DataStructure, &
                               Print_AMD_HDR_DataStructure, &
                               Print_AMD_BRC_DataStructure
  USE ReadAMDdata, only: ReadAMDfile, InitReadAMDfileModule
  USE VerbosityControl, only: VerbosityReport
!                              VerbosityError, VerbosityWarn
  USE ErrorHandler, only: no_error, error_cmdline_options, &
                          error_allocate
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE Logging, only: program_abort
  USE AuxiliaryModule, only: profile_type, Init_Profile,&
       TestPrintAuxiliaryData, &
       InitAuxiliaryModule,    Copy_AMD_to_RawProfile, Delete_Profile
  USE EE_CFI_Datatypes, only: IntAus, GetIntAus, IntAl, GetIntAl
  !  #]
  !  #[ variables
  implicit none
  integer                :: error_flag, nr_of_arguments
  character(len=256)     :: filename ! without extension
  TYPE(AMD_HDR_DataType) :: AMD_Headers
  TYPE(AMD_BRC_DataType), dimension(:), pointer   :: AMD ! result

  TYPE(profile_type) :: raw_profile

  ! local variables
  logical         :: from_off_nadir_flag
  integer         :: AllocStatus, iDSR, iAMD
  integer(IntAl)  :: num_AMD_DSR1, num_AMD_DSR2
  integer(IntAl)  :: num_AMD_DSR
  integer(IntAus) :: Num_model_layers

  !  #]
  !  #[ program code
  error_flag = no_error

  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")  

  call InitReadAMDfileModule(standalone_version=.true.,&
                             error_flag=error_flag,&
                             ChoosenVerbosity=VerbosityReport)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadAMDfileModule")

  call InitAuxiliaryModule(standalone_version=.true.,&
                           error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitAuxiliaryModule")

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .ne. 1) THEN
     print *,"Usage: TestReadAMDdata <filename[without extension]>"
     call program_abort(error_cmdline_options,"TestReadAMDdata")
  END IF

  call getarg_aeolus(1,filename)


  !new testing MPR

  !  #[ load a proper EE_CFI formatted AMD file
  
  ! loading the AMD headers
  
  
  ! read the header only from AUX_MET file in EE-format
  ! to extract the nr of available profiles
  call ReadAMDfile(AMD_Headers, filename, error_flag, &
                  ReadHeaders=.true.)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"ReadAMDfile headers")
  
  ! get the nr of off-nadir profiles in this file
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS1,num_AMD_DSR1,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAl 1")
  
  ! get the nr of nadir profiles in this file
  call GetIntAl(AMD_Headers%SPH%Num_Records_in_DS2,num_AMD_DSR2,error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"GetIntAl 2")
  
  ! For allocation purposes, use the larger value
  num_AMD_DSR = max( num_AMD_DSR1, num_AMD_DSR2)
  
  ! note that each AMD structure actually may hold 2 profiles,
  ! one for off-nadir and one for nadir!  
  allocate(AMD(num_AMD_DSR),stat=AllocStatus)
  IF (AllocStatus .ne. 0) THEN
    error_flag = error_allocate
    IF (error_flag .ne. no_error) &
       call program_abort(error_flag,&
       "Allocation problem for AMD in Load_All_AMD_Profiles()")
  END IF
  
  DO iDSR=1,num_AMD_DSR
    ! init this AMD DSR
    Num_Model_Layers = 0 ! For initialization purposes
    call Init_AMD_BRC_DataStructure(AMD(iDSR), int(Num_Model_Layers), &
                                    error_flag)
    IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"Init_AMD_BRC_DataStructure")  
  
    ! read this AMD DSR from off-nadir provided within range
    IF ( iDSR .le. num_AMD_DSR1 ) THEN
        call ReadAMDfile(AMD_Headers, filename, error_flag, &
            AMD = AMD(iDSR), &
            Which_DSR = iDSR,  &
            ReadHeaders=.false.,         &
            ReadGeoloc_offnadir=.true., &
            ReadGeoloc_nadir=.false.,    & 
            ReadMet_offnadir=.true.   , &
            ReadMet_nadir=.false.     )
        IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadAMDfile off-nadir")
    END IF
  
    ! read this AMD DSR from nadir provided within range
    IF ( iDSR .le. num_AMD_DSR2 ) THEN
        call ReadAMDfile(AMD_Headers, filename, error_flag, &
            AMD = AMD(iDSR), &
            Which_DSR = iDSR,  &
            ReadHeaders=.false.,         &
            ReadGeoloc_offnadir=.false., &
            ReadGeoloc_nadir=.true.,    & 
            ReadMet_offnadir=.false.   , &
            ReadMet_nadir=.true.     )
        IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"ReadAMDfile nadir")
    END IF
  

    !end new testing MPR 

    ! Print the AMD_BRC_DataStructure before conversion
    call Print_AMD_BRC_DataStructure(AMD(iDSR), error_flag)
    IF (error_flag .ne. no_error) call program_abort(error_flag,"Print_AMD_DataStructure")
  
  
  
      !-------------------------
      ! Initialize raw_profile
      !-------------------------
  
    ! Determine the number of model layers
    call GetIntAus(AMD_Headers%SPH%Num_of_Model_Layers, Num_model_layers,&
                   error_flag)
    IF (error_flag .ne. no_error) &
        call program_abort(error_flag,"Get_n_model_layers")
    ! print *, "n_model_layers =", n_model_layers
  
    call Init_Profile(raw_profile,int(Num_model_layers),error_flag)
    IF (error_flag .ne. no_error) &
        call program_abort(error_flag,"Init_Profile")
  
    ! Convert one BRC to the RawProfile datastructure
  !  iBRC = 1
    from_off_nadir_flag = .true.
    call Copy_AMD_to_RawProfile(from_off_nadir_flag, AMD(iDSR), &
                                raw_profile, error_flag)
    IF (error_flag .ne. no_error) &
        call program_abort(error_flag,"Copy_AMD_to_RawProfile")
  
    ! print the result after conversion
    ! now done within Copy_AMD_to_RawProfile
    ! old: print *,"Result of conversion to RawProfile:"
    ! new: print *, 'Conversion from AMD_DataStructure to RawProfile ...'
    !call TestPrintAuxiliaryData(raw_profile)
  
    call Delete_Profile(raw_profile)

  END DO
  !  #]

  IF (associated(AMD)) THEN
     DO iAMD = 1, size(AMD) ! Num_BRC
        call Delete_AMD_BRC_DataStructure(AMD(iAMD))
     ENDDO
     deallocate(AMD)
  END IF

  call Delete_AMD_HDR_DataStructure(AMD_Headers)
  !  #]
end program TestReadAMDdata
