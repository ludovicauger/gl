!
Subroutine onedvar_get_file_name (ioerr, instrument, filename, biasfile)

! Description:
!
! Returns the file name of a bias or 1dvar error file for the instrument given
! in argument. 
! Instrument refers to an array of 3 integers defining the satellite platform, 
! satellite number and instrument number. 
! The logical argument biasfile determines whether the file to be
! opened is a bias file (biasfile=.TRUE.) or error file (biasfile=.FALSE.).
!
! This code was originally modelled after the RTTOV routine rttov_coeffname.F90.
!
! ONEDVAR_GET_FILE_NAME is called by ONEDVAR_READ_SAT_BIAS and ONEDVAR_READ_SAT_ERROR.
!
! Current Code Owner: ECMWF
!
! History:
! Version   Date         Comment
! -------   ----         -------
!  1.0      25/10/2006   New F90 code (C. O'Dell)
!
! Code Description:
!   Language:           Fortran 90.

! Imported Parameters:
Use rttov_const, Only :   &
   & nplatforms          ,&
   & ninst               ,&
   & inst_name           ,&
   & platform_name   
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
use yomlun, only : nulerr
Use parkind1, Only : jpim     ,jprb
Implicit None

! subroutine arguments
! scalar arguments with intent(in):
Integer(Kind=jpim), Intent (in) :: instrument(3)  ! (platform, sat_id, inst) numbers
Logical,            intent (in) :: biasfile       ! if bias file wanted

! scalar arguments with intent(out):
Integer(Kind=jpim), Intent (out)       :: ioerr ! return code  (0=good, 1=bad)
Character (len=256), Intent (out) :: filename  ! filename of the coefficient file

! Local Scalars:
Integer(Kind=jpim) :: platform
Integer(Kind=jpim) :: sat_id
Integer(Kind=jpim) :: inst
Character (len=5)  :: fname         ! filename extension
Character (len=2)  :: ch_sat_id
Character (len=21) :: NameOfRoutine = 'onedvar_get_file_name'
REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!- End of header --------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ONEDVAR_GET_FILE_NAME',0,ZHOOK_HANDLE)
filename  = 'no_name' 
ioerr = 0

! Consider lbinary option to create the extension character string
If(biasfile) Then
   fname = 'bias ' ! this extra space will get trimmed off.
Else
   fname = 'error'
Endif

! expand instrument triplet
platform = instrument(1)
sat_id   = instrument(2)
inst     = instrument(3)

! Test sat_id and convert to string 
If( sat_id < 10 .And. sat_id > 0 ) Then
   ! one digit
   Write(ch_sat_id,'(i1)') sat_id
Else If( sat_id >= 10 .And. sat_id < 99 ) Then
   ! two digits
   Write(ch_sat_id,'(i2)') sat_id
Else
   ! ERROR and exit
   Write(nulerr,"('invalid sat_id: ', i4)") sat_id
   ioerr = 1
   IF (LHOOK) CALL DR_HOOK('ONEDVAR_GET_FILE_NAME',1,ZHOOK_HANDLE)
   Return
Endif

! Test platform number
If( platform <= 0 .Or. platform > nplatforms ) Then
   ! ERROR and exit
   Write(nulerr,"('invalid platform number: ', i4)") platform
   ioerr = 2
   IF (LHOOK) CALL DR_HOOK('ONEDVAR_GET_FILE_NAME',1,ZHOOK_HANDLE)
   Return
Endif

! Test instrument number  (0 is HIRS)
If( inst < 0 .Or. inst > ninst) Then
   ! ERROR and exit
   Write(nulerr,"('invalid instrument number: ', i4)") inst
   ioerr = 3
   IF (LHOOK) CALL DR_HOOK('ONEDVAR_GET_FILE_NAME',1,ZHOOK_HANDLE)
   Return
Endif

! create the file name "1dvar_fname_platform_satellite_inst.dat"
filename = '1dvar_' // Trim(fname)    // &
      & '_'                           // &
      & Trim(platform_name(platform)) // &
      & '_'                           // &
      & Trim(ch_sat_id)               // &
      & '_'                           // &
      & Trim(inst_name(inst))         // &
      & '.dat'

IF (LHOOK) CALL DR_HOOK('ONEDVAR_GET_FILE_NAME',1,ZHOOK_HANDLE)

End Subroutine onedvar_get_file_name
