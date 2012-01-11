! Module used for data plotting 
!-------------------------------------------------------------------------------

MODULE mod_obstat_plot

IMPLICIT NONE

  INTEGER, PARAMETER  :: airs_chan_num = 327       ! set to number of AIRS channels in ODB => 324 (IR only)
  INTEGER, PARAMETER  :: iasi_chan_num = 373       ! set to number of IASI channels in ODB
  CHARACTER(LEN=13), PARAMETER :: airs_ch='airs_channels'
  CHARACTER(LEN=13), PARAMETER :: iasi_ch='iasi_channels'


  CONTAINS

  SUBROUTINE   set_hsris_channels( ch_file, hsris_channels, hsris_wavelengths,  hsris_chan_num, chan_io_unit )
!-------------------------------------------------------------------------------
!
! Description:
!   Read in the numbers of channels of high spectral resolution infrared sounding instruments (HSRIS)
!   and like AIRS and IASI. At the same time store the wavelength for each.
!   Output as two arrays
!   Required by odb_datin_hsris to assign data to correct slots.
!
! Author : Jonathan Smith
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! initial    20030403   sts / Jonathan Smith
!            200702     Gerald van der Grijn    : Make more general so that it can be used for other
!                                                 instruments as well.
!===============================================================================

! Declarations:
IMPLICIT NONE
!===============================================================================
  CHARACTER(LEN=13), INTENT(IN)   :: ch_file
  INTEGER, INTENT(IN)     :: hsris_chan_num,   & ! number of channels to be read in
                             chan_io_unit
  INTEGER, INTENT(INOUT)  :: hsris_channels(:)          ! channel numbers
  REAL,    INTENT(INOUT)  :: hsris_wavelengths(:)       !    "    wavelengths (microns)

! internal variables
  INTEGER                 :: chanall, chan_count,  & ! loop counter
                             number324,               & ! leading index out of 324 (not required)
                             io_err

  INTEGER                 :: x1,x2
  REAL                    :: x3,x4,x5

! Begin Subroutine set_hsris_channels
!-------------------------------------------------------------------------------

!    PRINT *, 'Opening channel data file : unit=', chan_io_unit, '##', ch_file, '##'
    OPEN( chan_io_unit, file=ch_file, form='formatted', iostat=io_err )

    DO chan_count=1,hsris_chan_num
      READ( chan_io_unit, *) x1,x2,x3,x4,x5
      hsris_channels(chan_count) =  x2
      hsris_wavelengths(chan_count) =  x4
    END DO
    CLOSE( chan_io_unit )
    IF (io_err /= 0) THEN
      FORALL (chanall=1:hsris_chan_num)
        hsris_channels(chanall) = -9999
        hsris_wavelengths(chanall) = -9999.
      END FORALL
      PRINT *, 'I/O error for HSRIS channel data in', ch_file, ' and unit ', chan_io_unit
    ELSE
!      PRINT *, 'HSRIS channel data read in and closed unit ', chan_io_unit
    END IF
  RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE set_hsris_channels

END MODULE mod_obstat_plot

MODULE String_Utility
   IMPLICIT NONE
   PRIVATE
   PUBLIC :: StrUpCase
   PUBLIC :: StrLowCase

   CHARACTER( * ), PRIVATE, PARAMETER :: LOWER_CASE = 'abcdefghijklmnopqrstuvwxyz'
   CHARACTER( * ), PRIVATE, PARAMETER :: UPPER_CASE = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

CONTAINS

FUNCTION StrUpCase ( Input_String ) RESULT ( Output_String )
     ! -- Argument and result
     CHARACTER( * ), INTENT( IN ) :: Input_String
     CHARACTER( LEN( Input_String ) ) :: Output_String
     ! -- Local variables
     INTEGER :: i, n

     ! -- Copy input string
     Output_String = Input_String
     ! -- Loop over string elements
     DO i = 1, LEN( Output_String )
       ! -- Find location of letter in lower case constant string
       n = INDEX( LOWER_CASE, Output_String( i:i ) )
       ! -- If current substring is a lower case letter, make it upper case
       IF ( n /= 0 ) Output_String( i:i ) = UPPER_CASE( n:n )
     END DO
   END FUNCTION StrUpCase

   FUNCTION StrLowCase ( Input_String ) RESULT ( Output_String )
     ! -- Argument and result
     CHARACTER( * ), INTENT( IN ) :: Input_String
     CHARACTER( LEN( Input_String ) ) :: Output_String
     ! -- Local variables
     INTEGER :: i, n

     ! -- Copy input string
     Output_String = Input_String
     ! -- Loop over string elements
     DO i = 1, LEN( Output_String )
       ! -- Find location of letter in upper case constant string
       n = INDEX( UPPER_CASE, Output_String( i:i ) )
       ! -- If current substring is an upper case letter, make it lower case
       IF ( n /= 0 ) Output_String( i:i ) = LOWER_CASE( n:n )
     END DO
   END FUNCTION StrLowCase
END MODULE String_Utility 

