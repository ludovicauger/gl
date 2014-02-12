!     ################
      MODULE MODD_PREP_SEAFLUX
!     ################
!
!!****  *MODD_PREP_SEAFLUX - declaration for field interpolations
!!
!!    PURPOSE
!!    -------
!     Declaration of surface parameters
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	S.Malardel    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       10/03
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE
!
SAVE
!--------------------------------------------------------------------------
!
CHARACTER(LEN=28) :: CFILE_SEAFLX    !< input file name
CHARACTER(LEN=6)  :: CTYPE_SEAFLX    !< input file type
CHARACTER(LEN=28) :: CFILEPGD_SEAFLX !< input file name
CHARACTER(LEN=6)  :: CTYPEPGD        !< input file type

CHARACTER(LEN=28) :: CFILE_SIC       !< Input file name for sea ice concentration.
CHARACTER(LEN=6)  :: CTYPE_SIC       !< Input file type for sea ice concentration.
!
REAL              :: XSST_UNIF       !< Uniform prescribed SST.
!
!--------------------------------------------------------------------------
!
END MODULE MODD_PREP_SEAFLUX


